//! Builds a [`Structure`] from the rows of a file and the components that
//! they name.
//!
//! The file gives the coordinates and the residue of each atom. The
//! elements and bonds of the atoms come from three sources:
//!
//! - within a residue, from its component: every bond between two atoms
//!   that are both modelled;
//! - along a polymer, from the sequence: a residue is bonded to the
//!   residue with the next sequence number in its chain, `C` to `N` for
//!   amino acids and `O3'` to `P` for nucleotides;
//! - elsewhere, from the `_struct_conn` category of the file: its covalent
//!   bonds and disulfides. This category lists the links of a glycan and
//!   a ligand bonded to a side chain. The reader does not make a bond for
//!   metal coordination or for a hydrogen bond.
//!
//! No bond is inferred from a distance.

use std::collections::{HashMap, HashSet};

use mm_core::{
    AromaticOrder, Atom, AtomId, AtomMap, BondOrder, BuildError, Element, Hydrogens,
    MoleculeBuilder, Neighbour,
};
use mm_parse::ccd::Component;
use mm_parse::mmcif::{self, AtomSite, ConnectionKind, ResidueKey};
use mm_space::{Disagreement, Ensemble, Positions, StereoMismatch, shown_geometry, shown_winding};
use thiserror::Error;

use crate::Library;
use crate::structure::{
    Alternates, Chain, ChainId, Gap, MissingAtoms, Occupancy, Residue, ResidueId, Site, Structure,
    Unread,
};

/// The reason a file cannot be read as a [`Structure`].
#[derive(Debug, Clone, PartialEq, Error)]
pub enum Error {
    #[error(transparent)]
    File(#[from] mmcif::Error),
    #[error("the file has no atoms")]
    NoAtoms,
    /// The component of a residue is not in the [`Library`].
    #[error("{residue}: component {component} is not in the library")]
    UnknownComponent { component: String, residue: String },
    /// The atoms read for one residue belong to more than one component.
    /// A file has this where a position holds a mixture of residues and
    /// does not mark them as alternate locations.
    #[error("{residue}: atoms of both {first} and {second}")]
    MixedComponents {
        residue: String,
        first: String,
        second: String,
    },
    #[error("{residue}: atom {atom} is given twice")]
    DuplicateAtom { residue: String, atom: String },
    #[error("{residue}: atom {atom} has occupancy {occupancy}, which is not from 0 to 1")]
    InvalidOccupancy {
        residue: String,
        atom: String,
        occupancy: f64,
    },
    /// A later model has no position for an atom that the first model has.
    #[error("{residue}: model {model} has no atom {atom}, which the first model has")]
    ModelsDiffer {
        model: u32,
        residue: String,
        atom: String,
    },
    /// A later model has two positions for one atom.
    #[error("{residue}: model {model} gives atom {atom} twice")]
    DuplicateInModel {
        model: u32,
        residue: String,
        atom: String,
    },
    #[error(transparent)]
    Build(#[from] BuildError),
}

/// A residue under construction.
struct Draft<'f, 'a, 'l> {
    key: ResidueKey<'a>,
    component: &'l Component,
    /// The alternate location that was read, if the residue has any.
    alternate: Option<&'a str>,
    /// The index of the model atom for each atom of the component.
    placed: AtomMap<Option<usize>>,
    /// The model atoms of the residue, in file order.
    atoms: Vec<usize>,
    first: &'f AtomSite<'a>,
}

/// An atom of the model under construction.
struct Placed<'f, 'a> {
    residue: usize,
    /// The atom of the component that it is an instance of.
    of: AtomId,
    site: &'f AtomSite<'a>,
}

pub(crate) fn read(
    file: &mmcif::File<'_>,
    library: &Library,
    alternates: &Alternates,
) -> Result<Structure, Error> {
    let first_model = file.sites.first().ok_or(Error::NoAtoms)?.model;

    // Sort the rows of the first model into residues, in the order in which
    // each residue first occurs.
    let mut index: HashMap<ResidueKey<'_>, usize> = HashMap::new();
    let mut rows: Vec<Vec<&AtomSite<'_>>> = Vec::new();
    for site in file.sites.iter().filter(|site| site.model == first_model) {
        let i = *index.entry(site.residue).or_insert_with(|| {
            rows.push(Vec::new());
            rows.len() - 1
        });
        rows[i].push(site);
    }

    // Select the rows to read for each residue, and find the atom of the
    // component for each row.
    let mut drafts: Vec<Draft<'_, '_, '_>> = Vec::with_capacity(rows.len());
    let mut atoms: Vec<Placed<'_, '_>> = Vec::new();
    let mut unread = Vec::new();
    for (r, rows) in rows.iter().enumerate() {
        let alternate = choose(rows, alternates);
        let mut read = rows
            .iter()
            .filter(|row| row.alternate.is_none() || row.alternate == alternate);
        let first = *read.next().expect("an alternate is chosen from the rows");
        let component = library
            .get(first.component)
            .ok_or_else(|| Error::UnknownComponent {
                component: first.component.to_owned(),
                residue: describe(&first.residue),
            })?;
        let mut draft = Draft {
            key: first.residue,
            component,
            alternate,
            placed: AtomMap::new(component.molecule(), None),
            atoms: Vec::new(),
            first,
        };
        for &site in std::iter::once(&first).chain(read) {
            if site.component != first.component {
                return Err(Error::MixedComponents {
                    residue: describe(&site.residue),
                    first: first.component.to_owned(),
                    second: site.component.to_owned(),
                });
            }
            let Some(of) = component.atom(site.atom) else {
                unread.push(Unread {
                    residue: ResidueId(r as u32),
                    name: site.atom.to_owned(),
                });
                continue;
            };
            if draft.placed[of].is_some() {
                return Err(Error::DuplicateAtom {
                    residue: describe(&site.residue),
                    atom: site.atom.to_owned(),
                });
            }
            draft.placed[of] = Some(atoms.len());
            draft.atoms.push(atoms.len());
            atoms.push(Placed {
                residue: r,
                of,
                site,
            });
        }
        drafts.push(draft);
    }

    // Make the chains, in the order in which each name first occurs.
    let mut chains: Vec<Chain> = Vec::new();
    let mut chain_of: HashMap<&str, usize> = HashMap::new();
    let mut residue_chain = Vec::with_capacity(drafts.len());
    for (r, draft) in drafts.iter().enumerate() {
        let c = *chain_of.entry(draft.key.chain).or_insert_with(|| {
            chains.push(Chain {
                id: ChainId(chains.len() as u32),
                name: draft.key.chain.to_owned(),
                author_name: draft.first.author_chain.map(str::to_owned),
                entity: draft.first.entity.map(str::to_owned),
                residues: Vec::new(),
            });
            chains.len() - 1
        });
        chains[c].residues.push(ResidueId(r as u32));
        residue_chain.push(ChainId(c as u32));
    }

    // Find the bonds between residues and the gaps in each chain's
    // sequence numbers.
    let mut links = Links::new(atoms.len());
    let mut gaps = Vec::new();
    for chain in &chains {
        for pair in chain.residues.windows(2) {
            let [before, after] = [pair[0], pair[1]].map(|id| &drafts[id.index()]);
            let (Some(n), Some(m)) = (before.key.sequence, after.key.sequence) else {
                continue;
            };
            if m == n + 1 {
                // Use the first pair of atom names that both residues have.
                let ends = POLYMER_BONDS
                    .iter()
                    .find_map(|(a, b)| Some((before.atom(a)?, after.atom(b)?)));
                if let Some((a, b)) = ends {
                    links.add(a, b, BondOrder::Single);
                }
            } else if m > n + 1 {
                gaps.push(Gap {
                    after: pair[0],
                    before: pair[1],
                    residues: m - n - 1,
                });
            }
        }
    }
    for connection in &file.connections {
        let covalent = matches!(
            connection.kind,
            ConnectionKind::Covalent | ConnectionKind::Disulfide
        );
        if !covalent || !connection.is_within_the_model() {
            continue;
        }
        let end = |partner: &mmcif::Partner<'_>| {
            let draft = &drafts[*index.get(&partner.residue)?];
            let atom = draft.atom(partner.atom)?;
            let same_component = draft.component.id() == partner.component;
            let same_alternate =
                partner.alternate.is_none() || partner.alternate == atoms[atom].site.alternate;
            (same_component && same_alternate).then_some(atom)
        };
        let [a, b] = &connection.partners;
        let (Some(a), Some(b)) = (end(a), end(b)) else {
            continue;
        };
        // Ignore a connection that is already a bond in the component.
        let (x, y) = (&atoms[a], &atoms[b]);
        let within = x.residue == y.residue
            && drafts[x.residue]
                .component
                .molecule()
                .bond_between(x.of, y.of)
                .is_some();
        if a != b && !within {
            links.add(a, b, connection.order.unwrap_or(BondOrder::Single));
        }
    }

    // Find the neighbours of each atom that are not in the model. From
    // these, calculate the implicit hydrogen count of each atom.
    let around: Vec<Around> = atoms
        .iter()
        .enumerate()
        .map(|(i, atom)| {
            let draft = &drafts[atom.residue];
            let of = draft.component.molecule().atom(atom.of);
            let (mut hydrogens, mut left, mut absent) = (0u8, 0u8, false);
            for (bond, neighbour) in of.bonds() {
                if draft.placed[neighbour.id()].is_some() {
                    continue;
                }
                if neighbour.element == Element::Hydrogen {
                    hydrogens += 1;
                } else if draft.component.leaves(neighbour.id()) {
                    left += bond.order().valence();
                } else {
                    absent = true;
                }
            }
            let gained = links.valence[i];
            Around {
                made_up: left <= gained,
                // Each bond to another residue that does not replace a
                // leaving atom replaces a hydrogen.
                hydrogens: (!absent && left <= gained)
                    .then(|| hydrogens.saturating_sub(gained - left)),
            }
        })
        .collect();
    let hydrogens: Vec<Option<u8>> = around.iter().map(|around| around.hydrogens).collect();

    let mut builder = MoleculeBuilder::new();
    let ids: Vec<AtomId> = atoms
        .iter()
        .zip(&hydrogens)
        .map(|(atom, &hydrogens)| {
            let of = drafts[atom.residue].component.molecule().atom(atom.of);
            builder.add_atom(Atom { hydrogens, ..*of })
        })
        .collect();

    // The bonded neighbours of each atom, by index in `atoms`.
    let mut bonded: Vec<Vec<usize>> = vec![Vec::new(); atoms.len()];
    for draft in &drafts {
        for bond in draft.component.molecule().bonds() {
            let (a, b) = bond.atoms();
            let (Some(a), Some(b)) = (draft.placed[a], draft.placed[b]) else {
                continue;
            };
            let added = match bond.is_stated_aromatic() {
                true => {
                    let order = AromaticOrder::try_from(bond.order())
                        .expect("an aromatic bond of a molecule is single or double");
                    builder.add_aromatic_bond(ids[a], ids[b], order)
                }
                false => builder.add_bond(ids[a], ids[b], bond.order()),
            };
            added.expect("two atoms of one component, bonded once in it");
            bonded[a].push(b);
            bonded[b].push(a);
        }
    }
    for &(a, b, order) in &links.bonds {
        builder
            .add_bond(ids[a], ids[b], order)
            .expect("two atoms not bonded in a component, joined once");
        bonded[a].push(b);
        bonded[b].push(a);
    }

    let point = |atom: &Placed<'_, '_>| atom.site.position;
    let first = Positions::from_points(atoms.iter().map(point))
        .unwrap_or_else(|e| unreachable!("each coordinate was read as a finite number: {e}"));

    // At each stereocentre and stereo double bond that a component
    // specifies, read the configuration from the first model.
    let mut odd_centres = Vec::new();
    let mut odd_bonds = Vec::new();
    for (r, draft) in drafts.iter().enumerate() {
        let component = draft.component.molecule();
        for centre in component.stereocentres() {
            let Some(at) = draft.placed[centre.centre()] else {
                continue;
            };
            let Some(order) = centre_in_model(draft, centre.neighbours(), at, &ids, |i| {
                (hydrogens[i], links.partners(i))
            }) else {
                continue;
            };
            let mut sorted = order;
            sorted.sort();
            let stated = match is_odd(&order) {
                true => centre.winding().reversed(),
                false => centre.winding(),
            };
            match shown_winding(&first, ids[at], sorted) {
                Some(shown) => {
                    let set = builder.set_tetrahedral(ids[at], sorted, shown);
                    if set.is_ok() && shown != stated {
                        odd_centres.push((ids[at], Disagreement::Opposite));
                    }
                }
                None => odd_centres.push((ids[at], Disagreement::NotShown)),
            }
        }
        for bond in component.bonds() {
            let Some(stereo) = bond.stereo() else {
                continue;
            };
            let (a, b) = bond.atoms();
            let (x, y) = stereo.references();
            let (Some(at_a), Some(at_b)) = (draft.placed[a], draft.placed[b]) else {
                continue;
            };
            // Returns the reference neighbour of `end` for the geometry of
            // the double bond: the neighbour with the lowest index, other
            // than `other`. Also returns whether this neighbour is on the
            // same side as `stated`, the reference atom of the component.
            let reference = |end: usize, other: usize, of: AtomId, stated: AtomId| {
                let lowest = bonded[end].iter().copied().filter(|&n| n != other).min()?;
                let same_side = if atoms[lowest].residue == r {
                    atoms[lowest].of == stated
                } else {
                    // The neighbour is in another residue and replaces a
                    // leaving atom of `of`. Compare only if `of` has exactly
                    // one unmodelled neighbour.
                    let mut left = component
                        .atom(of)
                        .neighbours()
                        .map(|n| n.id())
                        .filter(|&n| draft.placed[n].is_none());
                    let only = left.next().filter(|_| left.next().is_none())?;
                    only == stated
                };
                Some((lowest, same_side))
            };
            let (Some((beside_a, same_a)), Some((beside_b, same_b))) =
                (reference(at_a, at_b, a, x), reference(at_b, at_a, b, y))
            else {
                continue;
            };
            let stated = match same_a == same_b {
                true => stereo.geometry(),
                false => stereo.geometry().reversed(),
            };
            let ends = (ids[at_a], ids[at_b]);
            match shown_geometry(&first, ids[beside_a], ends, ids[beside_b]) {
                Some(shown) => {
                    let set = builder.set_bond_stereo(
                        (ids[at_a], ids[beside_a]),
                        (ids[at_b], ids[beside_b]),
                        shown,
                    );
                    if set.is_ok() && shown != stated {
                        odd_bonds.push((ends, Disagreement::Opposite));
                    }
                }
                None => odd_bonds.push((ends, Disagreement::NotShown)),
            }
        }
    }

    let molecule = builder.build(Hydrogens::AsStated)?;
    odd_centres.sort_by_key(|&(atom, _)| atom);
    let mut odd_bonds: Vec<_> = odd_bonds
        .into_iter()
        .map(|((a, b), how)| {
            let bond = molecule.bond_between(a, b).expect("just added");
            (bond.id(), how)
        })
        .collect();
    odd_bonds.sort_by_key(|&(bond, _)| bond);

    // Read the other models. They have the same atoms, in any order.
    let mut models = Ensemble::new(first);
    let mut numbers: Vec<u32> = Vec::new();
    for site in &file.sites {
        if site.model != first_model && !numbers.contains(&site.model) {
            numbers.push(site.model);
        }
    }
    if !numbers.is_empty() {
        let named: HashMap<(usize, &str), usize> = atoms
            .iter()
            .enumerate()
            .map(|(i, atom)| ((atom.residue, atom.site.atom), i))
            .collect();
        let place: HashMap<u32, usize> = numbers.iter().enumerate().map(|(i, &n)| (n, i)).collect();
        let mut points = vec![vec![None; atoms.len()]; numbers.len()];
        for site in file.sites.iter().filter(|site| site.model != first_model) {
            let Some(&r) = index.get(&site.residue) else {
                continue;
            };
            let draft = &drafts[r];
            let read = site.component == draft.component.id()
                && (site.alternate.is_none() || site.alternate == draft.alternate);
            let Some(&i) = named.get(&(r, site.atom)).filter(|_| read) else {
                continue;
            };
            let point = &mut points[place[&site.model]][i];
            if point.is_some() {
                return Err(Error::DuplicateInModel {
                    model: site.model,
                    residue: describe(&site.residue),
                    atom: site.atom.to_owned(),
                });
            }
            *point = Some(site.position);
        }
        for (points, &model) in points.into_iter().zip(&numbers) {
            let points: Vec<_> = points
                .into_iter()
                .enumerate()
                .map(|(i, point)| {
                    point.ok_or_else(|| Error::ModelsDiffer {
                        model,
                        residue: describe(&atoms[i].site.residue),
                        atom: atoms[i].site.atom.to_owned(),
                    })
                })
                .collect::<Result<_, _>>()?;
            let positions = Positions::from_points(points)
                .unwrap_or_else(|e| unreachable!("each coordinate was read as finite: {e}"));
            models
                .push(positions)
                .unwrap_or_else(|e| unreachable!("a point for each atom: {e}"));
        }
    }

    // Find the heavy atoms of each component that are not in the model,
    // except the leaving atoms that a bond to another residue replaces. A
    // leaving atom is replaced if each of its modelled neighbours has a
    // bond to another residue in its place.
    let mut missing_atoms = Vec::new();
    for (r, draft) in drafts.iter().enumerate() {
        let component = draft.component.molecule();
        let names: Vec<String> = component
            .atoms()
            .filter(|atom| atom.element != Element::Hydrogen)
            .filter(|atom| draft.placed[atom.id()].is_none())
            .filter(|atom| {
                !draft.component.leaves(atom.id())
                    || atom
                        .neighbours()
                        .filter_map(|n| draft.placed[n.id()])
                        .any(|i| !around[i].made_up)
            })
            .map(|atom| draft.component.atom_name(atom.id()).to_owned())
            .collect();
        if !names.is_empty() {
            missing_atoms.push(MissingAtoms {
                residue: ResidueId(r as u32),
                atoms: names,
            });
        }
    }

    let sites = atoms
        .iter()
        .map(|atom| {
            let site = atom.site;
            let occupancy = match site.occupancy {
                None => Occupancy::FULL,
                Some(share) => Occupancy::new(share).ok_or_else(|| Error::InvalidOccupancy {
                    residue: describe(&site.residue),
                    atom: site.atom.to_owned(),
                    occupancy: share,
                })?,
            };
            Ok(Site {
                residue: ResidueId(atom.residue as u32),
                name: site.atom.to_owned(),
                occupancy,
                b_factor: site.b_factor,
                alternate: site.alternate.map(str::to_owned),
            })
        })
        .collect::<Result<AtomMap<Site>, Error>>()?;
    let residues = drafts
        .iter()
        .enumerate()
        .map(|(r, draft)| Residue {
            id: ResidueId(r as u32),
            component: draft.component.id().to_owned(),
            chain: residue_chain[r],
            number: draft.key.sequence,
            author_number: draft.key.author_sequence,
            insertion: draft.key.insertion.map(str::to_owned),
            atoms: draft.atoms.iter().map(|&i| ids[i]).collect(),
        })
        .collect();

    Ok(Structure {
        molecule,
        models,
        sites,
        residues,
        chains,
        missing_atoms,
        gaps,
        unread,
        departures: StereoMismatch {
            centres: odd_centres,
            bonds: odd_bonds,
        },
    })
}

/// The pairs of atom names that join one residue of a polymer to the
/// next. The first name is of the earlier residue and the second of the
/// later one.
const POLYMER_BONDS: [(&str, &str); 2] = [("C", "N"), ("O3'", "P")];

impl Draft<'_, '_, '_> {
    /// Returns the model atom of this residue with the name `name`.
    fn atom(&self, name: &str) -> Option<usize> {
        self.placed[self.component.atom(name)?]
    }
}

/// The surroundings of one atom in the model.
struct Around {
    /// Whether a bond to another residue compensates for every neighbour
    /// that can leave on bonding and is not modelled.
    made_up: bool,
    /// The number of implicit hydrogens of the atom. `None` if a neighbour
    /// is not modelled and not compensated for: the surroundings of the
    /// atom are incomplete, so its hydrogen count is unknown.
    hydrogens: Option<u8>,
}

/// The bonds between residues.
struct Links {
    bonds: Vec<(usize, usize, BondOrder)>,
    joined: HashSet<(usize, usize)>,
    /// The valence that those bonds add to each atom.
    valence: Vec<u8>,
    /// The neighbours of each atom in other residues. Few atoms have any.
    partners: HashMap<usize, Vec<usize>>,
}

impl Links {
    fn new(atoms: usize) -> Links {
        Links {
            bonds: Vec::new(),
            joined: HashSet::new(),
            valence: vec![0; atoms],
            partners: HashMap::new(),
        }
    }

    /// Adds a bond between `a` and `b`, unless they are already joined.
    fn add(&mut self, a: usize, b: usize, order: BondOrder) {
        if !self.joined.insert((a.min(b), a.max(b))) {
            return;
        }
        self.bonds.push((a, b, order));
        for (x, y) in [(a, b), (b, a)] {
            self.valence[x] = self.valence[x].saturating_add(order.valence());
            self.partners.entry(x).or_default().push(y);
        }
    }

    fn partners(&self, atom: usize) -> &[usize] {
        self.partners.get(&atom).map_or(&[], Vec::as_slice)
    }
}

/// Returns the alternate location to read for a residue with these rows,
/// or `None` if no row has an alternate location.
fn choose<'a>(rows: &[&AtomSite<'a>], alternates: &Alternates) -> Option<&'a str> {
    // For each alternate, record the sum of its occupancies and its number
    // of atoms. Keep the alternates in the order in which they first occur.
    let mut tallies: Vec<(&str, f64, u32)> = Vec::new();
    for row in rows {
        let Some(name) = row.alternate else {
            continue;
        };
        let occupancy = row.occupancy.unwrap_or(1.0);
        match tallies.iter_mut().find(|(n, ..)| *n == name) {
            Some((_, sum, count)) => {
                *sum += occupancy;
                *count += 1;
            }
            None => tallies.push((name, occupancy, 1)),
        }
    }
    if let Alternates::Named(wanted) = alternates
        && let Some(&(name, ..)) = tallies.iter().find(|(name, ..)| name == wanted)
    {
        return Some(name);
    }
    let mut best: Option<(&str, f64)> = None;
    for (name, sum, count) in tallies {
        let mean = sum / f64::from(count);
        if best.is_none_or(|(_, most)| mean > most) {
            best = Some((name, mean));
        }
    }
    best.map(|(name, _)| name)
}

/// Returns the four neighbours of a component stereocentre as they are in
/// the model, in the order of the component. Returns `None` if they
/// cannot be determined.
///
/// A modelled neighbour maps to itself. An unmodelled hydrogen maps to
/// the one implicit hydrogen of the centre. Any other unmodelled
/// neighbour is a leaving atom. If it is not, the hydrogen count of the
/// centre is unknown and the function returns `None`. The atom of another
/// residue that is bonded to the centre replaces the leaving atom. This
/// occurs only if there is exactly one such atom and exactly one leaving
/// atom.
fn centre_in_model<'x>(
    draft: &Draft<'_, '_, '_>,
    neighbours: [Neighbour; 4],
    at: usize,
    ids: &[AtomId],
    about: impl Fn(usize) -> (Option<u8>, &'x [usize]),
) -> Option<[Neighbour; 4]> {
    let component = draft.component.molecule();
    let (hydrogens, partners) = about(at);
    let mut counted = match hydrogens? {
        0 => false,
        1 => true,
        _ => return None,
    };
    let mut partners = partners.iter();
    let mut stood_in = 0;
    let mut order = neighbours;
    for neighbour in &mut order {
        let Neighbour::Atom(old) = *neighbour else {
            continue;
        };
        *neighbour = match draft.placed[old] {
            Some(new) => Neighbour::Atom(ids[new]),
            None if counted && component.atom(old).element == Element::Hydrogen => {
                counted = false;
                Neighbour::Hydrogen
            }
            None => {
                stood_in += 1;
                Neighbour::Atom(ids[*partners.next()?])
            }
        };
    }
    let unplaced = order
        .iter()
        .filter(|n| !matches!(n, Neighbour::Atom(_)))
        .count();
    let told = stood_in <= 1 && partners.next().is_none() && !counted && unplaced <= 1;
    told.then_some(order)
}

/// Returns whether sorting `order` takes an odd number of swaps. An odd
/// permutation reverses the winding of a stereocentre.
fn is_odd(order: &[Neighbour; 4]) -> bool {
    let mut inversions = 0;
    for i in 0..4 {
        for j in i + 1..4 {
            if order[i] > order[j] {
                inversions += 1;
            }
        }
    }
    inversions % 2 == 1
}

/// Describes a residue for an error message.
fn describe(key: &ResidueKey<'_>) -> String {
    let mut text = format!("chain {}", key.chain);
    if let Some(number) = key.sequence {
        text.push_str(&format!(", residue {number}"));
    }
    if let Some(number) = key.author_sequence {
        let insertion = key.insertion.unwrap_or("");
        text.push_str(&format!(" (the authors' {number}{insertion})"));
    }
    text
}
