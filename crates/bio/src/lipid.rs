//! Lipids: fatty acids, the glycerides and phospholipids they make with
//! glycerol, and steroids.

use std::sync::OnceLock;

use mm_algo::neutralise;
use mm_core::{AtomId, AtomMap, AtomRef, BondOrder, Element, Geometry, Molecule, UnknownHydrogens};

use crate::named::{Named, reference};

/// A double bond of a fatty acid's chain.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct DoubleBond {
    /// The number of the lower of its two carbons, counting the acid's
    /// carbon as 1: oleic acid's is 9.
    pub position: usize,
    /// Whether the chain goes on cis or trans across it, where stated.
    pub geometry: Option<Geometry>,
}

/// A fatty acid, free or as the acyl chain of an ester: an unbranched
/// chain of four or more carbons, single and double bonds only, from the
/// carbon of the acid to a methyl.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FattyAcid {
    /// The carbons, from the acid's.
    pub carbons: Vec<AtomId>,
    pub double_bonds: Vec<DoubleBond>,
}

/// Fatty acids with names: carbons, where the double bonds are, and
/// whether they are cis or trans.
const NAMED: [(&str, usize, &[usize], Geometry); 22] = [
    ("butyric acid", 4, &[], Geometry::Cis),
    ("caproic acid", 6, &[], Geometry::Cis),
    ("caprylic acid", 8, &[], Geometry::Cis),
    ("capric acid", 10, &[], Geometry::Cis),
    ("lauric acid", 12, &[], Geometry::Cis),
    ("myristic acid", 14, &[], Geometry::Cis),
    ("palmitic acid", 16, &[], Geometry::Cis),
    ("stearic acid", 18, &[], Geometry::Cis),
    ("arachidic acid", 20, &[], Geometry::Cis),
    ("behenic acid", 22, &[], Geometry::Cis),
    ("lignoceric acid", 24, &[], Geometry::Cis),
    ("palmitoleic acid", 16, &[9], Geometry::Cis),
    ("oleic acid", 18, &[9], Geometry::Cis),
    ("elaidic acid", 18, &[9], Geometry::Trans),
    ("vaccenic acid", 18, &[11], Geometry::Trans),
    ("linoleic acid", 18, &[9, 12], Geometry::Cis),
    ("α-linolenic acid", 18, &[9, 12, 15], Geometry::Cis),
    ("γ-linolenic acid", 18, &[6, 9, 12], Geometry::Cis),
    ("arachidonic acid", 20, &[5, 8, 11, 14], Geometry::Cis),
    (
        "eicosapentaenoic acid",
        20,
        &[5, 8, 11, 14, 17],
        Geometry::Cis,
    ),
    ("erucic acid", 22, &[13], Geometry::Cis),
    (
        "docosahexaenoic acid",
        22,
        &[4, 7, 10, 13, 16, 19],
        Geometry::Cis,
    ),
];

impl FattyAcid {
    /// Carbons and double bonds, with where the double bonds are and Z or
    /// E for those whose geometry is stated: `18:1 (9Z)`.
    pub fn shorthand(&self) -> String {
        let count = format!("{}:{}", self.carbons.len(), self.double_bonds.len());
        if self.double_bonds.is_empty() {
            return count;
        }
        let at: Vec<String> = self
            .double_bonds
            .iter()
            .map(|bond| {
                let geometry = match bond.geometry {
                    Some(Geometry::Cis) => "Z",
                    Some(Geometry::Trans) => "E",
                    None => "",
                };
                format!("{}{geometry}", bond.position)
            })
            .collect();
        format!("{count} ({})", at.join(","))
    }

    /// The acid's common name, if it has one here: `oleic acid`. An
    /// unsaturated acid has none unless the geometry of every double bond
    /// is stated.
    pub fn name(&self) -> Option<&'static str> {
        NAMED
            .iter()
            .find(|(_, carbons, at, geometry)| {
                *carbons == self.carbons.len()
                    && at.len() == self.double_bonds.len()
                    && self.double_bonds.iter().zip(*at).all(|(bond, &position)| {
                        bond.position == position && bond.geometry == Some(*geometry)
                    })
            })
            .map(|&(name, ..)| name)
    }
}

/// Glycerol with fatty acids on one, two or three of its oxygens, and
/// nothing on the others.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Glyceride {
    /// Glycerol's carbons, the middle one second.
    pub glycerol: [AtomId; 3],
    /// The fatty acids, in the order of the glycerol carbons they are on.
    pub chains: Vec<FattyAcid>,
}

impl Glyceride {
    /// `monoglyceride`, `diglyceride` or `triglyceride`.
    pub fn name(&self) -> &'static str {
        match self.chains.len() {
            1 => "monoglyceride",
            2 => "diglyceride",
            _ => "triglyceride",
        }
    }
}

/// What is on the phosphate of a phospholipid.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum HeadGroup {
    /// Nothing: a phosphatidic acid.
    None,
    Choline,
    Ethanolamine,
    Serine,
    Glycerol,
    Inositol,
    /// Something with no name here.
    Other,
}

/// Each head group that has a name, on a phosphate.
const HEADS: [(HeadGroup, &str); 5] = [
    (HeadGroup::Choline, "OP(=O)(O)OCC[N+](C)(C)C"),
    (HeadGroup::Ethanolamine, "OP(=O)(O)OCCN"),
    (HeadGroup::Serine, "OP(=O)(O)OCC(N)C(=O)O"),
    (HeadGroup::Glycerol, "OP(=O)(O)OCC(O)CO"),
    (HeadGroup::Inositol, "OP(=O)(O)OC1C(O)C(O)C(O)C(O)C1O"),
];

/// A glycerophospholipid: glycerol with a phosphate on one oxygen and
/// fatty acids on one or both of the others.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Phospholipid {
    /// Glycerol's carbons, the middle one second.
    pub glycerol: [AtomId; 3],
    pub chains: Vec<FattyAcid>,
    pub phosphorus: AtomId,
    pub head: HeadGroup,
}

impl Phospholipid {
    /// The lipid's class by its head group: `phosphatidylcholine`. `None`
    /// if the head group has no name here.
    pub fn name(&self) -> Option<&'static str> {
        Some(match self.head {
            HeadGroup::None => "phosphatidic acid",
            HeadGroup::Choline => "phosphatidylcholine",
            HeadGroup::Ethanolamine => "phosphatidylethanolamine",
            HeadGroup::Serine => "phosphatidylserine",
            HeadGroup::Glycerol => "phosphatidylglycerol",
            HeadGroup::Inositol => "phosphatidylinositol",
            HeadGroup::Other => return None,
        })
    }
}

/// The four fused rings of a steroid.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Steroid {
    /// The seventeen carbons of the rings, by id.
    pub nucleus: Vec<AtomId>,
}

/// The lipids that are told apart.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Lipid {
    FattyAcid(FattyAcid),
    Glyceride(Glyceride),
    Phospholipid(Phospholipid),
    Steroid(Steroid),
}

/// The lipid `mol` is, if it is one.
///
/// A fatty acid, glyceride or phospholipid is only that: every atom of the
/// molecule is part of it. A steroid is any molecule with the four rings,
/// whatever is on them, cholesterol and testosterone alike.
///
/// Charges that a hydrogen accounts for are taken off first, so a soap's
/// anion is its fatty acid. Not found: branched and hydroxy fatty acids,
/// ether lipids, sphingolipids, waxes, and lipids with two phosphates such
/// as cardiolipin.
///
/// `Err` if any atom's hydrogen count is not known
/// ([`Molecule::check_hydrogens`]).
pub fn lipid(mol: &Molecule) -> Result<Option<Lipid>, UnknownHydrogens> {
    mol.check_hydrogens()?;
    Ok(find_lipid(mol))
}

/// [`lipid`], on a molecule whose hydrogen counts are known.
pub(crate) fn find_lipid(mol: &Molecule) -> Option<Lipid> {
    let mol = &neutralise(mol);
    let heavy_atoms = mol
        .atoms()
        .filter(|atom| atom.element != Element::Hydrogen)
        .count();
    let free = mol.atoms().find_map(|c| {
        let (chain, oxygen) = acyl(c)?;
        // The chain, the C=O's oxygen and the OH.
        let whole = heavy_atoms == chain.carbons.len() + 2;
        // An OH, or the anion's oxygen where the charge was not taken off.
        let acid = oxygen.heavy_neighbours().count() == 1
            && (oxygen.hydrogen_count() == 1 || oxygen.charge == -1);
        (whole && acid).then_some(chain)
    });
    if let Some(chain) = free {
        return Some(Lipid::FattyAcid(chain));
    }
    if let Some(found) = mol.atoms().find_map(|c| glycerolipid(c, heavy_atoms)) {
        return Some(found);
    }
    steroid(mol).map(Lipid::Steroid)
}

fn is(atom: AtomRef<'_>, element: Element) -> bool {
    atom.element == element
}

/// The fatty acid whose acid carbon is `c`, and the oxygen single bonded
/// to that carbon: an OH, or the oxygen of an ester.
fn acyl(c: AtomRef<'_>) -> Option<(FattyAcid, AtomRef<'_>)> {
    let mol = c.molecule();
    let around: Vec<_> = c.bonds().collect();
    let on = |element, order| {
        let mut found = around
            .iter()
            .filter(move |(bond, to)| is(*to, element) && bond.order() == order);
        found
            .next()
            .map(|(_, to)| *to)
            .filter(|_| found.next().is_none())
    };
    let _carbonyl = on(Element::Oxygen, BondOrder::Double)?;
    let oxygen = on(Element::Oxygen, BondOrder::Single)?;
    let next = on(Element::Carbon, BondOrder::Single)?;
    if !is(c, Element::Carbon) || c.heavy_neighbours().count() != 3 {
        return None;
    }

    let mut carbons = vec![c.id(), next.id()];
    let mut double_bonds = Vec::new();
    loop {
        let n = carbons.len();
        let (before, at) = (carbons[n - 2], mol.atom(carbons[n - 1]));
        let mut onward = at
            .bonds()
            .filter(|(_, to)| to.id() != before && !is(*to, Element::Hydrogen));
        let next = onward.next();
        // Carbons only, and one way on, or the chain branches.
        let plain = at.heavy_neighbours().all(|to| is(to, Element::Carbon));
        if at.is_in_ring() || !plain || onward.next().is_some() {
            return None;
        }
        let Some((bond, next)) = next else {
            break;
        };
        match bond.order() {
            BondOrder::Single => {}
            BondOrder::Double => double_bonds.push(n),
            BondOrder::Triple => return None,
        }
        carbons.push(next.id());
    }
    if carbons.len() < 4 {
        return None;
    }
    let double_bonds = double_bonds
        .into_iter()
        .map(|position| {
            // Carbons `position` and `position + 1`, and the chain either
            // side of them.
            let geometry = carbons.get(position + 1).and_then(|&after| {
                let bond = mol.bond_between(carbons[position - 1], carbons[position])?;
                bond.geometry(carbons[position - 2], after)
            });
            DoubleBond { position, geometry }
        })
        .collect();
    Some((
        FattyAcid {
            carbons,
            double_bonds,
        },
        oxygen,
    ))
}

/// The glyceride or phospholipid whose glycerol has `middle` as its middle
/// carbon, if it is the whole molecule.
fn glycerolipid(middle: AtomRef<'_>, heavy_atoms: usize) -> Option<Lipid> {
    let ends: Vec<AtomRef<'_>> = middle
        .heavy_neighbours()
        .filter(|to| is(*to, Element::Carbon))
        .collect();
    let [first, last] = ends[..] else {
        return None;
    };
    let glycerol = [first, middle, last];

    let mut covered = 0;
    let mut chains = Vec::new();
    let mut phosphate = None;
    for (i, c) in glycerol.into_iter().enumerate() {
        let single = c.bonds().all(|(bond, _)| bond.order() == BondOrder::Single);
        let carbons = if i == 1 { 2 } else { 1 };
        let oxygen = c.heavy_neighbours().find(|to| is(*to, Element::Oxygen))?;
        if !is(c, Element::Carbon)
            || !single
            || c.is_in_ring()
            || c.heavy_neighbours().count() != carbons + 1
        {
            return None;
        }
        covered += 2;
        let mut beyond = oxygen.heavy_neighbours().filter(|to| *to != c);
        match (beyond.next(), beyond.next()) {
            (None, _) => {}
            (Some(to), None) if is(to, Element::Phosphorus) && phosphate.is_none() => {
                let (head, atoms) = head_group(to, oxygen)?;
                covered += atoms;
                phosphate = Some((to.id(), head));
            }
            (Some(to), None) => {
                let (chain, ester) = acyl(to)?;
                if ester != oxygen {
                    return None;
                }
                // Its carbons and the oxygen of its C=O.
                covered += chain.carbons.len() + 1;
                chains.push(chain);
            }
            _ => return None,
        }
    }
    if chains.is_empty() || covered != heavy_atoms {
        return None;
    }
    let glycerol = glycerol.map(AtomRef::id);
    Some(match phosphate {
        None => Lipid::Glyceride(Glyceride { glycerol, chains }),
        Some((phosphorus, head)) => Lipid::Phospholipid(Phospholipid {
            glycerol,
            chains,
            phosphorus,
            head,
        }),
    })
}

/// The head group on phosphorus `p`, which is on glycerol's oxygen `from`,
/// and how many atoms the phosphate and its head group are, not counting
/// hydrogens.
fn head_group(p: AtomRef<'_>, from: AtomRef<'_>) -> Option<(HeadGroup, usize)> {
    let mol = p.molecule();
    let oxygens: Vec<AtomRef<'_>> = p.heavy_neighbours().filter(|to| *to != from).collect();
    if oxygens.len() != 3 || oxygens.iter().any(|o| !is(*o, Element::Oxygen)) {
        return None;
    }
    let mut joined = oxygens.iter().filter(|o| o.heavy_neighbours().count() > 1);
    let head = match (joined.next(), joined.next()) {
        (None, _) => return Some((HeadGroup::None, 4)),
        (Some(oxygen), None) => head_atoms(mol, p.id(), *oxygen)?,
        _ => return None,
    };
    let named = heads().name(0, mol, &head).unwrap_or(HeadGroup::Other);
    let heavy_atoms = head
        .iter()
        .filter(|&&id| !is(mol.atom(id), Element::Hydrogen));
    Some((named, 4 + heavy_atoms.count()))
}

/// Everything past `oxygen`, away from phosphorus `p`, hydrogens that are
/// atoms among it. `None` if that comes back round to the phosphorus.
fn head_atoms(mol: &Molecule, p: AtomId, oxygen: AtomRef<'_>) -> Option<Vec<AtomId>> {
    let mut seen = AtomMap::new(mol, false);
    seen[oxygen.id()] = true;
    let mut stack: Vec<AtomId> = oxygen
        .heavy_neighbours()
        .map(|to| to.id())
        .filter(|&id| id != p)
        .collect();
    let mut atoms = Vec::new();
    while let Some(id) = stack.pop() {
        if id == p {
            return None;
        }
        if std::mem::replace(&mut seen[id], true) {
            continue;
        }
        atoms.push(id);
        stack.extend(mol.atom(id).neighbours().map(|to| to.id()));
    }
    Some(atoms)
}

/// The head groups, cut from [`HEADS`] the way one is cut from any
/// molecule.
fn heads() -> &'static Named<HeadGroup> {
    static HEADS_CUT: OnceLock<Named<HeadGroup>> = OnceLock::new();
    HEADS_CUT.get_or_init(|| {
        let mut named = Named::new();
        for (head, smiles) in HEADS {
            let mol = reference(smiles);
            let p = mol.atoms().find(|atom| is(*atom, Element::Phosphorus));
            let cut = p.and_then(|p| {
                let oxygen = p
                    .heavy_neighbours()
                    .find(|o| o.heavy_neighbours().count() > 1)?;
                head_atoms(&mol, p.id(), oxygen)
            });
            let atoms = cut.unwrap_or_else(|| panic!("{smiles}"));
            named.add(head, 0, &mol, &atoms, &[]);
        }
        named
    })
}

/// The steroid nucleus: three rings of six carbons and one of five, fused
/// in a row, each of the two in the middle bent as phenanthrene is.
fn steroid(mol: &Molecule) -> Option<Steroid> {
    mol.ring_systems().iter().find_map(|system| {
        let rings: Vec<_> = mol.rings_of(system.id()).collect();
        let carbons = system
            .atoms()
            .iter()
            .all(|&id| mol.atom(id).element == Element::Carbon);
        let mut sizes: Vec<usize> = rings.iter().map(|ring| ring.len()).collect();
        sizes.sort();
        if system.atoms().len() != 17 || !carbons || sizes != [5, 6, 6, 6] {
            return None;
        }
        // The bond each ring shares with each other ring it is fused to.
        let fused = |i: usize| -> Vec<(AtomId, AtomId)> {
            (0..4)
                .filter(|&j| j != i)
                .flat_map(|j| {
                    let other = rings[j].bonds();
                    rings[i].bonds().iter().filter(move |b| other.contains(b))
                })
                .map(|&bond| mol.bond(bond).atoms())
                .collect()
        };
        let mut ends = 0;
        for (i, ring) in rings.iter().enumerate() {
            match fused(i)[..] {
                [_] => ends += 1,
                // Bent: an atom of one shared bond is bonded to an atom
                // of the other.
                [(a, b), (c, d)] if ring.len() == 6 => {
                    let apart = ![c, d].contains(&a) && ![c, d].contains(&b);
                    let beside = [a, b]
                        .iter()
                        .any(|&x| [c, d].iter().any(|&y| mol.bond_between(x, y).is_some()));
                    if !apart || !beside {
                        return None;
                    }
                }
                _ => return None,
            }
        }
        (ends == 2).then(|| Steroid {
            nucleus: system.atoms().to_vec(),
        })
    })
}
