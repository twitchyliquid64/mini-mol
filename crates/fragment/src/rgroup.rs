//! R-group decomposition: see [`decompose_r_groups`].

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use mm_algo::components;
use mm_core::{Atom, AtomId, AtomMap, BondOrder, CheckedMolecule, Hydrogens, MoleculeBuilder};
use mm_parse::smiles;
use mm_query::{Match, MatchOptions, Query, Target, Uniqueness};
use thiserror::Error;

use crate::build::build_with_inferred_counts;
use crate::replace::{Cut, Keep, part};

/// The reason that [`decompose_r_groups`] cannot use a core.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum RGroupError {
    /// Each atom of the core is an attachment point, or a plain hydrogen
    /// atom on another atom, so the core has no atom to find in a
    /// molecule. `[1*][2*]` is such a core.
    #[error("the core has no atom that is not an attachment point")]
    EmptyCore,
    /// Two attachment points of the core have the same label.
    #[error("two attachment points of the core have the label {0}")]
    RepeatedLabel(u16),
}

/// The settings of [`decompose_r_groups`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct RGroupOptions {
    /// If `true`, a molecule with a substituent on a core atom that has no
    /// attachment point in the core gets no row. If `false`, which is the
    /// default, that core atom gets a new label.
    pub only_at_labels: bool,
}

/// The R groups of one molecule, from [`RGroups::rows`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RGroupRow {
    groups: BTreeMap<u16, CheckedMolecule>,
}

impl RGroupRow {
    /// Returns the R group with the label `label`.
    ///
    /// The R group is the part of the molecule on the core atom with that
    /// label, with a wildcard atom in the place of the core atom. The
    /// isotope of the wildcard atom is the label: `[1*]C` is a methyl
    /// group at R1. The R group is `[1*H]`, a wildcard atom with one
    /// hydrogen, if the core atom has a hydrogen and no substituent.
    ///
    /// Returns `None` if the core atom has no substituent and no hydrogen,
    /// or if the decomposition has no such label.
    pub fn group(&self, label: u16) -> Option<&CheckedMolecule> {
        self.groups.get(&label)
    }

    /// Returns each label with its R group, in the order of the labels.
    pub fn groups(&self) -> impl Iterator<Item = (u16, &CheckedMolecule)> {
        self.groups.iter().map(|(&label, group)| (label, group))
    }
}

/// A table of R groups, from [`decompose_r_groups`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RGroups {
    core: CheckedMolecule,
    labels: Vec<u16>,
    rows: Vec<Option<RGroupRow>>,
}

impl RGroups {
    /// Returns the core with one wildcard atom for each label. The isotope
    /// of the wildcard atom is the label, as in `[1*]c1ccccc1[2*]`.
    pub fn core(&self) -> &CheckedMolecule {
        &self.core
    }

    /// Returns the labels, in ascending order: the labels of the given
    /// core, and the labels that the decomposition added.
    pub fn labels(&self) -> &[u16] {
        &self.labels
    }

    /// Returns one row for each molecule, in the order of the molecules.
    /// The row is `None` if the molecule does not have the core.
    pub fn rows(&self) -> &[Option<RGroupRow>] {
        &self.rows
    }
}

/// The core of a decomposition: the atoms to find, and the labels of the
/// attachment points on each atom.
struct Core {
    /// The core without its attachment points.
    skeleton: CheckedMolecule,
    query: Query,
    /// The atom of `skeleton` for each atom of `query`, in order.
    atoms: Vec<AtomId>,
    /// The labels on each atom of `skeleton`.
    labels: AtomMap<Vec<u16>>,
}

impl Core {
    fn new(core: &CheckedMolecule) -> Result<Core, RGroupError> {
        // An attachment point is a wildcard atom with a label and one
        // bond.
        let is_attachment = |id: AtomId| {
            let atom = core.atom(id);
            atom.is_wildcard() && atom.isotope.is_some() && atom.degree() == 1
        };
        let mut used = HashSet::new();
        let repeated = core
            .atoms()
            .filter(|atom| is_attachment(atom.id()))
            .filter_map(|atom| atom.isotope)
            .find(|&label| !used.insert(label));
        if let Some(label) = repeated {
            return Err(RGroupError::RepeatedLabel(label));
        }

        let has_attachment = |id: AtomId| core.atom(id).neighbours().any(|n| is_attachment(n.id()));
        let mut builder = MoleculeBuilder::new();
        let map = builder.append(core, |atom| {
            (!is_attachment(atom.id())).then(|| Atom {
                // A hydrogen replaces each attachment point.
                hydrogens: atom.hydrogens.filter(|_| !has_attachment(atom.id())),
                ..*atom
            })
        });
        let skeleton = build_with_inferred_counts(builder, core, &map);

        let mut labels: AtomMap<Vec<u16>> = AtomMap::new(&skeleton, Vec::new());
        for atom in core.atoms().filter(|atom| is_attachment(atom.id())) {
            let on = atom
                .neighbours()
                .next()
                .and_then(|neighbour| map[neighbour.id()]);
            if let (Some(on), Some(label)) = (on, atom.isotope) {
                labels[on].push(label);
            }
        }
        for on in skeleton.atoms() {
            labels[on.id()].sort_unstable();
        }

        // `Query::from_molecule` leaves out each plain hydrogen atom.
        let atoms: Vec<AtomId> = skeleton
            .atoms()
            .filter(|atom| !atom.is_plain_hydrogen())
            .map(|atom| atom.id())
            .collect();
        if atoms.is_empty() {
            return Err(RGroupError::EmptyCore);
        }
        let query = Query::from_molecule(&skeleton);
        Ok(Core {
            skeleton,
            query,
            atoms,
            labels,
        })
    }
}

/// The result for one molecule that has the core.
struct Found {
    /// The R group of each label that has a substituent.
    groups: BTreeMap<u16, CheckedMolecule>,
    /// For each atom of [`Core::atoms`], `true` if the atom of the
    /// molecule has a hydrogen.
    has_hydrogen: Vec<bool>,
}

/// One way to put the core on a molecule.
struct Placement {
    /// The atom of the molecule for each atom of [`Core::atoms`].
    atoms: Vec<AtomId>,
    /// For each atom of [`Core::atoms`], its neighbours in the molecule
    /// that are not in the core and are not plain hydrogen atoms.
    substituents: Vec<Vec<AtomId>>,
}

impl Placement {
    fn new(molecule: &CheckedMolecule, found: &Match) -> Placement {
        let atoms = found.atoms().to_vec();
        let in_core: HashSet<AtomId> = atoms.iter().copied().collect();
        let substituents = atoms
            .iter()
            .map(|&id| {
                molecule
                    .atom(id)
                    .neighbours()
                    .filter(|other| !in_core.contains(&other.id()) && !other.is_plain_hydrogen())
                    .map(|other| other.id())
                    .collect()
            })
            .collect();
        Placement {
            atoms,
            substituents,
        }
    }

    /// Returns the R groups of this placement: for each label, the
    /// substituents on the core atom with that label.
    ///
    /// `labels` gives the labels of each atom of [`Core::atoms`]. If an
    /// atom has more than one label, its substituents get the labels in
    /// the order of their atoms, and the last label takes each substituent
    /// that is left.
    fn groups(
        &self,
        molecule: &CheckedMolecule,
        labels: &[Vec<u16>],
    ) -> BTreeMap<u16, CheckedMolecule> {
        let cuts: Vec<Cut> = self
            .atoms
            .iter()
            .zip(&self.substituents)
            .zip(labels)
            .enumerate()
            .flat_map(|(position, ((&core, substituents), labels))| {
                let label_at = |index: usize| labels.get(index).or(labels.last()).copied();
                substituents
                    .iter()
                    .enumerate()
                    .filter_map(move |(index, &side)| {
                        let order = molecule.bond_between(core, side)?.order();
                        Some(Cut {
                            core,
                            side,
                            order,
                            position,
                            label: label_at(index)?,
                        })
                    })
            })
            .collect();
        // The plain hydrogen atoms on the core atoms go with the core.
        let removed: Vec<AtomId> = self
            .atoms
            .iter()
            .flat_map(|&id| {
                molecule
                    .atom(id)
                    .neighbours()
                    .filter(|other| other.is_plain_hydrogen())
                    .map(|other| other.id())
                    .chain([id])
            })
            .collect();
        let (side_chains, wildcards) = part(molecule, &removed, &cuts, Keep::SideChains);
        let label_of: HashMap<AtomId, u16> = wildcards
            .iter()
            .zip(&cuts)
            .map(|(&wildcard, cut)| (wildcard, cut.label))
            .collect();

        // A part with no wildcard atom of a cut is not on the core: it is
        // another molecule of the input, such as a counter-ion.
        let mut parts: BTreeMap<u16, Vec<Vec<AtomId>>> = BTreeMap::new();
        for component in components(&side_chains) {
            let on: BTreeSet<u16> = component
                .iter()
                .filter_map(|atom| label_of.get(atom).copied())
                .collect();
            for label in on {
                parts.entry(label).or_default().push(component.clone());
            }
        }
        parts
            .into_iter()
            .map(|(label, components)| {
                let atoms: Vec<AtomId> = components.into_iter().flatten().collect();
                (label, side_chains.fragment(&atoms))
            })
            .collect()
    }
}

/// Finds one core in each of `molecules` and returns the R groups: the
/// parts of each molecule on the atoms of the core.
///
/// # The core
///
/// `core` is a molecule, usually from SMILES. A wildcard atom of the core
/// with a label and one bond is an attachment point: `[1*]c1ccccc1[2*]`
/// has R1 and R2 on two ring atoms beside each other. The attachment
/// points are not searched for. The other atoms of the core are found in
/// each molecule as [`Query::from_molecule`] finds them: the hydrogen
/// counts are not compared, and a wildcard atom with no label matches each
/// atom.
///
/// A core atom with a substituent and no attachment point gets a new
/// label, which is the largest label plus one. A core with no attachment
/// points therefore gets a label for each substituted atom, in the order
/// in which the molecules use them.
///
/// # The R groups
///
/// The R group for a label is the substituent on the core atom with that
/// label, with a wildcard atom in the place of the core atom. The isotope
/// of the wildcard atom is the label. The bond to the wildcard atom has
/// the order of the bond to the core.
///
/// - Two substituents on one core atom are one R group with two parts:
///   `[2*]C.[2*]O`.
/// - A substituent that is bonded to two core atoms has two wildcard
///   atoms, and it is the R group of both labels: `[2*]CCCC[3*]`.
/// - A core atom with a hydrogen and no substituent has the R group
///   `[1*H]`: a wildcard atom with one hydrogen. RDKit writes this group
///   as `[H][*:1]`, and it gives one for each label of each molecule.
///
/// RDKit differs in two more places. It writes a label as an atom class,
/// `C[*:1]`. If an atom of the given core has an attachment point and a
/// molecule has two substituents on it, RDKit adds a label for the second
/// substituent, and this function puts both in the R group of the one
/// label.
///
/// # The match
///
/// A symmetric core can be put on a molecule in more than one way. The
/// function uses the way that is first by these rules, in order:
///
/// 1. the fewest substituted core atoms that have no label;
/// 2. the most R groups that an earlier molecule also has at the same
///    label;
/// 3. the smallest canonical ranks of the matched atoms, in the order of
///    the core atoms. This rule makes the result independent of the order
///    in which the atoms of the molecule are written.
///
/// The result therefore depends on the order of the molecules. RDKit
/// selects the matches with a score over all the molecules, so its labels
/// can differ for a symmetric core.
///
/// # Errors
///
/// Returns [`RGroupError::EmptyCore`] if the core has no atom to find,
/// as in `[1*][2*]`. Returns [`RGroupError::RepeatedLabel`] if
/// two attachment points have the same label.
///
/// ```
/// use mm_fragment::{RGroupOptions, decompose_r_groups};
/// use mm_parse::smiles;
///
/// // R1 is opposite the nitrogen of pyridine and R2 is beside it.
/// let core = smiles::molecule("[1*]c1ccnc([2*])c1")?;
/// let molecules = [
///     smiles::molecule("Cc1ccnc(O)c1")?,
///     smiles::molecule("CCc1ccncc1")?,
///     smiles::molecule("CCO")?,
/// ];
/// let table = decompose_r_groups(&core, &molecules, RGroupOptions::default())?;
/// let written = |row: usize, label: u16| {
///     let row = table.rows()[row].as_ref()?;
///     row.group(label).map(|group| smiles::write_canonical(group))
/// };
/// assert_eq!(table.labels(), [1, 2]);
/// assert_eq!(written(0, 1).as_deref(), Some("[1*]C"));
/// assert_eq!(written(0, 2).as_deref(), Some("[2*]O"));
/// assert_eq!(written(1, 1).as_deref(), Some("[1*]CC"));
/// assert_eq!(written(1, 2).as_deref(), Some("[2*H]"));
/// // Ethanol has no pyridine ring.
/// assert!(table.rows()[2].is_none());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn decompose_r_groups(
    core: &CheckedMolecule,
    molecules: &[CheckedMolecule],
    options: RGroupOptions,
) -> Result<RGroups, RGroupError> {
    let core = Core::new(core)?;
    let every_map = MatchOptions {
        uniqueness: Uniqueness::Mapping,
        ..MatchOptions::default()
    };
    // The labels of each atom of `core.atoms`. A new label is added when a
    // molecule has a substituent on an atom with no label.
    let mut labels: Vec<Vec<u16>> = core
        .atoms
        .iter()
        .map(|&atom| core.labels[atom].clone())
        .collect();
    // The R groups that the earlier molecules have at each label, as
    // canonical SMILES.
    let mut seen: HashMap<u16, HashSet<String>> = HashMap::new();

    let found: Vec<Option<Found>> = molecules
        .iter()
        .map(|molecule| {
            let target = Target::new(molecule);
            let ranking = molecule.canonical_ranking();
            let unlabelled = |placement: &Placement| {
                placement
                    .substituents
                    .iter()
                    .zip(&labels)
                    .filter(|(substituents, labels)| !substituents.is_empty() && labels.is_empty())
                    .count()
            };
            let placements: Vec<Placement> = core
                .query
                .matches(&target, every_map)
                .map(|found| Placement::new(molecule, &found))
                .collect();
            let fewest = placements.iter().map(&unlabelled).min()?;
            if options.only_at_labels && fewest > 0 {
                return None;
            }
            let (_, _, best, groups) = placements
                .into_iter()
                .filter(|placement| unlabelled(placement) == fewest)
                .map(|placement| {
                    let groups = placement.groups(molecule, &labels);
                    let repeated = groups
                        .iter()
                        .filter(|(label, group)| {
                            seen.get(label).is_some_and(|known| {
                                known.contains(&smiles::write_canonical(group))
                            })
                        })
                        .count();
                    let ranks: Vec<u32> = placement
                        .atoms
                        .iter()
                        .map(|&atom| ranking.rank(atom))
                        .collect();
                    (std::cmp::Reverse(repeated), ranks, placement, groups)
                })
                .min_by(|a, b| (&a.0, &a.1).cmp(&(&b.0, &b.1)))?;

            // Each substituted core atom with no label gets the next label.
            let mut next = labels.iter().flatten().copied().max().unwrap_or(0);
            let before = labels.clone();
            for (labels, substituents) in labels.iter_mut().zip(&best.substituents) {
                if labels.is_empty() && !substituents.is_empty() {
                    next += 1;
                    labels.push(next);
                }
            }
            let groups = match labels == before {
                true => groups,
                false => best.groups(molecule, &labels),
            };
            for (&label, group) in &groups {
                seen.entry(label)
                    .or_default()
                    .insert(smiles::write_canonical(group));
            }
            let has_hydrogen = best
                .atoms
                .iter()
                .map(|&id| molecule.atom(id).hydrogen_count() > 0)
                .collect();
            Some(Found {
                groups,
                has_hydrogen,
            })
        })
        .collect();

    let rows = found
        .into_iter()
        .map(|row| {
            let Found {
                mut groups,
                has_hydrogen,
            } = row?;
            for (labels, _) in labels.iter().zip(has_hydrogen).filter(|&(_, has)| has) {
                for &label in labels {
                    groups.entry(label).or_insert_with(|| hydrogen_group(label));
                }
            }
            Some(RGroupRow { groups })
        })
        .collect();
    let mut all: Vec<u16> = labels.iter().flatten().copied().collect();
    all.sort_unstable();
    Ok(RGroups {
        core: labelled_core(&core, &labels),
        labels: all,
        rows,
    })
}

/// Returns the R group of a hydrogen at `label`: a wildcard atom with one
/// hydrogen, which is `[1*H]` for the label 1.
fn hydrogen_group(label: u16) -> CheckedMolecule {
    let mut builder = MoleculeBuilder::new();
    builder.add_atom(Atom {
        isotope: Some(label),
        hydrogens: Some(1),
        ..Atom::wildcard()
    });
    builder
        .build_checked(Hydrogens::AsStated)
        .expect("the atom states its hydrogen count")
}

/// Returns the core with a wildcard atom for each label. `labels` gives
/// the labels of each atom of [`Core::atoms`].
fn labelled_core(core: &Core, labels: &[Vec<u16>]) -> CheckedMolecule {
    let labelled: HashSet<AtomId> = core
        .atoms
        .iter()
        .zip(labels)
        .filter(|(_, labels)| !labels.is_empty())
        .map(|(&atom, _)| atom)
        .collect();
    let mut builder = MoleculeBuilder::new();
    let map = builder.append(&core.skeleton, |atom| {
        Some(Atom {
            // A wildcard atom replaces a hydrogen of the atom.
            hydrogens: atom.hydrogens.filter(|_| !labelled.contains(&atom.id())),
            ..*atom
        })
    });
    for (&atom, labels) in core.atoms.iter().zip(labels) {
        let on = map[atom].expect("each atom of the core is copied");
        for &label in labels {
            let wildcard = builder.add_atom(Atom {
                isotope: Some(label),
                ..Atom::wildcard()
            });
            builder
                .add_bond(on, wildcard, BondOrder::Single)
                .expect("the wildcard atom is new, so the bond is new");
        }
    }
    build_with_inferred_counts(builder, &core.skeleton, &map)
}
