//! Finding a molecule's functional groups: [`functional_groups`].

use mm_core::{AtomId, AtomRef, BondOrder, Element, Huckel, Molecule};

use crate::neutralise;

/// How many carbons are on the carbon of an alcohol, or on the nitrogen of
/// an amine.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Degree {
    Primary,
    Secondary,
    Tertiary,
}

/// The kinds of functional group that are found.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum GroupKind {
    /// A C=C that is not part of an aromatic ring.
    Alkene,
    /// A C≡C.
    Alkyne,
    /// An aromatic ring, stated so or by Hückel's rule.
    Arene,
    /// An OH on a carbon with single bonds only.
    Alcohol(Degree),
    /// An OH on a carbon of an aromatic ring.
    Phenol,
    /// An OH on a carbon of a C=C.
    Enol,
    /// An oxygen between two carbons.
    Ether,
    /// A carbon with an OH and another oxygen, as the anomeric carbon of a
    /// sugar's ring.
    Hemiacetal,
    /// A carbon with two oxygens that each go on to a carbon.
    Acetal,
    Aldehyde,
    Ketone,
    CarboxylicAcid,
    Ester,
    Amide,
    /// A nitrogen with single bonds to carbons only, none of them a C=O.
    Amine(Degree),
    Nitrile,
    Nitro,
    Thiol,
    /// A sulfur between two carbons.
    Sulfide,
    Disulfide,
    /// F, Cl, Br or I on a carbon.
    Halide,
    /// A phosphorus with four oxygens, whatever is on them.
    Phosphate,
}

impl GroupKind {
    /// The group's name: `secondary alcohol`.
    pub const fn name(self) -> &'static str {
        use Degree::*;
        match self {
            GroupKind::Alkene => "alkene",
            GroupKind::Alkyne => "alkyne",
            GroupKind::Arene => "aromatic ring",
            GroupKind::Alcohol(Primary) => "primary alcohol",
            GroupKind::Alcohol(Secondary) => "secondary alcohol",
            GroupKind::Alcohol(Tertiary) => "tertiary alcohol",
            GroupKind::Phenol => "phenol",
            GroupKind::Enol => "enol",
            GroupKind::Ether => "ether",
            GroupKind::Hemiacetal => "hemiacetal",
            GroupKind::Acetal => "acetal",
            GroupKind::Aldehyde => "aldehyde",
            GroupKind::Ketone => "ketone",
            GroupKind::CarboxylicAcid => "carboxylic acid",
            GroupKind::Ester => "ester",
            GroupKind::Amide => "amide",
            GroupKind::Amine(Primary) => "primary amine",
            GroupKind::Amine(Secondary) => "secondary amine",
            GroupKind::Amine(Tertiary) => "tertiary amine",
            GroupKind::Nitrile => "nitrile",
            GroupKind::Nitro => "nitro group",
            GroupKind::Thiol => "thiol",
            GroupKind::Sulfide => "sulfide",
            GroupKind::Disulfide => "disulfide",
            GroupKind::Halide => "halide",
            GroupKind::Phosphate => "phosphate",
        }
    }
}

/// One functional group of a molecule.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FunctionalGroup {
    pub kind: GroupKind,
    /// The group's atoms: its carbon or carbons first, then the rest.
    /// Hydrogens are not listed.
    pub atoms: Vec<AtomId>,
}

/// The functional groups of `mol`, in order of the first atom of each.
///
/// Charges that a hydrogen accounts for are taken off first
/// ([`neutralise`]), so a carboxylate is a carboxylic acid and an ammonium
/// an amine. Hydrogen counts must be known.
///
/// An atom other than carbon and hydrogen that is in no group returned is
/// in something not known here: a urea, a carbamate, an anhydride, an acyl
/// halide, a sulfonate, a quaternary nitrogen, a nitrogen in an aromatic
/// ring. A group is not hidden by a larger one it is part of, except that
/// the oxygens of an acid, ester, acetal or phosphate and the nitrogen of
/// an amide are not also an alcohol, ether or amine.
pub fn functional_groups(mol: &Molecule) -> Vec<FunctionalGroup> {
    let mol = &neutralise(mol);
    let mut found = Found {
        groups: Vec::new(),
        used: vec![false; mol.len()],
    };
    for atom in mol.atoms() {
        carbonyl(atom, &mut found);
    }
    // Found together and then marked, as two acetals can share an oxygen.
    let acetals: Vec<FunctionalGroup> = mol
        .atoms()
        .filter_map(|atom| acetal(atom, &found.used))
        .collect();
    for group in acetals {
        found.add(group.kind, group.atoms);
    }
    for atom in mol.atoms() {
        phosphate_or_nitro(atom, &mut found);
    }
    for atom in mol.atoms() {
        if !found.used[atom.id().index()] && atom.charge == 0 {
            lone(atom, &mut found);
        }
    }
    carbon_only(mol, &mut found);
    found.groups.sort_by_key(|group| group.atoms[0]);
    found.groups
}

struct Found {
    groups: Vec<FunctionalGroup>,
    /// The atoms other than carbon that a group has taken.
    used: Vec<bool>,
}

impl Found {
    fn add(&mut self, kind: GroupKind, atoms: Vec<AtomId>) {
        for &id in &atoms {
            self.used[id.index()] = true;
        }
        self.groups.push(FunctionalGroup { kind, atoms });
    }
}

fn is(atom: AtomRef<'_>, element: Element) -> bool {
    atom.element == element
}

/// The neighbours of `atom` that are not hydrogen.
fn heavy<'m>(atom: AtomRef<'m>) -> impl Iterator<Item = AtomRef<'m>> {
    atom.neighbours()
        .map(|(to, _)| to)
        .filter(|to| !is(*to, Element::Hydrogen))
}

/// The hydrogens on `atom`, as a count and as atoms.
fn hydrogens(atom: AtomRef<'_>) -> usize {
    let atoms = atom.neighbours().count() - heavy(atom).count();
    usize::from(atom.hydrogens.unwrap_or(0)) + atoms
}

fn single_bonds_only(atom: AtomRef<'_>) -> bool {
    atom.neighbours()
        .all(|(_, bond)| bond.order() == BondOrder::Single)
}

/// Whether `atom` has a double or triple bond to something not carbon.
fn multiple_to_hetero(atom: AtomRef<'_>) -> bool {
    atom.neighbours()
        .any(|(to, bond)| bond.order() != BondOrder::Single && !is(to, Element::Carbon))
}

fn in_aromatic_ring(atom: AtomRef<'_>) -> bool {
    atom.rings()
        .any(|ring| ring.is_stated_aromatic() || ring.huckel() == Huckel::Aromatic)
}

/// The groups of a C=O: aldehyde, ketone, acid, ester and amide.
fn carbonyl(c: AtomRef<'_>, found: &mut Found) {
    if !is(c, Element::Carbon) {
        return;
    }
    let mut double = None;
    let mut others = Vec::new();
    for (to, bond) in c.neighbours() {
        match bond.order() {
            _ if is(to, Element::Hydrogen) => {}
            BondOrder::Single => others.push(to),
            BondOrder::Double if is(to, Element::Oxygen) && double.is_none() => double = Some(to),
            _ => return,
        }
    }
    let Some(oxygen) = double else {
        return;
    };
    let hetero: Vec<AtomRef<'_>> = others
        .iter()
        .copied()
        .filter(|to| !is(*to, Element::Carbon))
        .collect();
    let (kind, other) = match hetero[..] {
        [] if hydrogens(c) > 0 => (GroupKind::Aldehyde, None),
        [] if others.len() == 2 => (GroupKind::Ketone, None),
        [o] if is(o, Element::Oxygen) && hydrogens(o) == 1 => (GroupKind::CarboxylicAcid, Some(o)),
        // The oxygen's other carbon is no C=O: that is an anhydride.
        [o] if is(o, Element::Oxygen)
            && heavy(o)
                .all(|to| is(to, Element::Carbon) && (to == c || !multiple_to_hetero(to)))
            && heavy(o).count() == 2 =>
        {
            (GroupKind::Ester, Some(o))
        }
        [n] if is(n, Element::Nitrogen) && n.charge == 0 && single_bonds_only(n) => {
            (GroupKind::Amide, Some(n))
        }
        _ => return,
    };
    let mut atoms = vec![c.id(), oxygen.id()];
    atoms.extend(other.map(AtomRef::id));
    found.add(kind, atoms);
}

/// A carbon with two or more oxygens not yet used, each an OH or going on
/// to a carbon.
fn acetal(c: AtomRef<'_>, used: &[bool]) -> Option<FunctionalGroup> {
    if !is(c, Element::Carbon) || !single_bonds_only(c) {
        return None;
    }
    let oxygens: Vec<AtomRef<'_>> = heavy(c)
        .filter(|o| {
            is(*o, Element::Oxygen)
                && !used[o.id().index()]
                && o.charge == 0
                && heavy(*o).all(|to| is(to, Element::Carbon))
        })
        .collect();
    if oxygens.len() < 2 {
        return None;
    }
    let kind = if oxygens.iter().any(|o| hydrogens(*o) > 0) {
        GroupKind::Hemiacetal
    } else {
        GroupKind::Acetal
    };
    let mut atoms = vec![c.id()];
    atoms.extend(oxygens.iter().map(|o| o.id()));
    Some(FunctionalGroup { kind, atoms })
}

fn phosphate_or_nitro(atom: AtomRef<'_>, found: &mut Found) {
    let oxygens: Vec<AtomId> = heavy(atom)
        .filter(|to| is(*to, Element::Oxygen))
        .map(|o| o.id())
        .collect();
    let others = heavy(atom).count() - oxygens.len();
    let kind = match atom.element {
        Element::Phosphorus if oxygens.len() == 4 && others == 0 => GroupKind::Phosphate,
        Element::Nitrogen
            if oxygens.len() == 2
                && others == 1
                && heavy(atom).all(|to| {
                    is(to, Element::Carbon) || (is(to, Element::Oxygen) && to.degree() == 1)
                }) =>
        {
            GroupKind::Nitro
        }
        _ => return,
    };
    let mut atoms = vec![atom.id()];
    atoms.extend(oxygens);
    found.add(kind, atoms);
}

/// The groups of one atom that is not carbon, and the carbons it is on.
fn lone(atom: AtomRef<'_>, found: &mut Found) {
    let around: Vec<AtomRef<'_>> = heavy(atom).collect();
    let carbons = around.iter().filter(|to| is(**to, Element::Carbon)).count();
    // On carbons only, by single bonds, none of them a C=O or the like.
    let plain = single_bonds_only(atom)
        && carbons == around.len()
        && carbons > 0
        && !around.iter().any(|c| multiple_to_hetero(*c));
    let degree = match carbons {
        1 => Degree::Primary,
        2 => Degree::Secondary,
        _ => Degree::Tertiary,
    };
    let kind = match atom.element {
        Element::Oxygen if plain && carbons == 1 && hydrogens(atom) == 1 => {
            let c = around[0];
            let beside = heavy(c).filter(|to| is(*to, Element::Carbon)).count();
            if in_aromatic_ring(c) {
                GroupKind::Phenol
            } else if !single_bonds_only(c) {
                GroupKind::Enol
            } else {
                GroupKind::Alcohol(match beside {
                    0 | 1 => Degree::Primary,
                    2 => Degree::Secondary,
                    _ => Degree::Tertiary,
                })
            }
        }
        Element::Oxygen if plain && carbons == 2 => GroupKind::Ether,
        Element::Nitrogen if plain && !in_aromatic_ring(atom) => GroupKind::Amine(degree),
        Element::Nitrogen
            if around.len() == 1
                && atom.neighbours().all(|(to, bond)| {
                    is(to, Element::Carbon) && bond.order() == BondOrder::Triple
                }) =>
        {
            GroupKind::Nitrile
        }
        Element::Sulfur if plain && carbons == 1 && hydrogens(atom) == 1 => GroupKind::Thiol,
        Element::Sulfur if plain && carbons == 2 && !in_aromatic_ring(atom) => GroupKind::Sulfide,
        Element::Sulfur if single_bonds_only(atom) && carbons == 1 && around.len() == 2 => {
            // C–S–S–C, found from the first of its sulfurs.
            let Some(other) = around.iter().find(|to| {
                is(**to, Element::Sulfur)
                    && single_bonds_only(**to)
                    && heavy(**to).count() == 2
                    && heavy(**to).any(|c| is(c, Element::Carbon))
            }) else {
                return;
            };
            let carbon =
                |s: AtomRef<'_>| heavy(s).find(|c| is(*c, Element::Carbon)).map(|c| c.id());
            let atoms = [
                carbon(atom),
                carbon(*other),
                Some(atom.id()),
                Some(other.id()),
            ];
            found.add(GroupKind::Disulfide, atoms.into_iter().flatten().collect());
            return;
        }
        Element::Fluorine | Element::Chlorine | Element::Bromine | Element::Iodine
            if plain && carbons == 1 =>
        {
            GroupKind::Halide
        }
        _ => return,
    };
    let mut atoms: Vec<AtomId> = around.iter().map(|c| c.id()).collect();
    atoms.push(atom.id());
    found.add(kind, atoms);
}

/// Double and triple bonds between carbons, and aromatic rings.
fn carbon_only(mol: &Molecule, found: &mut Found) {
    let aromatic: Vec<_> = mol
        .rings()
        .iter()
        .filter(|ring| ring.is_stated_aromatic() || ring.huckel() == Huckel::Aromatic)
        .collect();
    for ring in &aromatic {
        found.add(GroupKind::Arene, ring.atoms().to_vec());
    }
    for atom in mol.atoms().filter(|atom| is(*atom, Element::Carbon)) {
        for (to, bond) in atom.neighbours() {
            if !is(to, Element::Carbon) || to.id() < atom.id() {
                continue;
            }
            let kind = match bond.order() {
                BondOrder::Single => continue,
                BondOrder::Double => GroupKind::Alkene,
                BondOrder::Triple => GroupKind::Alkyne,
            };
            let in_ring = |id| aromatic.iter().any(|ring| ring.contains(id));
            let ring_bond = bond.is_aromatic() || (in_ring(atom.id()) && in_ring(to.id()));
            if !ring_bond {
                found.add(kind, vec![atom.id(), to.id()]);
            }
        }
    }
}
