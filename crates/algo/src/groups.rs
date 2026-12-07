//! Finds the functional groups of a molecule: [`functional_groups`].

use mm_core::{
    Aromaticity, AtomId, AtomMap, AtomRef, BondOrder, Element, Molecule, UnknownHydrogens,
};

use crate::neutralise;

/// The number of carbons bonded to the carbon of an alcohol, or to the
/// nitrogen of an amine.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Degree {
    Primary,
    Secondary,
    Tertiary,
}

/// The kinds of functional group that [`functional_groups`] finds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum GroupKind {
    /// A C=C double bond that is not part of an aromatic ring.
    Alkene,
    /// A C≡C triple bond.
    Alkyne,
    /// A ring that is aromatic by [`Aromaticity::default`].
    Arene,
    /// An OH group on a carbon that has single bonds only.
    Alcohol(Degree),
    /// An OH group on a carbon of an aromatic ring.
    Phenol,
    /// An OH group on a carbon of a C=C double bond.
    Enol,
    /// An oxygen bonded to two carbons.
    Ether,
    /// A carbon with an OH group and a second oxygen, such as the anomeric
    /// carbon of a sugar ring.
    Hemiacetal,
    /// A carbon with two oxygens, each bonded to a second carbon.
    Acetal,
    Aldehyde,
    Ketone,
    CarboxylicAcid,
    Ester,
    Amide,
    /// A nitrogen with single bonds to carbons only, where none of the
    /// carbons is a C=O.
    Amine(Degree),
    Nitrile,
    Nitro,
    Thiol,
    /// A sulfur bonded to two carbons.
    Sulfide,
    Disulfide,
    /// F, Cl, Br or I on a carbon.
    Halide,
    /// A phosphorus bonded to four oxygens, with any substituents on the
    /// oxygens.
    Phosphate,
}

impl GroupKind {
    /// Returns the name of the group, for example `secondary alcohol`.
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
    /// The atoms of the group: its carbon or carbons first, then the other
    /// atoms. An aromatic ring lists its ring atoms in the order the ring
    /// has them. Hydrogens are not included.
    pub atoms: Vec<AtomId>,
}

/// Returns the functional groups of `mol`, in order of the first atom of
/// each group.
///
/// Charges that a change in hydrogen count can remove are removed first
/// ([`neutralise`]). A carboxylate is therefore reported as a carboxylic
/// acid, and an ammonium as an amine.
///
/// An atom other than carbon and hydrogen that is in no returned group is
/// part of a group that this function does not recognise. Examples are a
/// urea, a carbamate, an anhydride, an acyl halide, a sulfonate, a
/// quaternary nitrogen and a nitrogen in an aromatic ring.
///
/// An atom or bond is aromatic if it is in a ring that is aromatic by
/// [`Aromaticity::default`], which is the rule that substructure search
/// also uses. A ring that the source marks as aromatic but that fails
/// Hückel's rule is therefore not a [`GroupKind::Arene`].
///
/// A group is reported even when it is part of a larger group, with one
/// exception: the oxygens of an acid, ester, acetal or phosphate and the
/// nitrogen of an amide are not also reported as an alcohol, ether or
/// amine.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the hydrogen count of any atom is
/// unknown ([`Molecule::check_hydrogens`]). The hydrogen count
/// distinguishes an alcohol from an ether.
pub fn functional_groups(mol: &Molecule) -> Result<Vec<FunctionalGroup>, UnknownHydrogens> {
    mol.check_hydrogens()?;
    Ok(groups_of(mol))
}

/// Implements [`functional_groups`] for a molecule whose hydrogen counts
/// are known.
fn groups_of(mol: &Molecule) -> Vec<FunctionalGroup> {
    let mol = &neutralise(mol);
    let mut found = Found {
        groups: Vec::new(),
        used: AtomMap::new(mol, false),
    };
    for atom in mol.atoms() {
        carbonyl(atom, &mut found);
    }
    // Find all acetals first and mark them after. Two acetals can share an
    // oxygen.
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
        if !found.used[atom.id()] && atom.charge == 0 {
            lone(atom, &mut found);
        }
    }
    carbon_only(mol, &mut found);
    found.groups.sort_by_key(|group| group.atoms[0]);
    found.groups
}

struct Found {
    groups: Vec<FunctionalGroup>,
    /// The atoms that are already in a group. Only the entries for atoms
    /// other than carbon are read.
    used: AtomMap<bool>,
}

impl Found {
    fn add(&mut self, kind: GroupKind, atoms: Vec<AtomId>) {
        for &id in &atoms {
            self.used[id] = true;
        }
        self.groups.push(FunctionalGroup { kind, atoms });
    }
}

fn is(atom: AtomRef<'_>, element: Element) -> bool {
    atom.element == element
}

fn single_bonds_only(atom: AtomRef<'_>) -> bool {
    atom.bonds()
        .all(|(bond, _)| bond.order() == BondOrder::Single)
}

/// Returns `true` if `atom` has a double or triple bond to an atom that is
/// not carbon.
fn multiple_to_hetero(atom: AtomRef<'_>) -> bool {
    atom.bonds()
        .any(|(bond, to)| bond.order() != BondOrder::Single && !is(to, Element::Carbon))
}

/// Finds the groups of a C=O at carbon `c`: aldehyde, ketone, carboxylic
/// acid, ester and amide.
fn carbonyl(c: AtomRef<'_>, found: &mut Found) {
    if !is(c, Element::Carbon) {
        return;
    }
    let mut double = None;
    let mut others = Vec::new();
    for (bond, to) in c.bonds() {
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
        [] if c.hydrogen_count() > 0 => (GroupKind::Aldehyde, None),
        [] if others.len() == 2 => (GroupKind::Ketone, None),
        [o] if is(o, Element::Oxygen) && o.hydrogen_count() == 1 => {
            (GroupKind::CarboxylicAcid, Some(o))
        }
        // The other carbon on the oxygen must not be a C=O. If it is, the
        // group is an anhydride.
        [o] if is(o, Element::Oxygen)
            && o.heavy_neighbours()
                .all(|to| is(to, Element::Carbon) && (to == c || !multiple_to_hetero(to)))
            && o.heavy_neighbours().count() == 2 =>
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

/// Returns the acetal or hemiacetal at carbon `c`, if there is one: a
/// carbon with two or more oxygens that are not yet in a group, each of
/// which is an OH or is bonded to a second carbon.
fn acetal(c: AtomRef<'_>, used: &AtomMap<bool>) -> Option<FunctionalGroup> {
    if !is(c, Element::Carbon) || !single_bonds_only(c) {
        return None;
    }
    let oxygens: Vec<AtomRef<'_>> = c
        .heavy_neighbours()
        .filter(|o| {
            is(*o, Element::Oxygen)
                && !used[o.id()]
                && o.charge == 0
                && o.heavy_neighbours().all(|to| is(to, Element::Carbon))
        })
        .collect();
    if oxygens.len() < 2 {
        return None;
    }
    let kind = if oxygens.iter().any(|o| o.hydrogen_count() > 0) {
        GroupKind::Hemiacetal
    } else {
        GroupKind::Acetal
    };
    let mut atoms = vec![c.id()];
    atoms.extend(oxygens.iter().map(|o| o.id()));
    Some(FunctionalGroup { kind, atoms })
}

fn phosphate_or_nitro(atom: AtomRef<'_>, found: &mut Found) {
    let oxygens: Vec<AtomId> = atom
        .heavy_neighbours()
        .filter(|to| is(*to, Element::Oxygen))
        .map(|o| o.id())
        .collect();
    let others = atom.heavy_neighbours().count() - oxygens.len();
    let kind = match atom.element {
        Element::Phosphorus if oxygens.len() == 4 && others == 0 => GroupKind::Phosphate,
        Element::Nitrogen
            if oxygens.len() == 2
                && others == 1
                && atom.heavy_neighbours().all(|to| {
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

/// Finds the groups of a single atom that is not carbon, together with
/// the carbons it is bonded to.
fn lone(atom: AtomRef<'_>, found: &mut Found) {
    let around: Vec<AtomRef<'_>> = atom.heavy_neighbours().collect();
    let carbons = around.iter().filter(|to| is(**to, Element::Carbon)).count();
    // Single bonds to carbons only, and no carbon has a multiple bond to a
    // heteroatom.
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
        Element::Oxygen if plain && carbons == 1 && atom.hydrogen_count() == 1 => {
            let c = around[0];
            let beside = c
                .heavy_neighbours()
                .filter(|to| is(*to, Element::Carbon))
                .count();
            if c.in_aromatic_ring(Aromaticity::default()) {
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
        Element::Nitrogen if plain && !atom.in_aromatic_ring(Aromaticity::default()) => {
            GroupKind::Amine(degree)
        }
        Element::Nitrogen
            if around.len() == 1
                && atom.bonds().all(|(bond, to)| {
                    is(to, Element::Carbon) && bond.order() == BondOrder::Triple
                }) =>
        {
            GroupKind::Nitrile
        }
        Element::Sulfur if plain && carbons == 1 && atom.hydrogen_count() == 1 => GroupKind::Thiol,
        Element::Sulfur
            if plain && carbons == 2 && !atom.in_aromatic_ring(Aromaticity::default()) =>
        {
            GroupKind::Sulfide
        }
        Element::Sulfur if single_bonds_only(atom) && carbons == 1 && around.len() == 2 => {
            // C–S–S–C. The code records the group at its first sulfur.
            let Some(other) = around.iter().find(|to| {
                is(**to, Element::Sulfur)
                    && single_bonds_only(**to)
                    && to.heavy_neighbours().count() == 2
                    && to.heavy_neighbours().any(|c| is(c, Element::Carbon))
            }) else {
                return;
            };
            let carbon = |s: AtomRef<'_>| {
                s.heavy_neighbours()
                    .find(|c| is(*c, Element::Carbon))
                    .map(|c| c.id())
            };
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

/// Finds double and triple bonds between carbons, and aromatic rings.
fn carbon_only(mol: &Molecule, found: &mut Found) {
    let aromatic: Vec<_> = mol
        .rings()
        .iter()
        .filter(|ring| ring.is_aromatic(Aromaticity::default()))
        .collect();
    for ring in &aromatic {
        found.add(GroupKind::Arene, ring.atoms().to_vec());
    }
    for atom in mol.atoms().filter(|atom| is(*atom, Element::Carbon)) {
        for (bond, to) in atom.bonds() {
            if !is(to, Element::Carbon) || to.id() < atom.id() {
                continue;
            }
            let kind = match bond.order() {
                BondOrder::Single => continue,
                BondOrder::Double => GroupKind::Alkene,
                BondOrder::Triple => GroupKind::Alkyne,
            };
            let in_aromatic_ring = aromatic
                .iter()
                .any(|ring| ring.bonds().contains(&bond.id()));
            if !in_aromatic_ring {
                found.add(kind, vec![atom.id(), to.id()]);
            }
        }
    }
}
