//! Finds the functional groups of a molecule: [`functional_groups`].

use mm_core::{
    Aromaticity, AtomId, AtomMap, AtomRef, BondOrder, BondRef, Element, Molecule, UnknownHydrogens,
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
    /// A C=O carbon with a single bond to F, Cl, Br or I.
    AcylHalide,
    /// Two C=O carbons bonded to one oxygen, as in acetic anhydride.
    Anhydride,
    /// A C=O carbon with a single bond to a sulfur that is bonded to a
    /// second carbon.
    Thioester,
    /// A C=O carbon bonded to a nitrogen and to an oxygen. The oxygen is an
    /// OH or is bonded to a second carbon.
    Carbamate,
    /// A C=O carbon bonded to two nitrogens.
    Urea,
    /// A C=N double bond that is not in an aromatic ring. The nitrogen is
    /// bonded to a hydrogen or a carbon.
    Imine,
    /// A nitrogen with single bonds to carbons only, where one of the
    /// carbons has a C=C double bond that is not in an aromatic ring.
    Enamine,
    /// A C=N double bond where the nitrogen is bonded to an oxygen.
    Oxime,
    /// A C=N double bond where the nitrogen is bonded to a second nitrogen.
    Hydrazone,
    /// A ring of two carbons and one oxygen.
    Epoxide,
    /// A sulfur bonded to one carbon, to two oxygens with no other bond, and
    /// to an oxygen that is bonded to a second carbon.
    SulfonateEster,
    /// A sulfur bonded to one carbon, to two oxygens with no other bond, and
    /// to a nitrogen.
    Sulfonamide,
    /// A sulfur bonded to two carbons and to one oxygen with no other bond.
    Sulfoxide,
    /// A sulfur bonded to two carbons and to two oxygens with no other bond.
    Sulfone,
    /// A carbon with a double bond to a nitrogen and a double bond to an
    /// oxygen, where the nitrogen is bonded to a second carbon: R–N=C=O.
    Isocyanate,
    /// A chain of three nitrogens on a carbon, as in R–N=N⁺=N⁻.
    Azide,
    /// A boron bonded to one carbon and to two OH groups.
    BoronicAcid,
    /// An O–O single bond, where each oxygen is bonded to one carbon or one
    /// hydrogen.
    Peroxide,
    /// A bond between a carbon and a metal ([`Element::is_metal`]).
    Organometallic,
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
            GroupKind::AcylHalide => "acyl halide",
            GroupKind::Anhydride => "anhydride",
            GroupKind::Thioester => "thioester",
            GroupKind::Carbamate => "carbamate",
            GroupKind::Urea => "urea",
            GroupKind::Imine => "imine",
            GroupKind::Enamine => "enamine",
            GroupKind::Oxime => "oxime",
            GroupKind::Hydrazone => "hydrazone",
            GroupKind::Epoxide => "epoxide",
            GroupKind::SulfonateEster => "sulfonate ester",
            GroupKind::Sulfonamide => "sulfonamide",
            GroupKind::Sulfoxide => "sulfoxide",
            GroupKind::Sulfone => "sulfone",
            GroupKind::Isocyanate => "isocyanate",
            GroupKind::Azide => "azide",
            GroupKind::BoronicAcid => "boronic acid",
            GroupKind::Peroxide => "peroxide",
            GroupKind::Organometallic => "organometallic",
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
/// carbonate, a sulfonic acid, a sulfonyl halide, a boronic ester, a
/// thioketone, a quaternary nitrogen and a nitrogen in an aromatic ring.
///
/// An atom or bond is aromatic if it is in a ring that is aromatic by
/// [`Aromaticity::default`], which is the rule that substructure search
/// also uses. A ring that the source marks as aromatic but that fails
/// Hückel's rule is therefore not a [`GroupKind::Arene`].
///
/// A group is reported even when it is part of a larger group, with these
/// exceptions:
///
/// - The oxygens of an acid, ester, anhydride, carbamate, acetal,
///   phosphate, sulfonate ester, oxime, boronic acid or peroxide are not
///   also reported as an alcohol or an ether. The nitrogens of an amide, carbamate, urea,
///   sulfonamide or hydrazone are not also reported as an amine. The sulfur
///   of a thioester is not also reported as a sulfide.
/// - A nitrogen bonded to two C=O or S=O centres is in the group of each.
///   The second nitrogen of a semicarbazone is in a hydrazone and in a
///   urea, and the nitrogen of an N-acyl sulfonamide is in an amide and in
///   a sulfonamide.
/// - A C=O carbon is in one group only. An anhydride is not also an ester,
///   and a carbamate or a urea is not also an amide.
/// - The nitrogen of an enamine is not also reported as an amine, and the
///   oxygen of an epoxide is not also reported as an ether. The C=C of an
///   enamine or an enol is also reported as an alkene.
/// - An organometallic group is one carbon and one metal. A carbon with
///   bonds to two metals gives two groups.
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
        sulfur(atom, &mut found);
        boronic_acid(atom, &mut found);
        azide(atom, &mut found);
        carbon_nitrogen(atom, &mut found);
        peroxide(atom, &mut found);
    }
    organometallic(mol, &mut found);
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
    atom.is(element)
}

fn single_bonds_only(atom: AtomRef<'_>) -> bool {
    atom.bonds()
        .all(|(bond, _)| bond.order() == BondOrder::Single)
}

/// Returns `true` if `atom` has a double or triple bond to an atom that is
/// not carbon, and the bond is not in an aromatic ring.
///
/// A double bond in an aromatic ring is not used, because its position
/// depends on the Kekulé form. Without this rule, the chlorine of
/// 2-chloropyridine is a halide in one Kekulé form and not in the other.
fn multiple_to_hetero(atom: AtomRef<'_>) -> bool {
    atom.bonds().any(|(bond, to)| {
        bond.order() != BondOrder::Single
            && !is(to, Element::Carbon)
            && !bond.in_aromatic_ring(Aromaticity::default())
    })
}

/// Finds the groups of a C=O at carbon `c`: aldehyde, ketone, carboxylic
/// acid, ester, anhydride, amide, acyl halide, thioester, carbamate and
/// urea.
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
            // The oxygen of a C=O has no other bond. The ring oxygen of a
            // pyrylium ion is not a C=O.
            BondOrder::Double
                if is(to, Element::Oxygen)
                    && to.heavy_neighbours().count() == 1
                    && double.is_none() =>
            {
                double = Some(to)
            }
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
    let amide_nitrogen =
        |n: AtomRef<'_>| is(n, Element::Nitrogen) && n.charge == 0 && single_bonds_only(n);
    let (kind, rest) = match hetero[..] {
        [] if c.hydrogen_count() > 0 => (GroupKind::Aldehyde, vec![]),
        [] if others.len() == 2 => (GroupKind::Ketone, vec![]),
        [o] if is(o, Element::Oxygen) && o.hydrogen_count() == 1 => {
            (GroupKind::CarboxylicAcid, vec![o])
        }
        [o] if ester_oxygen(o, c) => (GroupKind::Ester, vec![o]),
        [o] if is(o, Element::Oxygen) => {
            let Some((acyl, acyl_oxygen)) = anhydride_partner(o, c) else {
                return;
            };
            // The group is found from both C=O carbons. Add it once, from
            // the carbon with the lower id.
            if acyl.id() < c.id() {
                return;
            }
            let atoms = vec![c.id(), acyl.id(), oxygen.id(), acyl_oxygen.id(), o.id()];
            found.add(GroupKind::Anhydride, atoms);
            return;
        }
        [n] if amide_nitrogen(n) => (GroupKind::Amide, vec![n]),
        [x] if is_halogen(x) => (GroupKind::AcylHalide, vec![x]),
        [s] if is(s, Element::Sulfur)
            && single_bonds_only(s)
            && s.heavy_neighbours().count() == 2
            && s.heavy_neighbours()
                .all(|to| is(to, Element::Carbon) && (to == c || !multiple_to_hetero(to))) =>
        {
            (GroupKind::Thioester, vec![s])
        }
        [n, o] | [o, n]
            if amide_nitrogen(n)
                && is(o, Element::Oxygen)
                && (o.hydrogen_count() == 1 || ester_oxygen(o, c)) =>
        {
            (GroupKind::Carbamate, vec![o, n])
        }
        [n, m] if amide_nitrogen(n) && amide_nitrogen(m) => (GroupKind::Urea, vec![n, m]),
        _ => return,
    };
    let mut atoms = vec![c.id(), oxygen.id()];
    atoms.extend(rest.into_iter().map(AtomRef::id));
    found.add(kind, atoms);
}

fn is_halogen(atom: AtomRef<'_>) -> bool {
    matches!(
        atom.element(),
        Some(Element::Fluorine | Element::Chlorine | Element::Bromine | Element::Iodine)
    )
}

/// Returns `true` if `o` is the single-bonded oxygen of an ester on the
/// C=O carbon `c`: an oxygen bonded to `c` and to a second carbon, where
/// the second carbon has no double or triple bond to an atom that is not
/// carbon.
fn ester_oxygen(o: AtomRef<'_>, c: AtomRef<'_>) -> bool {
    is(o, Element::Oxygen)
        && o.heavy_neighbours().count() == 2
        && o.heavy_neighbours()
            .all(|to| is(to, Element::Carbon) && (to == c || !multiple_to_hetero(to)))
}

/// Returns the second C=O carbon on the oxygen `o` and the oxygen of its
/// C=O, if `o` joins the C=O carbon `c` to a second C=O carbon.
fn anhydride_partner<'m>(o: AtomRef<'m>, c: AtomRef<'m>) -> Option<(AtomRef<'m>, AtomRef<'m>)> {
    if !single_bonds_only(o) || o.heavy_neighbours().count() != 2 {
        return None;
    }
    let acyl = o.heavy_neighbours().find(|to| *to != c)?;
    if !is(acyl, Element::Carbon) {
        return None;
    }
    let acyl_oxygen = acyl
        .bonds()
        .find(|(bond, to)| bond.order() == BondOrder::Double && is(*to, Element::Oxygen))
        .map(|(_, to)| to)?;
    // The second carbon must have no other double or triple bond.
    let multiple = acyl
        .bonds()
        .filter(|(bond, _)| bond.order() != BondOrder::Single)
        .count();
    (multiple == 1).then_some((acyl, acyl_oxygen))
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
    let kind = match atom.element() {
        Some(Element::Phosphorus) if oxygens.len() == 4 && others == 0 => GroupKind::Phosphate,
        Some(Element::Nitrogen)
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

/// Finds the groups of a sulfur with S=O bonds: sulfoxide, sulfone,
/// sulfonate ester and sulfonamide.
fn sulfur(s: AtomRef<'_>, found: &mut Found) {
    if !is(s, Element::Sulfur) || s.hydrogen_count() > 0 {
        return;
    }
    // An oxygen with no other bond. The charged form S⁺–O⁻ is also an S=O.
    let (oxygens, rest): (Vec<_>, Vec<_>) = s.bonds().partition(|(bond, o)| {
        is(*o, Element::Oxygen)
            && o.degree() == 1
            && (bond.order() == BondOrder::Double || o.charge == -1)
    });
    let (carbons, rest): (Vec<_>, Vec<_>) = rest
        .into_iter()
        .partition(|(_, to)| is(*to, Element::Carbon));
    let id = |(_, atom): &(_, AtomRef<'_>)| atom.id();
    let carbons: Vec<AtomId> = carbons.iter().map(id).collect();
    let oxygens: Vec<AtomId> = oxygens.iter().map(id).collect();
    let rest: Vec<AtomRef<'_>> = rest.into_iter().map(|(_, to)| to).collect();
    let (kind, atoms) = match (&carbons[..], oxygens.len(), &rest[..]) {
        ([_, _], 1, []) => (GroupKind::Sulfoxide, [carbons, vec![s.id()], oxygens]),
        ([_, _], 2, []) => (GroupKind::Sulfone, [carbons, vec![s.id()], oxygens]),
        ([c], 2, [o]) if is_sulfonate_oxygen(*o, s) => {
            let Some(ester) = o.heavy_neighbours().find(|to| *to != s) else {
                return;
            };
            (
                GroupKind::SulfonateEster,
                [vec![*c, ester.id(), s.id()], oxygens, vec![o.id()]],
            )
        }
        ([c], 2, [n]) if is(*n, Element::Nitrogen) && n.charge == 0 && single_bonds_only(*n) => (
            GroupKind::Sulfonamide,
            [vec![*c, s.id()], oxygens, vec![n.id()]],
        ),
        _ => return,
    };
    found.add(kind, atoms.concat());
}

/// Returns `true` if `o` is an oxygen with single bonds to the sulfur `s`
/// and to one carbon.
fn is_sulfonate_oxygen(o: AtomRef<'_>, s: AtomRef<'_>) -> bool {
    is(o, Element::Oxygen)
        && o.charge == 0
        && single_bonds_only(o)
        && o.heavy_neighbours().count() == 2
        && o.heavy_neighbours()
            .any(|to| to != s && is(to, Element::Carbon))
}

/// Finds a boronic acid at boron `b`: one carbon and two OH groups.
fn boronic_acid(b: AtomRef<'_>, found: &mut Found) {
    if !is(b, Element::Boron) || b.charge != 0 || !single_bonds_only(b) {
        return;
    }
    let (carbons, others): (Vec<_>, Vec<_>) = b
        .heavy_neighbours()
        .partition(|to| is(*to, Element::Carbon));
    let hydroxy = |o: &AtomRef<'_>| {
        is(*o, Element::Oxygen) && o.hydrogen_count() == 1 && o.heavy_neighbours().count() == 1
    };
    if let ([c], [o1, o2]) = (&carbons[..], &others[..])
        && hydroxy(o1)
        && hydroxy(o2)
    {
        found.add(
            GroupKind::BoronicAcid,
            vec![c.id(), b.id(), o1.id(), o2.id()],
        );
    }
}

/// Finds an azide whose first nitrogen is `n`: a carbon, then a chain of
/// three nitrogens that ends in a nitrogen with no other bond.
fn azide(n: AtomRef<'_>, found: &mut Found) {
    if !is(n, Element::Nitrogen) {
        return;
    }
    let only = |atom: AtomRef<'_>, count: usize| {
        atom.hydrogen_count() == 0 && atom.heavy_neighbours().count() == count
    };
    let around: Vec<AtomRef<'_>> = n.heavy_neighbours().collect();
    let [c, middle] = match around[..] {
        [x, y] if is(x, Element::Carbon) => [x, y],
        [x, y] if is(y, Element::Carbon) => [y, x],
        _ => return,
    };
    if !is(middle, Element::Nitrogen) || !only(middle, 2) {
        return;
    }
    let Some(end) = middle.heavy_neighbours().find(|to| *to != n) else {
        return;
    };
    if is(end, Element::Nitrogen) && only(end, 1) {
        found.add(
            GroupKind::Azide,
            vec![c.id(), n.id(), middle.id(), end.id()],
        );
    }
}

/// Finds the groups of a C=N at carbon `c`: imine, oxime, hydrazone and
/// isocyanate.
fn carbon_nitrogen(c: AtomRef<'_>, found: &mut Found) {
    if !is(c, Element::Carbon) {
        return;
    }
    let multiple: Vec<_> = c
        .bonds()
        .filter(|(bond, _)| bond.order() != BondOrder::Single)
        .collect();
    let double_to = |(bond, to): &(BondRef<'_>, AtomRef<'_>), element| {
        bond.order() == BondOrder::Double && is(*to, element)
    };
    match &multiple[..] {
        [nitrogen, oxygen] | [oxygen, nitrogen]
            if double_to(nitrogen, Element::Nitrogen) && double_to(oxygen, Element::Oxygen) =>
        {
            isocyanate(c, nitrogen.1, oxygen.1, found);
        }
        [nitrogen]
            if double_to(nitrogen, Element::Nitrogen)
                && !nitrogen.0.in_aromatic_ring(Aromaticity::default())
                && c.heavy_neighbours()
                    .all(|to| to == nitrogen.1 || is(to, Element::Carbon)) =>
        {
            imine(c, nitrogen.1, found);
        }
        _ => {}
    }
}

/// Finds the isocyanate with carbon `c`, nitrogen `n` and oxygen `o`.
fn isocyanate(c: AtomRef<'_>, n: AtomRef<'_>, o: AtomRef<'_>, found: &mut Found) {
    let ends = c.heavy_neighbours().count() == 2
        && o.degree() == 1
        && n.charge == 0
        && n.heavy_neighbours().count() == 2
        && n.bonds().all(|(bond, to)| {
            to == c || (is(to, Element::Carbon) && bond.order() == BondOrder::Single)
        });
    if ends {
        found.add(GroupKind::Isocyanate, vec![c.id(), n.id(), o.id()]);
    }
}

/// Finds the imine, oxime or hydrazone at the C=N between carbon `c` and
/// nitrogen `n`. The group depends on the atom on the nitrogen.
fn imine(c: AtomRef<'_>, n: AtomRef<'_>, found: &mut Found) {
    if n.charge != 0 {
        return;
    }
    let beyond: Vec<AtomRef<'_>> = n.heavy_neighbours().filter(|to| *to != c).collect();
    let plain = |atom: AtomRef<'_>| atom.charge == 0 && single_bonds_only(atom);
    let (kind, rest) = match beyond[..] {
        [] => (GroupKind::Imine, None),
        [x] if is(x, Element::Carbon) => (GroupKind::Imine, None),
        [o] if is(o, Element::Oxygen) && plain(o) => (GroupKind::Oxime, Some(o)),
        [m] if is(m, Element::Nitrogen) && plain(m) => (GroupKind::Hydrazone, Some(m)),
        _ => return,
    };
    let mut atoms = vec![c.id(), n.id()];
    atoms.extend(rest.map(AtomRef::id));
    found.add(kind, atoms);
}

/// Finds a peroxide at oxygen `o`: an O–O single bond, where each oxygen
/// has one other bond, to a carbon or a hydrogen.
fn peroxide(o: AtomRef<'_>, found: &mut Found) {
    let end = |atom: AtomRef<'_>| {
        is(atom, Element::Oxygen)
            && !found.used[atom.id()]
            && atom.charge == 0
            && single_bonds_only(atom)
            && atom.neighbours().all(|to| {
                is(to, Element::Oxygen) || is(to, Element::Carbon) || is(to, Element::Hydrogen)
            })
            && atom.hydrogen_count() + atom.heavy_neighbours().count() == 2
    };
    if !end(o) {
        return;
    }
    // The group is found from both oxygens. Add it once, from the oxygen
    // with the lower id.
    let Some(other) = o
        .heavy_neighbours()
        .find(|to| is(*to, Element::Oxygen) && to.id() > o.id() && end(*to))
    else {
        return;
    };
    let carbon = |x: AtomRef<'_>| {
        x.heavy_neighbours()
            .find(|to| is(*to, Element::Carbon))
            .map(|to| to.id())
    };
    let atoms = [carbon(o), carbon(other), Some(o.id()), Some(other.id())];
    found.add(GroupKind::Peroxide, atoms.into_iter().flatten().collect());
}

/// Finds each bond between a carbon and a metal.
fn organometallic(mol: &Molecule, found: &mut Found) {
    for bond in mol.bonds() {
        let (a, b) = bond.ends();
        let pair = match (a, b) {
            (c, m) | (m, c)
                if is(c, Element::Carbon) && m.element().is_some_and(Element::is_metal) =>
            {
                [c.id(), m.id()]
            }
            _ => continue,
        };
        found.add(GroupKind::Organometallic, pair.to_vec());
    }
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
    let kind = match atom.element() {
        Some(Element::Oxygen) if plain && carbons == 1 && atom.hydrogen_count() == 1 => {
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
        Some(Element::Oxygen) if plain && carbons == 2 => {
            let ring = atom.molecule().bond_between(around[0].id(), around[1].id());
            match ring {
                Some(_) => GroupKind::Epoxide,
                None => GroupKind::Ether,
            }
        }
        Some(Element::Nitrogen) if plain && !atom.in_aromatic_ring(Aromaticity::default()) => {
            // An enamine lists the two carbons of the C=C, then the
            // nitrogen.
            if let Some((alpha, beta)) = around.iter().find_map(|c| vinyl(*c)) {
                found.add(GroupKind::Enamine, vec![alpha, beta, atom.id()]);
                return;
            }
            GroupKind::Amine(degree)
        }
        Some(Element::Nitrogen)
            if around.len() == 1
                && atom.bonds().all(|(bond, to)| {
                    is(to, Element::Carbon) && bond.order() == BondOrder::Triple
                }) =>
        {
            GroupKind::Nitrile
        }
        Some(Element::Sulfur) if plain && carbons == 1 && atom.hydrogen_count() == 1 => {
            GroupKind::Thiol
        }
        Some(Element::Sulfur)
            if plain && carbons == 2 && !atom.in_aromatic_ring(Aromaticity::default()) =>
        {
            GroupKind::Sulfide
        }
        Some(Element::Sulfur) if single_bonds_only(atom) && carbons == 1 && around.len() == 2 => {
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
        _ if is_halogen(atom) && plain && carbons == 1 => GroupKind::Halide,
        _ => return,
    };
    let mut atoms: Vec<AtomId> = around.iter().map(|c| c.id()).collect();
    atoms.push(atom.id());
    found.add(kind, atoms);
}

/// Returns carbon `c` and the other carbon of its C=C, if `c` has a C=C
/// double bond that is not in an aromatic ring.
fn vinyl(c: AtomRef<'_>) -> Option<(AtomId, AtomId)> {
    c.bonds()
        .find(|(bond, to)| {
            bond.order() == BondOrder::Double
                && is(*to, Element::Carbon)
                && !bond.in_aromatic_ring(Aromaticity::default())
        })
        .map(|(_, to)| (c.id(), to.id()))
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
