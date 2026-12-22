//! Murcko scaffolds and generic frameworks: see [`murcko_scaffold`] and
//! [`generic_framework`].

use mm_core::{
    Atom, AtomId, AtomMap, BondEdit, BondOrder, CheckedMolecule, Element, Hydrogens, Molecule,
    MoleculeBuilder,
};
use thiserror::Error;

/// The Murcko scaffold of a molecule, from [`murcko_scaffold`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Scaffold {
    molecule: CheckedMolecule,
    map: AtomMap<Option<AtomId>>,
}

impl Scaffold {
    /// Returns the scaffold as a molecule. The molecule is empty if the
    /// source molecule has no ring.
    pub fn molecule(&self) -> &CheckedMolecule {
        &self.molecule
    }

    /// Returns the scaffold as a molecule and discards the map of the
    /// atoms.
    pub fn into_molecule(self) -> CheckedMolecule {
        self.molecule
    }

    /// Returns the map from each atom of the source molecule to its copy
    /// in the scaffold. The value is `None` for an atom that is not in the
    /// scaffold.
    pub fn map(&self) -> &AtomMap<Option<AtomId>> {
        &self.map
    }
}

/// Returns the Murcko scaffold of `molecule` (Bemis and Murcko, *J. Med.
/// Chem.* 1996, **39**, 2887), as RDKit's `GetScaffoldForMol` defines it.
///
/// The scaffold has these atoms of the molecule:
///
/// - each atom in a ring;
/// - each atom of a linker: a chain that joins two rings;
/// - each atom with a double bond to a ring atom or to a linker atom, such
///   as the oxygen of cyclohexanone.
///
/// Each other atom is in a side chain and is left out. The charges and
/// the isotopes of the scaffold atoms do not change.
///
/// # Hydrogen counts
///
/// The hydrogen count of a scaffold atom that loses a side chain is
/// inferred again from its other bonds ([`Hydrogens::Infer`]). For most
/// atoms, a hydrogen then replaces the side chain: the nitrogen of
/// N-methylpyrrole becomes `[nH]`. An atom with a higher valence can get
/// its lowest valence: the sulfur of `FS1(F)(F)(F)CCCC1` becomes the
/// sulfur of thiolane. An atom with no known valences, such as a metal,
/// keeps its count.
///
/// A molecule with no ring has an empty scaffold. A molecule with more
/// than one part has the scaffold of each part that has a ring.
///
/// # Stereo
///
/// A tetrahedral centre that loses a side chain loses its chirality, as
/// in RDKit. A ring fusion atom with no side chain keeps it.
///
/// A double bond keeps its geometry if each of its ends still has a
/// neighbour in the scaffold. The geometry of `C/C(=C\c1ccccc1)c1ccccc1`
/// stays, and the scaffold is trans-stilbene. RDKit keeps or removes such
/// a geometry: the result depends on the neighbour that its record of the
/// geometry names.
///
/// Then each configuration that gives no stereoisomer in the scaffold is
/// removed ([`CheckedMolecule::effective_stereo`]). Without its side
/// chains, a centre or a double bond can have two equal neighbours.
///
/// ```
/// use mm_fragment::murcko_scaffold;
/// use mm_parse::smiles;
///
/// // The linker between the two rings stays. The carbonyl oxygen has a
/// // double bond to a linker atom, so it stays also.
/// let amide = smiles::molecule("Cc1ccc(cc1)C(=O)NCc1ccncc1")?;
/// let scaffold = murcko_scaffold(&amide);
/// assert_eq!(
///     smiles::write_canonical(scaffold.molecule()),
///     "O=C(NCc1ccncc1)c1ccccc1"
/// );
///
/// // The scaffold of N-methylpyrrole is pyrrole.
/// let pyrrole = murcko_scaffold(&smiles::molecule("Cn1cccc1")?);
/// assert_eq!(smiles::write_canonical(pyrrole.molecule()), "c1ccc[nH]1");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn murcko_scaffold(molecule: &CheckedMolecule) -> Scaffold {
    let core = core_atoms(molecule);
    // An atom with a double bond to a core atom stays in the scaffold.
    let kept: AtomMap<bool> = molecule
        .atoms()
        .map(|atom| {
            core[atom.id()]
                || atom
                    .bonds()
                    .any(|(bond, other)| core[other.id()] && bond.order() == BondOrder::Double)
        })
        .collect();
    let loses_side_chain = |id: AtomId| {
        kept[id]
            && molecule
                .atom(id)
                .neighbours()
                .any(|other| !kept[other.id()])
    };

    // `append` removes the chirality of a centre that loses a side chain.
    // It copies the geometry of a double bond only if the scaffold has
    // both of the neighbours that record it, so the geometries are set
    // below, from the neighbours that the scaffold has.
    let source = molecule.without_stereo(|_| false, |_| true);
    let mut builder = MoleculeBuilder::new();
    let map = builder.append(&source, |atom| {
        kept[atom.id()].then(|| Atom {
            // The count of an atom that loses a side chain is inferred
            // again from its other bonds.
            hydrogens: atom.hydrogens.filter(|_| !loses_side_chain(atom.id())),
            ..*atom
        })
    });
    for bond in molecule.bonds().filter(|bond| bond.stereo().is_some()) {
        let (a, b) = bond.atoms();
        let beside = |end: AtomId, other: AtomId| {
            molecule
                .atom(end)
                .neighbours()
                .map(|neighbour| neighbour.id())
                .find(|&id| id != other && kept[id])
        };
        let ends = map[a].zip(map[b]);
        let (Some((copy_a, copy_b)), Some(beside_a), Some(beside_b)) =
            (ends, beside(a, b), beside(b, a))
        else {
            continue;
        };
        let (Some(geometry), Some(copy_beside_a), Some(copy_beside_b)) = (
            molecule.geometry(bond.id(), beside_a, beside_b),
            map[beside_a],
            map[beside_b],
        ) else {
            continue;
        };
        builder
            .set_bond_stereo((copy_a, copy_beside_a), (copy_b, copy_beside_b), geometry)
            .expect("the scaffold has the double bond and a neighbour at each end");
    }
    let inferred = builder
        .build(Hydrogens::Infer)
        .expect("the scaffold has bonds and stereo of the molecule only");

    // An atom with no known valences, such as a metal, gets no inferred
    // count. It keeps the count that it has in the molecule.
    let mut stated: AtomMap<Option<u8>> = AtomMap::new(&inferred, None);
    for atom in molecule.atoms() {
        if let Some(copy) = map[atom.id()] {
            stated[copy] = atom.hydrogens;
        }
    }
    let counted = inferred
        .with_atoms(|atom| {
            Some(Atom {
                hydrogens: atom.hydrogens.or(stated[atom.id()]),
                ..*atom
            })
        })
        .checked()
        .expect("each atom has an inferred count or the count of the molecule");

    // Without its side chains, a centre or a double bond can have two
    // equal neighbours. Its configuration then gives no stereoisomer.
    let effective = counted.effective_stereo();
    let molecule = counted.without_stereo(
        |centre| !effective.centres().contains(&centre),
        |bond| !effective.bonds().contains(&bond),
    );
    Scaffold { molecule, map }
}

/// Returns, for each atom, `true` if the atom is in a ring or in a chain
/// that joins two rings.
///
/// These are the atoms that stay when each atom with at most one
/// neighbour is removed, again and again, until no such atom is left.
fn core_atoms(molecule: &Molecule) -> AtomMap<bool> {
    let mut degree: AtomMap<usize> = molecule.atoms().map(|atom| atom.degree()).collect();
    let mut core = AtomMap::new(molecule, true);
    let mut ends: Vec<AtomId> = molecule
        .atoms()
        .filter(|atom| atom.degree() <= 1)
        .map(|atom| atom.id())
        .collect();
    while let Some(end) = ends.pop() {
        core[end] = false;
        for neighbour in molecule.atom(end).neighbours().map(|atom| atom.id()) {
            if core[neighbour] {
                degree[neighbour] -= 1;
                // The neighbour is now the end of a chain. An atom that
                // goes from one neighbour to none is already in `ends`.
                if degree[neighbour] == 1 {
                    ends.push(neighbour);
                }
            }
        }
    }
    core
}

/// The reason that [`generic_framework`] cannot make a framework.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum FrameworkError {
    /// The atom has more than four neighbours that are not plain hydrogen
    /// atoms. A carbon atom cannot have more than four single bonds.
    #[error("atom {0} has more than four neighbours, and a carbon atom cannot have them")]
    TooManyNeighbours(AtomId),
}

/// Returns the generic framework of `molecule`, as RDKit's
/// `MakeScaffoldGeneric` does: each atom becomes a neutral carbon atom
/// with no isotope, and each bond becomes a single bond. The result has no
/// stereo.
///
/// A wildcard atom also becomes a carbon atom. A hydrogen atom stays a
/// hydrogen atom, and a hydrogen atom with one bond to a carbon atom of
/// the result becomes an implicit hydrogen.
///
/// The hydrogen count of each carbon atom is inferred. RDKit keeps the
/// radical electrons of an atom, so its framework of `C[CH]C` is `C[CH]C`.
/// The framework from this function is propane.
///
/// The usual input is a scaffold ([`murcko_scaffold`]). The framework of a
/// scaffold still has the atoms that had a double bond to a ring or to a
/// linker.
///
/// # Errors
///
/// Returns [`FrameworkError::TooManyNeighbours`] if an atom has more than
/// four neighbours, such as the sulfur of sulfur hexafluoride.
///
/// ```
/// use mm_fragment::generic_framework;
/// use mm_parse::smiles;
///
/// let pyridone = smiles::molecule("O=c1cccc[nH]1")?;
/// let framework = generic_framework(&pyridone)?;
/// assert_eq!(smiles::write_canonical(&framework), "CC1CCCCC1");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn generic_framework(molecule: &CheckedMolecule) -> Result<CheckedMolecule, FrameworkError> {
    let is_hydrogen = |atom: &Atom| atom.is(Element::Hydrogen);
    let crowded = molecule.atoms().find(|atom| {
        !is_hydrogen(atom)
            && atom
                .neighbours()
                .filter(|neighbour| !is_hydrogen(neighbour))
                .count()
                > 4
    });
    if let Some(atom) = crowded {
        return Err(FrameworkError::TooManyNeighbours(atom.id()));
    }

    // A carbon atom with single bonds has a different shape from the atom
    // that it replaces, so no chirality and no geometry is copied.
    let plain = molecule.without_stereo(|_| true, |_| true);
    let mut builder = MoleculeBuilder::new();
    builder.append_with(
        &plain,
        |atom| {
            let element = if is_hydrogen(&atom) {
                Element::Hydrogen
            } else {
                Element::Carbon
            };
            Some(Atom::new(element))
        },
        |_| BondEdit::Order(BondOrder::Single),
    );
    let generic = builder
        .build_checked(Hydrogens::Infer)
        .expect("carbon and hydrogen have valences, and single bonds have no stereo");
    Ok(generic.fold_hydrogens().into_checked())
}
