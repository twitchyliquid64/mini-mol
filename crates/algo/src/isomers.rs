//! Finds how two molecules are related as isomers: [`relation`] and
//! [`is_meso`].

use mm_core::{Element, Hydrogens, Molecule, MoleculeBuilder, Neighbour, UnknownHydrogens};

/// The relation between two molecules, as [`relation`] finds it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Relation {
    /// The two molecules are the same molecule, with the same stereo.
    Identical,
    /// The two molecules are mirror images of each other, and are not the
    /// same molecule.
    Enantiomers,
    /// The two molecules have the same constitution, and are different
    /// stereoisomers that are not mirror images of each other.
    Diastereomers,
    /// The two molecules have the same formula and a different
    /// constitution. Tautomers are constitutional isomers.
    ConstitutionalIsomers,
    /// The two molecules have a different formula, charge or set of
    /// isotopes.
    Unrelated,
}

/// Returns the relation between the molecules `a` and `b`.
///
/// The function compares the molecules as written:
///
/// 1. If the formulas, the total charges or the isotopes of the atoms
///    differ, the result is [`Relation::Unrelated`].
/// 2. If the molecules are the same molecule
///    ([`Molecule::is_same_molecule`]), the result is
///    [`Relation::Identical`].
/// 3. If the molecules without their stereo are different, the result is
///    [`Relation::ConstitutionalIsomers`]. Tautomers and the two forms of a
///    nitro group are therefore constitutional isomers, because
///    [`Molecule::is_same_molecule`] treats them as different molecules.
/// 4. If `b` is the same molecule as the mirror image of `a`, the result
///    is [`Relation::Enantiomers`]. The mirror image has the opposite
///    chirality at each tetrahedral centre. The geometry of each double
///    bond does not change.
/// 5. Otherwise the result is [`Relation::Diastereomers`].
///
/// Before the comparison, the function removes each stated configuration
/// that gives no stereoisomer ([`Molecule::effective_stereo`]). The centre
/// of `C[C@H](C)O` is an example. That molecule is therefore identical to
/// `CC(C)O`.
///
/// A stereocentre or double bond that is not stated is not a wildcard. A
/// molecule with a stated centre and the same molecule without it are
/// different stereoisomers. If they are not mirror images, the result is
/// [`Relation::Diastereomers`]: (R)-lactic acid and lactic acid with no
/// stated centre are diastereomers by this rule.
///
/// ```
/// use mm_algo::{Relation, relation};
///
/// let read = |smiles| mm_parse::smiles::parse(smiles).unwrap().into_molecule();
/// let l_alanine = read("N[C@@H](C)C(=O)O");
/// let d_alanine = read("N[C@H](C)C(=O)O");
/// assert_eq!(relation(&l_alanine, &d_alanine), Ok(Relation::Enantiomers));
/// assert_eq!(relation(&read("CCCC"), &read("CC(C)C")), Ok(Relation::ConstitutionalIsomers));
/// ```
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the hydrogen count of an atom of either
/// molecule is unknown ([`Molecule::check_hydrogens`]).
pub fn relation(a: &Molecule, b: &Molecule) -> Result<Relation, UnknownHydrogens> {
    let a = &effective(a)?;
    let b = &effective(b)?;
    if a.formula() != b.formula() || isotopes(a) != isotopes(b) {
        return Ok(Relation::Unrelated);
    }
    if a.is_same_molecule(b) {
        return Ok(Relation::Identical);
    }
    let flat = |mol: &Molecule| mol.without_stereo(|_| true, |_| true);
    Ok(if !flat(a).is_same_molecule(&flat(b)) {
        Relation::ConstitutionalIsomers
    } else if mirror(a).is_same_molecule(b) {
        Relation::Enantiomers
    } else {
        Relation::Diastereomers
    })
}

/// Returns whether `mol` is a meso compound: a molecule with stated
/// stereocentres that is the same molecule as its mirror image.
///
/// As in [`relation`], the function first removes each stated
/// configuration that gives no stereoisomer. A molecule with no remaining
/// stated centre is not meso. Meso-tartaric acid is meso. The two other
/// stereoisomers of tartaric acid, and tartaric acid with no stated
/// centre, are not.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the hydrogen count of an atom is
/// unknown ([`Molecule::check_hydrogens`]).
pub fn is_meso(mol: &Molecule) -> Result<bool, UnknownHydrogens> {
    let mol = effective(mol)?;
    Ok(!mol.stereocentres().is_empty() && mirror(&mol).is_same_molecule(&mol))
}

/// Returns `mol` without the stated configurations that give no
/// stereoisomer.
fn effective(mol: &Molecule) -> Result<Molecule, UnknownHydrogens> {
    let kept = mol.effective_stereo()?;
    Ok(mol.without_stereo(
        |centre| !kept.centres().contains(&centre),
        |bond| !kept.bonds().contains(&bond),
    ))
}

/// Returns the isotopes of the atoms of `mol` that state one, sorted.
fn isotopes(mol: &Molecule) -> Vec<(Element, u16)> {
    let mut isotopes: Vec<_> = mol
        .atoms()
        .filter_map(|atom| atom.isotope.map(|isotope| (atom.element, isotope)))
        .collect();
    isotopes.sort();
    isotopes
}

/// Returns the mirror image of `mol`: the same molecule with the opposite
/// chirality at each tetrahedral centre. The geometry of a double bond is
/// the same in the mirror image.
fn mirror(mol: &Molecule) -> Molecule {
    let mut builder = MoleculeBuilder::new();
    let copy = builder.append(&mol.without_stereo(|_| true, |_| false), |atom| Some(*atom));
    let new = |id| copy[id].expect("the copy keeps every atom");
    for centre in mol.stereocentres() {
        let neighbours = centre.neighbours().map(|neighbour| match neighbour {
            Neighbour::Atom(id) => Neighbour::Atom(new(id)),
            other => other,
        });
        builder
            .set_tetrahedral(
                new(centre.centre()),
                neighbours,
                centre.winding().reversed(),
            )
            .expect("the copy has the same atoms and bonds as the molecule");
    }
    builder
        .build(Hydrogens::AsStated)
        .expect("the copy has no open aromatic bond, and no bond is added after its stereo")
}
