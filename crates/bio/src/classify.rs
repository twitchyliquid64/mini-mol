//! Classifies a molecule by kind: [`classify`].

use mm_core::{AtomRef, Element, Molecule};

use crate::amino::find_peptides;
use crate::lipid::find_lipid;
use crate::nucleic::find_nucleic_acids;
use crate::sugar::find_saccharides;
use crate::{Chain, End, Lipid, NucleicAcid, Peptide, RecogniseError, Residue, Saccharide};

/// The kind of a molecule, from the kinds that this crate recognises.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Classification {
    /// A free amino acid and nothing else. Both ends of its backbone are
    /// [`End::Free`]. If it is not one of the twenty standard amino acids
    /// or a variant of one (such as phosphoserine), its
    /// [`Residue::amino_acid`] is `None`.
    AminoAcid(Residue),
    /// One amino acid residue and nothing else, as cut from a chain. At
    /// least one end of its backbone is [`End::Open`].
    AminoAcidResidue(Residue),
    /// A molecule that contains two or more residues joined by peptide
    /// bonds. The value is the longest such chain. If several chains have
    /// that length, the value is the first of them.
    Peptide(Peptide),
    /// A molecule that contains a nucleoside, a nucleotide or a chain of
    /// them. [`NucleicAcid::kind`] returns whether it is DNA or RNA. The
    /// value is the longest chain, or the first of the longest chains.
    NucleicAcid(NucleicAcid),
    /// A sugar and nothing else: one monosaccharide, or several
    /// monosaccharides joined by glycosidic bonds.
    Saccharide(Saccharide),
    /// A fatty acid, glyceride or phospholipid and nothing else, or a
    /// molecule that contains the steroid ring system.
    Lipid(Lipid),
    /// None of these kinds. To find its functional groups, use
    /// [`mm_algo::functional_groups`].
    Other,
}

/// Returns the kind of `mol`.
///
/// A peptide or nucleic acid can have other groups attached, such as caps
/// on its ends. It can also contain unrecognised residues, which are
/// written `X` or `N` in its sequence.
///
/// An amino acid or residue must be the whole molecule, except that its
/// nitrogen can be methylated. Alanine is an amino acid. N-acetylalanine
/// is [`Classification::Other`], but [`residues`](crate::residues) finds
/// the alanine in it and the cap on it. In the same way, a sugar with a
/// substituent on an oxygen, such as the methyl of a glycoside or a
/// phosphate, is `Other`, but [`saccharides`](crate::saccharides) finds
/// the sugar.
///
/// # Errors
///
/// - Returns [`RecogniseError::UnknownHydrogens`] if the hydrogen count
///   of any atom is unknown ([`Molecule::check_hydrogens`]).
/// - Returns [`RecogniseError::Wildcard`] if `mol` has a wildcard atom.
pub fn classify(mol: &Molecule) -> Result<Classification, RecogniseError> {
    crate::check(mol)?;
    Ok(find_classification(mol))
}

/// Implements [`classify`] for a molecule whose hydrogen counts are known.
pub(crate) fn find_classification(mol: &Molecule) -> Classification {
    if let Some(found) = longest(find_nucleic_acids(mol), Chain::len) {
        return Classification::NucleicAcid(found);
    }
    let mut lone = None;
    if let Some(peptide) = longest(find_peptides(mol), Chain::len) {
        if peptide.len() > 1 {
            return Classification::Peptide(peptide);
        }
        lone = lone_residue(mol, &peptide.units[0]);
    }
    // A residue with an unrecognised side chain can be part of a molecule
    // of another kind. For example, in a phosphatidylserine the side chain
    // of the serine includes the whole lipid, so the molecule matches an
    // unknown amino acid. Try the other kinds first.
    let known = |found: &Classification| match found {
        Classification::AminoAcid(residue) | Classification::AminoAcidResidue(residue) => {
            residue.kind.is_some()
        }
        _ => false,
    };
    if let Some(found) = lone.take_if(|found| known(found)) {
        return found;
    }
    let heavy_atoms = mol
        .atoms()
        .filter(|atom| !atom.is(Element::Hydrogen))
        .count();
    let mut sugars = find_saccharides(mol);
    if let (Some(sugar), true) = (sugars.pop(), sugars.is_empty())
        && sugar.atoms().len() == heavy_atoms
    {
        return Classification::Saccharide(sugar);
    }
    find_lipid(mol)
        .map(Classification::Lipid)
        .or(lone)
        .unwrap_or(Classification::Other)
}

/// Returns the classification of `mol` if `residue`, its only residue, is
/// the whole molecule.
fn lone_residue(mol: &Molecule, residue: &Residue) -> Option<Classification> {
    let is_heavy = |atom: AtomRef<'_>| !atom.is(Element::Hydrogen);
    let heavy_atoms = mol.atoms().filter(|&atom| is_heavy(atom)).count();
    let side_chain = residue
        .side_chain
        .iter()
        .filter(|&&id| is_heavy(mol.atom(id)))
        .count();
    // The backbone is N, CA, C and O, plus the OH of a free acid and the
    // methyl of an N-methyl residue.
    let backbone = 4 + usize::from(residue.c_end == End::Free) + usize::from(residue.n_methyl);
    if heavy_atoms != backbone + side_chain {
        return None;
    }
    match (residue.n_end, residue.c_end) {
        (End::Free, End::Free) => Some(Classification::AminoAcid(residue.clone())),
        (End::Free | End::Open, End::Free | End::Open) => {
            Some(Classification::AminoAcidResidue(residue.clone()))
        }
        _ => None,
    }
}

/// Returns the first of the longest of `runs`.
fn longest<T>(runs: Vec<T>, len: impl Fn(&T) -> usize) -> Option<T> {
    let most = runs.iter().map(&len).max()?;
    runs.into_iter().find(|run| len(run) == most)
}
