//! Saying what kind of molecule a molecule is: [`classify`].

use mm_core::{Element, Molecule};

use crate::{End, NucleicAcid, Peptide, Residue, nucleic_acids, peptides};

/// What a molecule is, of the kinds this crate knows.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Classification {
    /// A free amino acid and nothing else: both ends of its backbone
    /// [`End::Free`]. Its [`Residue::amino_acid`] is `None` if it is not
    /// one of the twenty or a variant of one, such as phosphoserine.
    AminoAcid(Residue),
    /// One amino acid residue and nothing else, as cut from a chain: an
    /// end of its backbone is [`End::Open`].
    AminoAcidResidue(Residue),
    /// Holds two or more residues joined by peptide bonds. The longest
    /// such run, and the first of those if several are as long.
    Peptide(Peptide),
    /// Holds a nucleoside or nucleotide, or a run of them: DNA or RNA by
    /// [`NucleicAcid::kind`]. The longest run, and the first of those.
    NucleicAcid(NucleicAcid),
    /// None of these.
    Other,
}

/// What `mol` is.
///
/// A peptide or nucleic acid may have other things on it, such as caps on
/// its ends or residues not known, which read as `X` or `N` in its
/// sequence. An amino acid or residue is only that, though its nitrogen
/// may be methylated: alanine is an amino acid, N-acetylalanine is
/// [`Classification::Other`], though [`residues`](crate::residues) finds
/// the alanine in it and the cap on it.
pub fn classify(mol: &Molecule) -> Classification {
    if let Some(found) = longest(nucleic_acids(mol), |run| run.nucleotides.len()) {
        return Classification::NucleicAcid(found);
    }
    let Some(peptide) = longest(peptides(mol), |run| run.residues.len()) else {
        return Classification::Other;
    };
    if peptide.residues.len() > 1 {
        return Classification::Peptide(peptide);
    }

    let residue = &peptide.residues[0];
    let is_heavy = |element| element != Element::Hydrogen;
    let heavy_atoms = mol.atoms().filter(|atom| is_heavy(atom.element)).count();
    let side_chain = residue
        .side_chain
        .iter()
        .filter(|&&id| is_heavy(mol.atom(id).element))
        .count();
    // The nitrogen, the α carbon, the carbonyl carbon and its oxygen, and
    // the OH of a free acid and a methyl on the nitrogen.
    let backbone = 4 + usize::from(residue.c_end == End::Free) + usize::from(residue.n_methyl);
    if heavy_atoms != backbone + side_chain {
        return Classification::Other;
    }
    match (residue.n_end, residue.c_end) {
        (End::Free, End::Free) => Classification::AminoAcid(residue.clone()),
        (End::Free | End::Open, End::Free | End::Open) => {
            Classification::AminoAcidResidue(residue.clone())
        }
        _ => Classification::Other,
    }
}

/// The first of the longest of `runs`.
fn longest<T>(runs: Vec<T>, len: impl Fn(&T) -> usize) -> Option<T> {
    let most = runs.iter().map(&len).max()?;
    runs.into_iter().find(|run| len(run) == most)
}
