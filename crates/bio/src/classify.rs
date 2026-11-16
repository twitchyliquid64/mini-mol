//! Saying what kind of molecule a molecule is: [`classify`].

use mm_core::{Element, Molecule};

use crate::{
    End, Lipid, NucleicAcid, Peptide, Residue, Saccharide, lipid, nucleic_acids, peptides,
    saccharides,
};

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
    /// A simple sugar and nothing else: one monosaccharide, or several
    /// joined by glycosidic bonds.
    Saccharide(Saccharide),
    /// A fatty acid, glyceride or phospholipid and nothing else, or a
    /// molecule with the rings of a steroid.
    Lipid(Lipid),
    /// None of these. [`mm_algo::functional_groups`] says what groups it
    /// has.
    Other,
}

/// What `mol` is.
///
/// A peptide or nucleic acid may have other things on it, such as caps on
/// its ends or residues not known, which read as `X` or `N` in its
/// sequence. An amino acid or residue is only that, though its nitrogen
/// may be methylated: alanine is an amino acid, N-acetylalanine is
/// [`Classification::Other`], though [`residues`](crate::residues) finds
/// the alanine in it and the cap on it. Likewise a sugar with anything on
/// its oxygens, such as a glycoside's methyl or a phosphate, is `Other`,
/// though [`saccharides`] finds the sugar.
pub fn classify(mol: &Molecule) -> Classification {
    if let Some(found) = longest(nucleic_acids(mol), |run| run.nucleotides.len()) {
        return Classification::NucleicAcid(found);
    }
    let mut lone = None;
    if let Some(peptide) = longest(peptides(mol), |run| run.residues.len()) {
        if peptide.residues.len() > 1 {
            return Classification::Peptide(peptide);
        }
        lone = lone_residue(mol, &peptide.residues[0]);
    }
    // An amino acid not known may be something else that is: the serine
    // on a phospholipid makes an amino acid of the whole of it.
    let known = |found: &Classification| match found {
        Classification::AminoAcid(residue) | Classification::AminoAcidResidue(residue) => {
            residue.amino_acid.is_some()
        }
        _ => false,
    };
    if let Some(found) = lone.take_if(|found| known(found)) {
        return found;
    }
    let is_heavy = |element| element != Element::Hydrogen;
    let heavy_atoms = mol.atoms().filter(|atom| is_heavy(atom.element)).count();
    let mut sugars = saccharides(mol);
    if let (Some(sugar), true) = (sugars.pop(), sugars.is_empty())
        && sugar.atoms().len() == heavy_atoms
    {
        return Classification::Saccharide(sugar);
    }
    lipid(mol)
        .map(Classification::Lipid)
        .or(lone)
        .unwrap_or(Classification::Other)
}

/// What `mol` is if `residue`, the only one in it, is all there is of it.
fn lone_residue(mol: &Molecule, residue: &Residue) -> Option<Classification> {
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

/// The first of the longest of `runs`.
fn longest<T>(runs: Vec<T>, len: impl Fn(&T) -> usize) -> Option<T> {
    let most = runs.iter().map(&len).max()?;
    runs.into_iter().find(|run| len(run) == most)
}
