//! Recognises biochemical molecules in a
//! [`Molecule`].
//!
//! The crate recognises amino acids and their residues, peptides, DNA and
//! RNA, monosaccharides and the chains that they form, fatty acids,
//! glycerides, phospholipids and steroids. It also gives the sequences of
//! peptides and nucleic acids.
//!
//! Start with [`classify`], which returns the kind of a molecule. Some
//! molecules are of more than one kind, or contain these kinds as parts.
//! For those molecules, call the functions that [`classify`] uses:
//! [`residues`], [`peptides`], [`nucleic_acids`], [`saccharides`] and
//! [`lipid`]. The [`sequence`] module has sequences as text and the
//! translation of a nucleic acid sequence into protein. The [`build`]
//! module builds the molecule for a sequence. A molecule of none of these
//! kinds can still be, for example, an alcohol or a ketone. To find its
//! functional groups, use [`mm_algo::functional_groups`].
//!
//! # How a chain is found
//!
//! The crate finds every kind of chain in the same four steps. A new kind
//! of chain needs new code for the first two steps only.
//!
//! 1. Find each *unit* by the atoms that every unit has: N–Cα–C(=O) for an
//!    amino acid, the sugar ring for a nucleotide.
//! 2. Determine which unit *follows* which. A residue follows the residue
//!    whose carbonyl carbon is bonded to its nitrogen. A nucleotide
//!    follows the nucleotide whose 3′ oxygen shares a phosphorus atom with
//!    its 5′ oxygen.
//! 3. Order the units along each chain (the `chain` module) to make a
//!    [`Chain`]. A [`Peptide`] is a chain of [`Residue`]s and a
//!    [`NucleicAcid`] is a chain of [`Nucleotide`]s. Both have the same
//!    methods.
//! 4. Name each unit. Cut out the part that varies (the side chain or the
//!    base) and compare it with the same part cut from a reference
//!    molecule (the `named` module).
//!
//! # Charges, hydrogens and tautomers
//!
//! The functions for amino acids, nucleic acids and lipids first remove
//! the charges that a hydrogen accounts for ([`mm_algo::neutralise`]). So
//! a zwitterion, or a phosphate written `[O-]`, is recognised as the
//! neutral form.
//!
//! Hydrogens can be explicit or implicit, but every hydrogen count must
//! be known. If any count is unknown, each function that recognises
//! something returns [`RecogniseError::UnknownHydrogens`]. To give a
//! hand-made molecule its counts, build it with
//! [`Hydrogens::Infer`](mm_core::Hydrogens::Infer). These functions also
//! refuse a molecule with a wildcard atom
//! ([`RecogniseError::Wildcard`]).
//!
//! The reference molecules distinguish tautomers. They include both
//! tautomers of the imidazole ring of histidine and of the guanidine
//! group of arginine. The state of a residue before its charges are
//! removed is recorded in its
//! [`side_chain_charge`](Residue::side_chain_charge) and [`Variant`].
//!
//! # Structure files
//!
//! The [`structure`] module reads mmCIF files from the PDB into one
//! molecule, with the coordinates of each model. A
//! [`Structure`](structure::Structure) has its own chains and residues,
//! which come from the names in the file. The recognition functions do
//! not use them. There are two ways to relate the two:
//!
//! - **By name.** [`AminoAcid::from_code`] gives the amino acid of a
//!   residue from the id of its component (`ALA`). Collect the results
//!   into an [`AminoSequence`](sequence::AminoSequence) to get the sequence
//!   of a chain. [`AminoAtom::from_name`] does the same for an atom name.
//!   This way does not look at the atoms, so it also works for a residue
//!   that is not completely modelled.
//! - **By the atoms.** [`peptides`] and [`nucleic_acids`] accept the
//!   molecule of the structure, as for any other molecule. If a residue
//!   lacks atoms, the atom at the break has an unknown hydrogen count, and
//!   the functions return [`RecogniseError::UnknownHydrogens`] with that
//!   atom.
//!
//! # What the crate recognises
//!
//! - **Amino acids and residues.** The twenty standard amino acids, L or
//!   D. A residue can be a free amino acid or have an open end, as when it
//!   is cut from a chain. Charges, Kekulé forms, and explicit or implicit
//!   hydrogens do not change the result.
//! - **Variants.** Each variant belongs to one of the twenty amino acids
//!   and has its one-letter code: the tautomers and the protonated form of
//!   histidine, disulfide cysteine, phosphoserine, phosphothreonine,
//!   phosphotyrosine, selenocysteine, selenomethionine, methionine
//!   sulfoxide, hydroxyproline, acetyllysine, pyroglutamate and
//!   citrulline. A methyl group on the backbone nitrogen is a flag on the
//!   residue.
//! - **Ends.** An end is free, open, a peptide bond, a named cap (acetyl,
//!   formyl, amide, N-methylamide, methyl ester), or other.
//! - **Peptides.** The sequence from the N terminus to the C terminus, for
//!   a linear or a cyclic peptide. `X` marks an unknown residue.
//! - **Atom names.** The PDB names of the heavy atoms of a residue (`CA`,
//!   `OG`, `NE2`) and of a nucleotide (`C5'`, `P`, `N9`), alone or with
//!   the position in a chain. Equivalent atoms, such as the two methyl
//!   groups of valine, are numbered in the order of their ids.
//! - **DNA and RNA.** The sequence from 5′ to 3′. `N` marks an unknown
//!   base. The [`sequence`] module gives the complement, the transcription
//!   and the translation with any genetic code.
//! - **Sugars.** Monosaccharides of three to six carbons, as an open chain
//!   or as a furanose or pyranose ring. The name comes from the
//!   stereochemistry (glucose, galactose, fructose, ribose and others),
//!   with D or L and α or β. Also deoxyribose, fucose and rhamnose, and
//!   the disaccharides and longer chains that glycosidic bonds make. A
//!   sugar with no stereochemistry gets the name of its class, for example
//!   `aldohexopyranose`.
//! - **Lipids.** Fatty acids, with their common names and shorthand
//!   (`18:1 (9Z)`); monoglycerides, diglycerides and triglycerides;
//!   glycerophospholipids by head group (choline, ethanolamine, serine,
//!   glycerol, inositol, or none); and steroids, by their four rings.
//!
//! [`classify`] returns the one kind that a molecule is. A sugar, a fatty
//! acid, a glyceride or a phospholipid must be the whole molecule. The
//! same rule applies to an amino acid.
//!
//! # Limitations
//!
//! - The crate does not use stereochemistry inside a side chain or a
//!   sugar to tell molecules apart. For example, allo-threonine is
//!   recognised as threonine, and arabinose as ribose.
//! - A residue that is bonded through its side chain, other than by a
//!   disulfide, is `X`.
//! - The crate does not recognise pyrrolysine, or bases that are bonded
//!   through carbon, such as pseudouridine.
//! - The crate does not remove a charge from an atom whose hydrogens are
//!   all explicit atoms.
//! - The crate does not classify amino sugars, uronic acids, sugars of
//!   seven or more carbons, or sugars with substituents on their oxygens
//!   other than another sugar. [`saccharides`] finds the sugar in a
//!   glycoside or a sugar phosphate, but [`classify`] returns
//!   [`Classification::Other`].
//! - The crate does not recognise branched or hydroxy fatty acids, ether
//!   lipids, sphingolipids, waxes or cardiolipin.

use mm_core::{AtomId, Molecule, UnknownHydrogens};

mod amino;
mod atoms;
pub mod build;
mod chain;
mod classify;
mod helm;
mod lipid;
mod named;
mod nucleic;
pub mod sequence;
pub mod structure;
mod sugar;

pub use amino::{
    AminoAcid, CCap, Chirality, End, NCap, Noncanonical, Peptide, Residue, SideChain, Variant,
    peptides, residues,
};
pub use atoms::{AminoAtom, NucleotideAtom};
pub use chain::{Chain, Unit};
pub use classify::{Classification, classify};
pub use lipid::{DoubleBond, FattyAcid, Glyceride, HeadGroup, Lipid, Phospholipid, Steroid, lipid};
pub use nucleic::{NucleicAcid, Nucleobase, Nucleotide, Sugar, nucleic_acids};
pub use sugar::{
    Anomer, Carbonyl, Glycosidic, Monosaccharide, RingForm, Saccharide, SugarName, saccharides,
};

/// The reason that a recognition function ([`classify`], [`residues`],
/// [`peptides`], [`nucleic_acids`], [`saccharides`] or [`lipid`]) cannot
/// examine a molecule.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum RecogniseError {
    /// The hydrogen count of one or more atoms is not known
    /// ([`Molecule::check_hydrogens`]).
    #[error(transparent)]
    UnknownHydrogens(#[from] UnknownHydrogens),
    /// The molecule has a wildcard atom. A wildcard has no element, so the
    /// functions cannot compare it with the atoms of a residue, a sugar or
    /// a lipid. The value is the id of the first wildcard atom.
    #[error("atom {0} is a wildcard atom, and recognition needs an element for each atom")]
    Wildcard(AtomId),
}

/// Returns an error if `mol` has an unknown hydrogen count or a wildcard
/// atom. Each recognition function calls this function first.
pub(crate) fn check(mol: &Molecule) -> Result<(), RecogniseError> {
    mol.check_hydrogens()?;
    mol.atoms()
        .find(|atom| atom.is_wildcard())
        .map_or(Ok(()), |wildcard| {
            Err(RecogniseError::Wildcard(wildcard.id()))
        })
}

/// Runs the README's examples as tests. They run here because this crate
/// has every other crate of the workspace as a dev-dependency.
#[cfg(doctest)]
#[doc = include_str!("../../../README.md")]
struct Readme;
