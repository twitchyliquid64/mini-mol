//! Recognising the molecules of biochemistry in a
//! [`Molecule`](mm_core::Molecule): amino acids and their residues,
//! peptides, and DNA and RNA, with the sequences they spell; simple sugars
//! and the chains they make; fatty acids, glycerides, phospholipids and
//! steroids.
//!
//! Start with [`classify`], which says which of these a molecule is. The
//! finders behind it are there for molecules that are more than one thing,
//! or that hold these as parts: [`residues`], [`peptides`],
//! [`nucleic_acids`], [`saccharides`] and [`lipid`]. Sequences as text, and
//! translating one into protein, are in [`sequence`]. A molecule that is
//! none of these may still be an alcohol or a ketone: its functional groups
//! are found by [`mm_algo::functional_groups`].
//!
//! # How a chain is found
//!
//! Every kind of chain is found the same way, so another kind needs only
//! the first two steps written for it:
//!
//! 1. Find each *unit* by the few atoms every unit has: an amino acid's
//!    N–Cα–C(=O), a nucleotide's sugar ring.
//! 2. Say which unit *follows* which: the one whose nitrogen this one's
//!    carbonyl carbon is bonded to, or whose 5′ oxygen shares a phosphorus
//!    with this one's 3′ oxygen.
//! 3. Put the units in order along each chain (the `chain` module), as a
//!    [`Chain`] of them: a [`Peptide`] is a chain of [`Residue`]s and a
//!    [`NucleicAcid`] a chain of [`Nucleotide`]s, and both are asked the
//!    same things.
//! 4. Name each unit by cutting out the part that varies, its side chain
//!    or base, and comparing it with the same part cut from a reference
//!    molecule (the `named` module).
//!
//! # What is looked at
//!
//! Charges that a hydrogen accounts for are taken off first
//! ([`mm_algo::neutralise`]), so a zwitterion or a phosphate written `[O-]`
//! is read like the neutral form. Hydrogens may be atoms or counts, but the
//! counts must be known: call
//! [`infer_hydrogens`](mm_core::Molecule::infer_hydrogens) on a molecule
//! built by hand. Tautomers are told apart by the references, which list
//! both forms of histidine's ring and arginine's guanidine. What a residue
//! was before its charges were taken off is kept as its
//! [`side_chain_charge`](Residue::side_chain_charge) and [`Variant`].

mod amino;
mod atoms;
mod chain;
mod classify;
mod lipid;
mod named;
mod nucleic;
pub mod sequence;
mod sugar;

pub use amino::{AminoAcid, Cap, Chirality, End, Peptide, Residue, Variant, peptides, residues};
pub use atoms::{AminoAtom, NucleotideAtom};
pub use chain::{Chain, Unit};
pub use classify::{Classification, classify};
pub use lipid::{DoubleBond, FattyAcid, Glyceride, HeadGroup, Lipid, Phospholipid, Steroid, lipid};
pub use nucleic::{NucleicAcid, Nucleobase, Nucleotide, Sugar, nucleic_acids};
pub use sugar::{
    Anomer, Carbonyl, Glycosidic, Monosaccharide, RingForm, Saccharide, SugarName, saccharides,
};

use mm_core::{AtomRef, Element};

/// Runs the README's examples as tests. They are run from here because
/// this crate can see all the others.
#[cfg(doctest)]
#[doc = include_str!("../../../README.md")]
struct Readme;

/// The neighbours of `atom` that are not hydrogen.
fn heavy<'m>(atom: AtomRef<'m>) -> impl Iterator<Item = AtomRef<'m>> {
    atom.neighbours()
        .map(|(to, _)| to)
        .filter(|to| to.element != Element::Hydrogen)
}

/// The hydrogens on `atom`, as a count and as atoms. One not known counts
/// as none.
fn hydrogens(atom: AtomRef<'_>) -> usize {
    let atoms = atom
        .neighbours()
        .filter(|(to, _)| to.element == Element::Hydrogen)
        .count();
    usize::from(atom.hydrogens.unwrap_or(0)) + atoms
}
