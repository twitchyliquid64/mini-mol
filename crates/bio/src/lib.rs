//! Recognises biochemical molecules in a
//! [`Molecule`](mm_core::Molecule).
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
//! something returns [`UnknownHydrogens`](mm_core::UnknownHydrogens). To
//! give a hand-made molecule its counts, build it with
//! [`Hydrogens::Infer`](mm_core::Hydrogens::Infer).
//!
//! The reference molecules distinguish tautomers. They include both
//! tautomers of the imidazole ring of histidine and of the guanidine
//! group of arginine. The state of a residue before its charges are
//! removed is recorded in its
//! [`side_chain_charge`](Residue::side_chain_charge) and [`Variant`].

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

/// Runs the README's examples as tests. They are run from here because
/// this crate can see all the others.
#[cfg(doctest)]
#[doc = include_str!("../../../README.md")]
struct Readme;
