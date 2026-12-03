//! Making the molecule a sequence spells: a peptide from its amino acids,
//! a strand of DNA or RNA from its bases.
//!
//! [`peptide`] and [`nucleic_acid`] each give the molecule together with
//! its [`Chain`], so the atoms of what was built can be asked for by name
//! at once, without finding the chain in the molecule again:
//!
//! ```
//! use mm_bio::AminoAcid::{Gly, Ser};
//! use mm_bio::build::{self, PeptideOptions};
//! use mm_bio::AminoAtom;
//! use mm_core::Element;
//!
//! let built = build::peptide(&[Gly.into(), Ser.into()], &PeptideOptions::default()).unwrap();
//! assert_eq!(built.molecule.formula().to_string(), "C5H10N2O4");
//!
//! let oxygen = built.chain.atom(2, AminoAtom::OG).unwrap();
//! assert_eq!(built.molecule.atom(oxygen).element, Element::Oxygen);
//! ```
//!
//! What is asked for is typed, so little can be wrong in it. A peptide is
//! a slice of [`Monomer`]s, each an amino acid or a [`Variant`] of one, so
//! a variant is always where its amino acid is; its [`Ends`] are capped or
//! joined, never both, and each cap goes on the end it is for. A strand's
//! [`NucleicSequence`] may have a base not known (`N`), which cannot be
//! built. A sequence read from text is a `parse` away, and an
//! [`AminoSequence`]'s [`monomers`](AminoSequence::monomers) are what
//! [`peptide`] takes: `"GS".parse::<AminoSequence>()?.monomers()?`.
//!
//! What is built is neutral, with its hydrogens as counts. Each unit is the
//! reference the recognisers know it by, so
//! [`peptides`](crate::peptides) and [`nucleic_acids`](crate::nucleic_acids)
//! find in the molecule the same chain that was given with it.

use std::collections::HashMap;

use mm_core::{Atom, AtomId, AtomMap, BondOrder, Element, Hydrogens, Molecule, MoleculeBuilder};
use thiserror::Error;

use crate::amino::{AminoAcid, CCap, End, NCap, Residue, Variant};
use crate::atoms::{AminoAtom, NucleotideAtom};
use crate::chain::{Chain, Unit};
use crate::named::reference;
use crate::nucleic::{Nucleobase, Nucleotide};
use crate::sequence::{AminoSequence, NucleicKind, NucleicSequence};

/// A molecule built from a sequence, and the chain it is.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Built<U> {
    pub molecule: Molecule,
    /// The units of `molecule`, in the order of the sequence.
    pub chain: Chain<U>,
}

/// Why a sequence could not be built.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum BuildError {
    /// The residue or base at this position, counted from 1, is not known.
    #[error("position {0} is not known, so there is nothing to build there")]
    Unknown(usize),
    #[error("a ring needs at least two residues")]
    RingTooShort,
    /// The residue at this position has no hydrogen on its nitrogen to
    /// give up for a bond.
    #[error("the nitrogen at position {0} has no hydrogen to give up for a bond")]
    NothingToJoin(usize),
}

/// Which mirror image of each residue to build.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Handedness {
    /// The form proteins are made of.
    #[default]
    L,
    /// The mirror image, every centre of each residue turned over: D-threonine,
    /// not D-allo-threonine.
    D,
    /// No handedness stated at any centre.
    Unstated,
}

/// One residue of a peptide to build: an amino acid as it is usually
/// written, or a [`Variant`] of one, such as phosphoserine.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Monomer {
    AminoAcid(AminoAcid),
    Variant(Variant),
}

impl Monomer {
    /// The amino acid this is, or is a form of.
    pub const fn amino_acid(self) -> AminoAcid {
        match self {
            Monomer::AminoAcid(amino_acid) => amino_acid,
            Monomer::Variant(variant) => variant.amino_acid(),
        }
    }

    /// The SMILES of the free amino acid as it is built.
    const fn smiles(self) -> &'static str {
        match self {
            Monomer::AminoAcid(amino_acid) => amino_acid.smiles(),
            Monomer::Variant(variant) => variant.smiles(),
        }
    }
}

impl From<AminoAcid> for Monomer {
    fn from(amino_acid: AminoAcid) -> Monomer {
        Monomer::AminoAcid(amino_acid)
    }
}

impl From<Variant> for Monomer {
    fn from(variant: Variant) -> Monomer {
        Monomer::Variant(variant)
    }
}

impl AminoSequence {
    /// Each residue as a [`Monomer`] to build, its amino acid as it is
    /// usually written.
    ///
    /// # Errors
    ///
    /// [`BuildError::Unknown`] at the first residue not known (`X`), which
    /// cannot be built.
    pub fn monomers(&self) -> Result<Vec<Monomer>, BuildError> {
        self.residues()
            .iter()
            .enumerate()
            .map(|(i, residue)| residue.map(Monomer::from).ok_or(BuildError::Unknown(i + 1)))
            .collect()
    }
}

/// How a peptide's chain ends: in two ends, each free or capped, or joined
/// into a ring, which has no ends to cap.
///
/// ```
/// use mm_bio::build::Ends;
/// use mm_bio::{CCap, NCap};
///
/// let capped = Ends::Linear { n_cap: Some(NCap::Acetyl), c_cap: Some(CCap::Amide) };
/// ```
///
/// A cap goes only on the end it is for:
///
/// ```compile_fail
/// use mm_bio::build::Ends;
/// use mm_bio::CCap;
///
/// let backwards = Ends::Linear { n_cap: Some(CCap::Amide), c_cap: None };
/// ```
///
/// and a ring has no ends to put one on:
///
/// ```compile_fail
/// use mm_bio::build::Ends;
/// use mm_bio::NCap;
///
/// let capped_ring = Ends::Cyclic { n_cap: Some(NCap::Acetyl) };
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Ends {
    /// A free amine at the N terminus and a free acid at the C terminus,
    /// or a cap in place of either.
    Linear {
        n_cap: Option<NCap>,
        c_cap: Option<CCap>,
    },
    /// The last residue joined back to the first.
    Cyclic,
}

/// A free amine at one end and a free acid at the other.
impl Default for Ends {
    fn default() -> Ends {
        Ends::Linear {
            n_cap: None,
            c_cap: None,
        }
    }
}

/// What the residues do not say about the peptide to build.
///
/// The default is the plain peptide: L residues, a free amine at one end
/// and a free acid at the other.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct PeptideOptions {
    pub handedness: Handedness,
    pub ends: Ends,
}

/// A free amino acid as it is built from: read from its SMILES, with what
/// the recogniser makes of it.
struct Reference {
    molecule: Molecule,
    residue: Residue,
}

/// `smiles` as its mirror image, or with no handedness.
fn handed(smiles: &str, handedness: Handedness) -> String {
    match handedness {
        Handedness::L => smiles.to_owned(),
        Handedness::Unstated => smiles.replace('@', ""),
        // Each centre is written @ or @@; swap them by way of a mark.
        Handedness::D => smiles
            .replace("@@", "!")
            .replace('@', "@@")
            .replace('!', "@"),
    }
}

/// The peptide of `residues`, N terminus first, each side chain neutral.
///
/// An empty slice builds the empty molecule and a chain of no residues.
pub fn peptide(
    residues: &[Monomer],
    options: &PeptideOptions,
) -> Result<Built<Residue>, BuildError> {
    let count = residues.len();
    let (cyclic, n_cap, c_cap) = match options.ends {
        Ends::Linear { n_cap, c_cap } => (false, n_cap, c_cap),
        Ends::Cyclic => (true, None, None),
    };
    if cyclic && count < 2 {
        return Err(BuildError::RingTooShort);
    }

    let mut references: HashMap<&'static str, Reference> = HashMap::new();
    let mut b = MoleculeBuilder::new();
    let mut units: Vec<Residue> = Vec::with_capacity(count);
    let cap_atom = |element, hydrogens| Atom {
        hydrogens: Some(hydrogens),
        ..Atom::new(element)
    };
    let single = BondOrder::Single;
    let bond = |b: &mut MoleculeBuilder, x: AtomId, y: AtomId, order| {
        b.add_bond(x, y, order)
            .expect("atoms just added, and not yet bonded");
    };

    for (i, &monomer) in residues.iter().enumerate() {
        let position = i + 1;
        let smiles = monomer.smiles();
        let Reference { molecule, residue } = references.entry(smiles).or_insert_with(|| {
            let molecule = reference(&handed(smiles, options.handedness));
            let residue = crate::amino::find_residues(&molecule).remove(0);
            Reference { molecule, residue }
        });

        let (first, last) = (i == 0, position == count);
        let n_end = match (first && !cyclic, n_cap) {
            (true, None) => End::Free,
            (true, Some(cap)) => End::Capped(cap),
            (false, _) => End::Peptide,
        };
        let c_end = match (last && !cyclic, c_cap) {
            (true, None) => End::Free,
            (true, Some(cap)) => End::Capped(cap),
            (false, _) => End::Peptide,
        };
        // The nitrogen gives up a hydrogen for whatever is bonded to it,
        // and the acid its OH.
        let hydroxyl = residue.atom(AminoAtom::OXT);
        let mut cannot_join = false;
        let new = b.append(molecule, |atom| {
            if Some(atom.id()) == hydroxyl && c_end != End::Free {
                return None;
            }
            if atom.id() == residue.nitrogen && n_end != End::Free {
                let hydrogens = atom.hydrogens.and_then(|h| h.checked_sub(1));
                cannot_join |= hydrogens.is_none();
                return Some(Atom { hydrogens, ..*atom });
            }
            Some(*atom)
        });
        if cannot_join {
            return Err(BuildError::NothingToJoin(position));
        }
        let unit = residue.moved(&new, n_end, c_end);

        if let Some(before) = units.last() {
            bond(&mut b, before.carbonyl, unit.nitrogen, single);
        }
        if let End::Capped(cap) = n_end {
            let carbonyl = b.add_atom(cap_atom(Element::Carbon, u8::from(cap == NCap::Formyl)));
            let oxygen = b.add_atom(cap_atom(Element::Oxygen, 0));
            bond(&mut b, carbonyl, oxygen, BondOrder::Double);
            if cap == NCap::Acetyl {
                let methyl = b.add_atom(cap_atom(Element::Carbon, 3));
                bond(&mut b, carbonyl, methyl, single);
            }
            bond(&mut b, carbonyl, unit.nitrogen, single);
        }
        if let End::Capped(cap) = c_end {
            let on = match cap {
                CCap::MethylEster => cap_atom(Element::Oxygen, 0),
                CCap::MethylAmide => cap_atom(Element::Nitrogen, 1),
                CCap::Amide => cap_atom(Element::Nitrogen, 2),
            };
            let on = b.add_atom(on);
            bond(&mut b, unit.carbonyl, on, single);
            if cap != CCap::Amide {
                let methyl = b.add_atom(cap_atom(Element::Carbon, 3));
                bond(&mut b, on, methyl, single);
            }
        }
        units.push(unit);
    }
    if let (true, Some(first), Some(last)) = (cyclic, units.first(), units.last()) {
        bond(&mut b, last.carbonyl, first.nitrogen, single);
    }

    Ok(Built {
        molecule: b
            .build(Hydrogens::AsStated)
            .expect("no aromatic bond is left open"),
        chain: Chain { units, cyclic },
    })
}

/// What a sequence does not say about the strand to build.
///
/// The default is the plain strand: a free OH on the 5′ carbon of the first
/// nucleotide and on the 3′ carbon of the last, with a phosphate between
/// each two.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct NucleicOptions {
    /// Whether the first nucleotide has a phosphate on its 5′ oxygen, as a
    /// strand cut from a longer one, or a nucleotide rather than a
    /// nucleoside, does.
    pub five_prime_phosphate: bool,
}

/// The sugar of a nucleoside as SMILES, to follow the base's nitrogen: the
/// β-D-furanose, from its 1′ carbon.
const fn sugar(kind: NucleicKind) -> &'static str {
    match kind {
        NucleicKind::Rna => "[C@H]3[C@@H]([C@@H]([C@H](O3)CO)O)O",
        NucleicKind::Dna => "[C@H]3C[C@@H]([C@H](O3)CO)O",
    }
}

/// The strand `sequence` spells, 5′ end first: DNA or RNA as the sequence
/// is ([`NucleicSequence::kind`]), with the sugars' handedness stated.
///
/// Each base is built on the sequence's sugar whichever it is, so a `U` in
/// a DNA sequence is a deoxyuridine. An empty sequence builds the empty
/// molecule and a chain of no nucleotides.
pub fn nucleic_acid(
    sequence: &NucleicSequence,
    options: &NucleicOptions,
) -> Result<Built<Nucleotide>, BuildError> {
    let count = sequence.len();
    let mut references: HashMap<Nucleobase, (Molecule, Nucleotide)> = HashMap::new();
    let mut b = MoleculeBuilder::new();
    let mut units: Vec<Nucleotide> = Vec::with_capacity(count);
    let atom = |element, hydrogens| Atom {
        hydrogens: Some(hydrogens),
        ..Atom::new(element)
    };
    let bond = |b: &mut MoleculeBuilder, x: AtomId, y: AtomId, order| {
        b.add_bond(x, y, order)
            .expect("atoms just added, and not yet bonded");
    };

    for (i, &base) in sequence.bases().iter().enumerate() {
        let position = i + 1;
        let base = base.ok_or(BuildError::Unknown(position))?;
        let (molecule, nucleoside) = references.entry(base).or_insert_with(|| {
            let written = format!("{}{}", base.attached(), sugar(sequence.kind()));
            let molecule = reference(&written);
            let nucleoside = crate::nucleic::find_nucleic_acids(&molecule)
                .remove(0)
                .units
                .remove(0);
            (molecule, nucleoside)
        });

        // The phosphate on this nucleotide's 5′ oxygen: its phosphorus,
        // its double bonded oxygen and its OH, or two OH at the end of
        // the strand.
        let phosphate = (i > 0 || options.five_prime_phosphate).then(|| {
            use NucleotideAtom::{OP1, OP2, OP3, P};
            let phosphorus = b.add_atom(atom(Element::Phosphorus, 0));
            let oxygens = if i == 0 { 3 } else { 2 };
            let mut names = vec![(P, phosphorus)];
            for (name, hydrogens) in [(OP1, 0), (OP2, 1), (OP3, 1)].into_iter().take(oxygens) {
                let oxygen = b.add_atom(atom(Element::Oxygen, hydrogens));
                let order = if name == OP1 {
                    BondOrder::Double
                } else {
                    BondOrder::Single
                };
                bond(&mut b, phosphorus, oxygen, order);
                names.push((name, oxygen));
            }
            names
        });

        let o5 = nucleoside.atom(NucleotideAtom::O5Prime);
        let o3 = nucleoside.atom(NucleotideAtom::O3Prime);
        let last = position == count;
        let new = b.append(molecule, |atom| {
            let bonded =
                (Some(atom.id()) == o5 && phosphate.is_some()) || (Some(atom.id()) == o3 && !last);
            let hydrogens = if bonded { Some(0) } else { atom.hydrogens };
            Some(Atom { hydrogens, ..*atom })
        });
        let phosphate = phosphate.unwrap_or_default();
        let unit = nucleoside.moved(&new, &phosphate);

        if let Some(&(_, phosphorus)) = phosphate.first() {
            let o5 = unit.atom(NucleotideAtom::O5Prime);
            bond(
                &mut b,
                phosphorus,
                o5.expect("a nucleoside has one"),
                BondOrder::Single,
            );
            if let Some(before) = units.last() {
                let o3 = before.atom(NucleotideAtom::O3Prime);
                bond(
                    &mut b,
                    phosphorus,
                    o3.expect("a nucleoside has one"),
                    BondOrder::Single,
                );
            }
        }
        units.push(unit);
    }

    Ok(Built {
        molecule: b
            .build(Hydrogens::AsStated)
            .expect("no aromatic bond is left open"),
        chain: Chain {
            units,
            cyclic: false,
        },
    })
}

/// Where each of `atoms` went, for those that went anywhere.
pub(crate) fn moved_atoms(atoms: &[AtomId], to: &AtomMap<Option<AtomId>>) -> Vec<AtomId> {
    atoms.iter().filter_map(|&id| to[id]).collect()
}

impl Residue {
    /// This residue of a reference as copied into a molecule being built,
    /// with each atom where `to` has it and its ends as given.
    fn moved(&self, to: &AtomMap<Option<AtomId>>, n_end: End<NCap>, c_end: End<CCap>) -> Residue {
        let at = |id: AtomId| to[id].expect("the backbone is kept");
        let names = self.names().iter();
        Residue {
            nitrogen: at(self.nitrogen),
            alpha: at(self.alpha),
            carbonyl: at(self.carbonyl),
            side_chain: moved_atoms(&self.side_chain, to),
            n_end,
            c_end,
            names: crate::chain::names(names.filter_map(|(name, id)| Some((name, to[id]?)))),
            ..self.clone()
        }
    }
}

impl Nucleotide {
    /// This nucleoside of a reference as copied into a molecule being
    /// built, with each atom where `to` has it and the atoms of the
    /// `phosphate` on its 5′ oxygen.
    fn moved(
        &self,
        to: &AtomMap<Option<AtomId>>,
        phosphate: &[(NucleotideAtom, AtomId)],
    ) -> Nucleotide {
        let names = self.names().iter();
        let names = names.filter_map(|(name, id)| Some((name, to[id]?)));
        Nucleotide {
            anomeric: to[self.anomeric].expect("every atom is kept"),
            base_atoms: moved_atoms(&self.base_atoms, to),
            names: crate::chain::names(phosphate.iter().copied().chain(names)),
            ..self.clone()
        }
    }
}
