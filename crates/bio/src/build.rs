//! Builds the molecule for a sequence: a peptide from its amino acids, or
//! a strand of DNA or RNA from its bases.
//!
//! [`peptide`] and [`nucleic_acid`] each return the molecule together with
//! its [`Chain`]. So the atoms of the built molecule are available by name
//! immediately, without a search for the chain in the molecule:
//!
//! ```
//! use mm_bio::AminoAcid::{Gly, Ser};
//! use mm_bio::build::{self, PeptideOptions};
//! use mm_bio::AminoAtom;
//! use mm_core::Element;
//!
//! let built = build::peptide(&[Gly.into(), Ser.into()], PeptideOptions::default()).unwrap();
//! assert_eq!(built.molecule.formula().to_string(), "C5H10N2O4");
//!
//! let oxygen = built.chain.atom(2, AminoAtom::OG).unwrap();
//! assert!(built.molecule.atom(oxygen).is(Element::Oxygen));
//! ```
//!
//! The input types prevent most invalid requests. A peptide is a slice of
//! [`Monomer`]s. Each monomer is an amino acid or a [`Variant`] of one, so
//! a variant always replaces its own amino acid. The [`Ends`] of a peptide
//! are capped or cyclic but not both, and each cap type fits only one end.
//! The [`NucleicSequence`] of a strand can contain an unknown base (`N`),
//! which cannot be built and gives an error.
//!
//! To build from text, parse the sequence first. The
//! [`monomers`](AminoSequence::monomers) of an [`AminoSequence`] are the
//! input of [`peptide`]: `"GS".parse::<AminoSequence>()?.monomers()?`.
//!
//! The built molecule is neutral and has implicit hydrogens. Each unit is
//! a copy of the reference molecule that the recognition functions use. So
//! [`peptides`](crate::peptides) and [`nucleic_acids`](crate::nucleic_acids)
//! find in the molecule the same chain that was returned with it.

use std::collections::HashMap;

use mm_core::{
    Atom, AtomId, AtomMap, BondOrder, CheckedMolecule, Element, Hydrogens, Molecule,
    MoleculeBuilder,
};
use thiserror::Error;

use crate::amino::{AminoAcid, CCap, End, NCap, Residue, Variant};
use crate::atoms::{AminoAtom, NucleotideAtom};
use crate::chain::{Chain, Unit};
use crate::named::reference;
use crate::nucleic::{Nucleobase, Nucleotide};
use crate::sequence::{AminoSequence, NucleicKind, NucleicSequence};

/// A molecule built from a sequence, together with its chain.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Built<U> {
    /// The molecule. Every atom has a known hydrogen count.
    pub molecule: CheckedMolecule,
    /// The units of `molecule`, in the order of the sequence.
    pub chain: Chain<U>,
}

/// The reason a sequence cannot be built.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum BuildError {
    /// The residue or base at this position, counted from 1, is unknown.
    #[error("position {0} is not known, so there is nothing to build there")]
    Unknown(usize),
    #[error("a ring needs at least two residues")]
    RingTooShort,
    /// The nitrogen of the residue at this position, counted from 1, has
    /// no hydrogen to replace with a bond.
    #[error("the nitrogen at position {0} has no hydrogen to give up for a bond")]
    NothingToJoin(usize),
}

/// The configuration of each residue to build.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Handedness {
    /// The configuration of the amino acids in proteins.
    #[default]
    L,
    /// The mirror image of the L form. Every stereocentre of each residue
    /// is inverted, so threonine becomes D-threonine and not
    /// D-allo-threonine.
    D,
    /// No configuration is specified at any stereocentre.
    Unstated,
}

/// One residue of a peptide to build: an amino acid in its standard form,
/// or a [`Variant`] of one, such as phosphoserine.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Monomer {
    AminoAcid(AminoAcid),
    Variant(Variant),
}

impl Monomer {
    /// Returns the amino acid that this is, or is a form of.
    pub const fn amino_acid(self) -> AminoAcid {
        match self {
            Monomer::AminoAcid(amino_acid) => amino_acid,
            Monomer::Variant(variant) => variant.amino_acid(),
        }
    }

    /// Returns the SMILES of the free amino acid to build from.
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
    /// Returns each residue as a [`Monomer`] to build, in the standard
    /// form of its amino acid.
    ///
    /// # Errors
    ///
    /// Returns [`BuildError::Unknown`] at the first unknown residue (`X`),
    /// which cannot be built.
    pub fn monomers(&self) -> Result<Vec<Monomer>, BuildError> {
        self.residues()
            .iter()
            .enumerate()
            .map(|(i, residue)| residue.map(Monomer::from).ok_or(BuildError::Unknown(i + 1)))
            .collect()
    }
}

/// The ends of a peptide chain: two ends, each free or capped, or a ring,
/// which has no ends to cap.
///
/// ```
/// use mm_bio::build::Ends;
/// use mm_bio::{CCap, NCap};
///
/// let capped = Ends::Linear { n_cap: Some(NCap::Acetyl), c_cap: Some(CCap::Amide) };
/// ```
///
/// Each cap type fits only its own end:
///
/// ```compile_fail
/// use mm_bio::build::Ends;
/// use mm_bio::CCap;
///
/// let backwards = Ends::Linear { n_cap: Some(CCap::Amide), c_cap: None };
/// ```
///
/// A ring has no ends to cap:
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

/// The default is a free amine at one end and a free acid at the other.
impl Default for Ends {
    fn default() -> Ends {
        Ends::Linear {
            n_cap: None,
            c_cap: None,
        }
    }
}

/// The properties of the peptide to build that the residues do not
/// specify.
///
/// The default is L residues, a free amine at the N terminus and a free
/// acid at the C terminus.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct PeptideOptions {
    pub handedness: Handedness,
    pub ends: Ends,
}

/// A free amino acid to build from: the molecule parsed from its SMILES,
/// and the residue that the recognition function finds in it.
struct Reference {
    molecule: Molecule,
    residue: Residue,
}

/// Returns `smiles` with the configuration `handedness`: unchanged, as
/// its mirror image, or with no stereochemistry.
fn handed(smiles: &str, handedness: Handedness) -> String {
    match handedness {
        Handedness::L => smiles.to_owned(),
        Handedness::Unstated => smiles.replace('@', ""),
        // Each centre is written @ or @@. Swap them through a temporary mark.
        Handedness::D => smiles
            .replace("@@", "!")
            .replace('@', "@@")
            .replace('!', "@"),
    }
}

/// Builds the peptide of `residues`, N terminus first, with neutral side
/// chains.
///
/// An empty slice builds the empty molecule and a chain of no residues.
///
/// # Errors
///
/// - [`BuildError::RingTooShort`] if the ends are [`Ends::Cyclic`] and
///   there are fewer than two residues.
/// - [`BuildError::NothingToJoin`] if the nitrogen of a residue must form
///   a bond and has no hydrogen to replace.
pub fn peptide(
    residues: &[Monomer],
    options: PeptideOptions,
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
        // A joined nitrogen loses one hydrogen, and a joined acid loses its
        // OH.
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
        molecule: b.build_checked(Hydrogens::AsStated).expect(
            "no aromatic bond is left open, and each atom has the known count of its reference",
        ),
        chain: Chain { units, cyclic },
    })
}

/// The properties of the strand to build that the sequence does not
/// specify.
///
/// The default is a free hydroxyl group on the 5′ carbon of the first
/// nucleotide and on the 3′ carbon of the last, with a phosphate between
/// each adjacent pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct NucleicOptions {
    /// Whether the first nucleotide has a phosphate on its 5′ oxygen. A
    /// strand cut from a longer strand has one. So does a single
    /// nucleotide, as opposed to a nucleoside.
    pub five_prime_phosphate: bool,
}

/// Returns the sugar of a nucleoside as SMILES, to write after the
/// nitrogen of the base: the β-D-furanose, starting from its 1′ carbon.
const fn sugar(kind: NucleicKind) -> &'static str {
    match kind {
        NucleicKind::Rna => "[C@H]3[C@@H]([C@@H]([C@H](O3)CO)O)O",
        NucleicKind::Dna => "[C@H]3C[C@@H]([C@H](O3)CO)O",
    }
}

/// Builds the strand for `sequence`, 5′ end first. The strand is DNA or
/// RNA according to [`NucleicSequence::kind`], and the stereochemistry of
/// the sugars is specified.
///
/// Each base is built on the sugar of the sequence kind, so a `U` in a
/// DNA sequence becomes a deoxyuridine. An empty sequence builds the
/// empty molecule and a chain of no nucleotides.
///
/// # Errors
///
/// Returns [`BuildError::Unknown`] at the first unknown base (`N`).
pub fn nucleic_acid(
    sequence: &NucleicSequence,
    options: NucleicOptions,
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

        // Add the phosphate on the 5′ oxygen of this nucleotide: a
        // phosphorus, a double bonded oxygen and one OH. The first
        // nucleotide of the strand gets two OH.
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
        molecule: b.build_checked(Hydrogens::AsStated).expect(
            "no aromatic bond is left open, and each atom has the known count of its reference",
        ),
        chain: Chain {
            units,
            cyclic: false,
        },
    })
}

/// Returns the new id of each of `atoms`, for the atoms that `to` maps.
pub(crate) fn moved_atoms(atoms: &[AtomId], to: &AtomMap<Option<AtomId>>) -> Vec<AtomId> {
    atoms.iter().filter_map(|&id| to[id]).collect()
}

impl Residue {
    /// Returns this residue of a reference as copied into a molecule under
    /// construction. `to` maps each atom to its new id, and the ends are
    /// as given.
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
    /// Returns this nucleoside of a reference as copied into a molecule
    /// under construction. `to` maps each atom to its new id. `phosphate`
    /// gives the atoms of the phosphate on its 5′ oxygen.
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
