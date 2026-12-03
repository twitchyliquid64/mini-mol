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
//! use mm_bio::sequence::AminoSequence;
//! use mm_bio::AminoAtom;
//! use mm_core::Element;
//!
//! let gly_ser = AminoSequence::from([Gly, Ser]);
//! let built = build::peptide(&gly_ser, &PeptideOptions::default()).unwrap();
//! assert_eq!(built.molecule.formula().to_string(), "C5H10N2O4");
//!
//! let oxygen = built.chain.atom(2, AminoAtom::OG).unwrap();
//! assert_eq!(built.molecule.atom(oxygen).element, Element::Oxygen);
//! ```
//!
//! A sequence is typed, so there is nothing to get wrong in it but a
//! residue or base not known (`X`, `N`), which cannot be built. One read
//! from text is a `parse` away: `"GS".parse::<AminoSequence>()`.
//!
//! What is built is neutral, with its hydrogens as counts. Each unit is the
//! reference the recognisers know it by, so
//! [`peptides`](crate::peptides) and [`nucleic_acids`](crate::nucleic_acids)
//! find in the molecule the same chain that was given with it.

use std::collections::HashMap;

use mm_core::{Atom, AtomId, AtomMap, BondOrder, Element, Hydrogens, Molecule, MoleculeBuilder};
use thiserror::Error;

use crate::amino::{Cap, End, Residue, Variant};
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
    #[error("{name} goes on the other end of a peptide", name = .0.name())]
    CapOnWrongEnd(Cap),
    #[error("a cyclic peptide has no ends to cap")]
    CapOnARing,
    #[error("a ring needs at least two residues")]
    RingTooShort,
    /// A variant was asked for at a position the sequence does not have.
    #[error("there is no position {0} for {name} to be at", name = .1.name())]
    NoSuchPosition(usize, Variant),
    /// A variant was asked for where the sequence has another amino acid.
    #[error("position {0} is not {of}, which {name} is a form of", of = .1.amino_acid().name(), name = .1.name())]
    VariantOfAnother(usize, Variant),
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

/// What a sequence does not say about the peptide to build.
///
/// The default is the plain peptide: L residues, a free amine at one end
/// and a free acid at the other, each side chain neutral and as its amino
/// acid is usually written.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct PeptideOptions {
    pub handedness: Handedness,
    /// A cap on the N terminus in place of the free amine:
    /// [`Cap::Acetyl`] or [`Cap::Formyl`].
    pub n_cap: Option<Cap>,
    /// A cap on the C terminus in place of the free acid: [`Cap::Amide`],
    /// [`Cap::MethylAmide`] or [`Cap::MethylEster`].
    pub c_cap: Option<Cap>,
    /// Residues to build in a form other than the usual, each by its
    /// position counted from 1: `(2, Variant::Phosphoserine)`. The
    /// sequence must have that variant's amino acid there.
    pub variants: Vec<(usize, Variant)>,
    /// Whether the last residue is joined back to the first.
    pub cyclic: bool,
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

/// The peptide `sequence` spells, N terminus first.
///
/// An empty sequence builds the empty molecule and a chain of no residues.
pub fn peptide(
    sequence: &AminoSequence,
    options: &PeptideOptions,
) -> Result<Built<Residue>, BuildError> {
    let count = sequence.len();
    for &(position, variant) in &options.variants {
        match position
            .checked_sub(1)
            .and_then(|i| sequence.residues().get(i))
        {
            None => return Err(BuildError::NoSuchPosition(position, variant)),
            Some(&residue) if residue != Some(variant.amino_acid()) => {
                return Err(BuildError::VariantOfAnother(position, variant));
            }
            Some(_) => {}
        }
    }
    let on_n = |cap| matches!(cap, Cap::Acetyl | Cap::Formyl);
    match (options.n_cap, options.c_cap) {
        (Some(cap), _) if !on_n(cap) => return Err(BuildError::CapOnWrongEnd(cap)),
        (_, Some(cap)) if on_n(cap) => return Err(BuildError::CapOnWrongEnd(cap)),
        (n, c) if options.cyclic && (n.is_some() || c.is_some()) => {
            return Err(BuildError::CapOnARing);
        }
        _ => {}
    }
    if options.cyclic && count < 2 {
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

    for (i, &amino_acid) in sequence.residues().iter().enumerate() {
        let position = i + 1;
        let amino_acid = amino_acid.ok_or(BuildError::Unknown(position))?;
        let variant = options.variants.iter().find(|v| v.0 == position);
        let smiles = variant.map_or(amino_acid.smiles(), |v| v.1.smiles());
        let Reference { molecule, residue } = references.entry(smiles).or_insert_with(|| {
            let molecule = reference(&handed(smiles, options.handedness));
            let residue = crate::amino::find_residues(&molecule).remove(0);
            Reference { molecule, residue }
        });

        let (first, last) = (i == 0, position == count);
        let n_end = match (first && !options.cyclic, options.n_cap) {
            (true, None) => End::Free,
            (true, Some(cap)) => End::Capped(cap),
            (false, _) => End::Peptide,
        };
        let c_end = match (last && !options.cyclic, options.c_cap) {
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
            let carbonyl = b.add_atom(cap_atom(Element::Carbon, u8::from(cap == Cap::Formyl)));
            let oxygen = b.add_atom(cap_atom(Element::Oxygen, 0));
            bond(&mut b, carbonyl, oxygen, BondOrder::Double);
            if cap == Cap::Acetyl {
                let methyl = b.add_atom(cap_atom(Element::Carbon, 3));
                bond(&mut b, carbonyl, methyl, single);
            }
            bond(&mut b, carbonyl, unit.nitrogen, single);
        }
        if let End::Capped(cap) = c_end {
            let on = match cap {
                Cap::MethylEster => cap_atom(Element::Oxygen, 0),
                Cap::MethylAmide => cap_atom(Element::Nitrogen, 1),
                _ => cap_atom(Element::Nitrogen, 2),
            };
            let on = b.add_atom(on);
            bond(&mut b, unit.carbonyl, on, single);
            if cap != Cap::Amide {
                let methyl = b.add_atom(cap_atom(Element::Carbon, 3));
                bond(&mut b, on, methyl, single);
            }
        }
        units.push(unit);
    }
    if let (true, Some(first), Some(last)) = (options.cyclic, units.first(), units.last()) {
        bond(&mut b, last.carbonyl, first.nitrogen, single);
    }

    Ok(Built {
        molecule: b
            .build(Hydrogens::AsStated)
            .expect("no aromatic bond is left open"),
        chain: Chain {
            units,
            cyclic: options.cyclic,
        },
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
    fn moved(&self, to: &AtomMap<Option<AtomId>>, n_end: End, c_end: End) -> Residue {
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
