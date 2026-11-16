//! Nucleotides, and the DNA and RNA they make.

use std::sync::OnceLock;

use mm_algo::neutralise;
use mm_core::{AtomId, AtomRef, BondOrder, Element, Molecule, Ring};

use crate::chain::chains;
use crate::heavy;
use crate::named::{Named, reference};
use crate::sequence::{NucleicKind, NucleicSequence};

/// The five bases of DNA and RNA.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Nucleobase {
    /// Adenine.
    A,
    /// Cytosine.
    C,
    /// Guanine.
    G,
    /// Thymine, in DNA.
    T,
    /// Uracil, in RNA.
    U,
}

/// Each base with its name and its nucleoside written as SMILES.
const TABLE: [(Nucleobase, &str, &str); 5] = [
    (Nucleobase::A, "adenine", "Nc1ncnc2c1ncn2C1OC(CO)C(O)C1O"),
    (Nucleobase::C, "cytosine", "Nc1ccn(c(=O)n1)C1OC(CO)C(O)C1O"),
    (
        Nucleobase::G,
        "guanine",
        "Nc1nc2n(cnc2c(=O)[nH]1)C1OC(CO)C(O)C1O",
    ),
    (
        Nucleobase::T,
        "thymine",
        "Cc1cn(c(=O)[nH]c1=O)C1OC(CO)C(O)C1",
    ),
    (
        Nucleobase::U,
        "uracil",
        "O=c1ccn(c(=O)[nH]1)C1OC(CO)C(O)C1O",
    ),
];

impl Nucleobase {
    pub const ALL: [Nucleobase; 5] = [
        Nucleobase::A,
        Nucleobase::C,
        Nucleobase::G,
        Nucleobase::T,
        Nucleobase::U,
    ];

    /// The base's letter: `A`.
    pub const fn letter(self) -> char {
        match self {
            Nucleobase::A => 'A',
            Nucleobase::C => 'C',
            Nucleobase::G => 'G',
            Nucleobase::T => 'T',
            Nucleobase::U => 'U',
        }
    }

    /// The name in lowercase: `adenine`.
    pub const fn name(self) -> &'static str {
        TABLE[self as usize].1
    }

    /// The base with this letter, in either case.
    pub fn from_letter(letter: char) -> Option<Nucleobase> {
        let letter = letter.to_ascii_uppercase();
        Nucleobase::ALL.into_iter().find(|b| b.letter() == letter)
    }
}

/// The sugar of a nucleotide.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Sugar {
    /// With an oxygen on the 2′ carbon: RNA's.
    Ribose,
    /// Without: DNA's.
    Deoxyribose,
}

/// One nucleotide found in a molecule: a sugar ring carrying a base, with
/// or without phosphate.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Nucleotide {
    pub sugar: Sugar,
    /// The sugar's 1′ carbon, which carries the base.
    pub anomeric: AtomId,
    /// The base's atoms, hydrogen atoms included, in id order, starting
    /// with the nitrogen bonded to the sugar.
    pub base_atoms: Vec<AtomId>,
    /// Which base it is, if one of the five.
    pub base: Option<Nucleobase>,
}

impl Nucleotide {
    /// The base's letter, or `N` if it is not one of the five.
    pub fn letter(&self) -> char {
        self.base.map_or('N', Nucleobase::letter)
    }
}

/// A run of nucleotides joined 3′ to 5′ by phosphates, from the 5′ end to
/// the 3′ end.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NucleicAcid {
    pub nucleotides: Vec<Nucleotide>,
    /// Whether the last nucleotide is joined back to the first.
    pub cyclic: bool,
}

impl NucleicAcid {
    /// DNA if every sugar is deoxyribose, otherwise RNA.
    pub fn kind(&self) -> NucleicKind {
        if self
            .nucleotides
            .iter()
            .all(|n| n.sugar == Sugar::Deoxyribose)
        {
            NucleicKind::Dna
        } else {
            NucleicKind::Rna
        }
    }

    /// The bases 5′ to 3′, with `N` for one that is not one of the five.
    pub fn sequence(&self) -> NucleicSequence {
        NucleicSequence::new(self.kind(), self.nucleotides.iter().map(|n| n.base))
    }
}

/// Every run of nucleotides in `mol` joined by phosphates, a nucleotide or
/// nucleoside joined to no other as a run of one.
///
/// A nucleotide is a five-membered ring of four carbons and an oxygen, all
/// single bonds, with a nitrogen on one carbon beside the oxygen (the
/// base, on 1′) and a carbon on the other (5′, on 4′). Two are joined
/// where the oxygen on one's 3′ carbon and the oxygen on the other's 5′
/// carbon are on the same phosphorus.
///
/// The sugar's stereo is not looked at, so arabinose reads as ribose, and
/// a base bonded through carbon, as in pseudouridine, is not found.
pub fn nucleic_acids(mol: &Molecule) -> Vec<NucleicAcid> {
    let mol = &neutralise(mol);
    let units = units(mol);
    let follows: Vec<Option<usize>> = units
        .iter()
        .enumerate()
        .map(|(i, unit)| {
            let phosphorus =
                heavy(mol.atom(unit.o3?)).find(|p| p.element == Element::Phosphorus)?;
            heavy(phosphorus).find_map(|o| {
                units
                    .iter()
                    .position(|next| next.o5 == Some(o.id()))
                    .filter(|&next| next != i)
            })
        })
        .collect();
    let nucleotide = |unit: &Unit| {
        let base_atoms = base_atoms(mol, unit);
        Nucleotide {
            sugar: unit.sugar,
            anomeric: unit.c1,
            base: bases().name(0, mol, &base_atoms),
            base_atoms,
        }
    };
    chains(&follows)
        .into_iter()
        .map(|chain| NucleicAcid {
            nucleotides: chain.units.iter().map(|&i| nucleotide(&units[i])).collect(),
            cyclic: chain.cyclic,
        })
        .collect()
}

/// The atoms that place one nucleotide.
struct Unit {
    c1: AtomId,
    /// The base's nitrogen on `c1`.
    n: AtomId,
    /// The oxygens on the 3′ and 5′ carbons.
    o3: Option<AtomId>,
    o5: Option<AtomId>,
    sugar: Sugar,
}

fn units(mol: &Molecule) -> Vec<Unit> {
    let mut units: Vec<Unit> = mol
        .rings()
        .iter()
        .filter_map(|ring| unit(mol, ring))
        .collect();
    units.sort_by_key(|unit| unit.c1);
    units
}

fn unit(mol: &Molecule, ring: &Ring) -> Option<Unit> {
    let atoms = ring.atoms();
    let single = ring
        .bonds()
        .iter()
        .all(|&bond| mol.bond(bond).order() == BondOrder::Single);
    let is = |id: AtomId, element| mol.atom(id).element == element;
    let oxygens = atoms.iter().filter(|&&id| is(id, Element::Oxygen)).count();
    let carbons = atoms.iter().filter(|&&id| is(id, Element::Carbon)).count();
    if atoms.len() != 5 || !single || oxygens != 1 || carbons != 4 {
        return None;
    }
    let oxygen = atoms.iter().position(|&id| is(id, Element::Oxygen))?;
    let at = |step: usize| atoms[(oxygen + step) % 5];
    // An atom of `element` on `id` and off the ring.
    let on = |id: AtomId, element: Element| -> Option<AtomRef<'_>> {
        heavy(mol.atom(id)).find(|to| to.element == element && !ring.contains(to.id()))
    };

    // Numbered either way round from the oxygen: 1′ is the carbon with
    // the base, 4′ the one with the 5′ carbon.
    [[1, 2, 3, 4], [4, 3, 2, 1]].into_iter().find_map(|steps| {
        let [c1, c2, c3, c4] = steps.map(at);
        let n = on(c1, Element::Nitrogen)?;
        let c5 = on(c4, Element::Carbon)?;
        Some(Unit {
            c1,
            n: n.id(),
            o3: on(c3, Element::Oxygen).map(|o| o.id()),
            o5: heavy(c5)
                .find(|to| to.element == Element::Oxygen)
                .map(|o| o.id()),
            sugar: if on(c2, Element::Oxygen).is_some() {
                Sugar::Ribose
            } else {
                Sugar::Deoxyribose
            },
        })
    })
}

/// The base: everything reached from its nitrogen without going back to
/// the sugar.
fn base_atoms(mol: &Molecule, unit: &Unit) -> Vec<AtomId> {
    let mut seen = vec![false; mol.len()];
    seen[unit.c1.index()] = true;
    seen[unit.n.index()] = true;
    let mut stack = vec![unit.n];
    let mut atoms = Vec::new();
    while let Some(id) = stack.pop() {
        atoms.push(id);
        for (to, _) in mol.atom(id).neighbours() {
            if !seen[to.id().index()] {
                seen[to.id().index()] = true;
                stack.push(to.id());
            }
        }
    }
    atoms[1..].sort();
    atoms
}

/// The five bases, cut from [`TABLE`] the way they are cut from any
/// molecule.
fn bases() -> &'static Named<Nucleobase> {
    static BASES: OnceLock<Named<Nucleobase>> = OnceLock::new();
    BASES.get_or_init(|| {
        let mut named = Named::new();
        for (base, _, smiles) in TABLE {
            let mol = reference(smiles);
            let unit = &units(&mol)[0];
            named.add(base, 0, &mol, &base_atoms(&mol, unit));
        }
        named
    })
}
