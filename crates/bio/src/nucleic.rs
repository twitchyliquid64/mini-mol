//! Nucleotides, and the DNA and RNA they make.

use std::sync::OnceLock;

use mm_algo::neutralise;
use mm_core::{AtomId, AtomRef, BondOrder, Element, Locants, Molecule, Ring};

use crate::atoms::NucleotideAtom;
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
/// Each base with its name, its nucleoside written as SMILES base first,
/// and the names of the base's atoms in the order written.
const TABLE: [(Nucleobase, &str, &str, &str); 5] = [
    (
        Nucleobase::A,
        "adenine",
        "Nc1ncnc2c1ncn2C1OC(CO)C(O)C1O",
        "N6 C6 N1 C2 N3 C4 C5 N7 C8 N9",
    ),
    (
        Nucleobase::C,
        "cytosine",
        "Nc1ccn(c(=O)n1)C1OC(CO)C(O)C1O",
        "N4 C4 C5 C6 N1 C2 O2 N3",
    ),
    (
        Nucleobase::G,
        "guanine",
        "Nc1nc2n(cnc2c(=O)[nH]1)C1OC(CO)C(O)C1O",
        "N2 C2 N3 C4 N9 C8 N7 C5 C6 O6 N1",
    ),
    (
        Nucleobase::T,
        "thymine",
        "Cc1cn(c(=O)[nH]c1=O)C1OC(CO)C(O)C1",
        "C7 C5 C6 N1 C2 O2 N3 C4 O4",
    ),
    (
        Nucleobase::U,
        "uracil",
        "O=c1ccn(c(=O)[nH]1)C1OC(CO)C(O)C1O",
        "O4 C4 C5 C6 N1 C2 O2 N3",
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
    /// The atoms that have names.
    names: Vec<(NucleotideAtom, AtomId)>,
}

impl Nucleotide {
    /// The atom called `name`: `C1'`, `P`, or adenine's `N6`. `None` if
    /// this nucleotide has no such atom, or the name is one of the base's
    /// and the base is not one of the five.
    ///
    /// The phosphate named is the one on the 5′ oxygen. Of its oxygens
    /// that join nothing else, the double bonded one is `OP1` and the
    /// rest follow in id order. Hydrogens have no names.
    pub fn atom(&self, name: NucleotideAtom) -> Option<AtomId> {
        self.names.iter().find(|n| n.0 == name).map(|n| n.1)
    }

    /// The name of atom `id`, if it is in this nucleotide and has one.
    pub fn atom_name(&self, id: AtomId) -> Option<NucleotideAtom> {
        self.names.iter().find(|n| n.1 == id).map(|n| n.0)
    }

    /// Every atom with a name: the phosphate's, the sugar's, the base's.
    pub fn named_atoms(&self) -> &[(NucleotideAtom, AtomId)] {
        &self.names
    }

    /// The nucleotide's atom names as a numbering: `C5'`, `N9`.
    pub fn locants(&self) -> Locants {
        let named = self.names.iter().map(|&(name, id)| (name.name(), id));
        Locants::from_pairs(named).expect("a nucleotide names each atom once")
    }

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

    /// The nucleotide at `position`, counted from 1 at the 5′ end as
    /// sequences are numbered.
    pub fn nucleotide(&self, position: usize) -> Option<&Nucleotide> {
        self.nucleotides.get(position.checked_sub(1)?)
    }

    /// The atom called `name` in the nucleotide at `position`, counted
    /// from 1: `atom(3, NucleotideAtom::N9)`.
    pub fn atom(&self, position: usize, name: NucleotideAtom) -> Option<AtomId> {
        self.nucleotide(position)?.atom(name)
    }

    /// The nucleotide `back` from the 3′ end, counted from 1: the last
    /// nucleotide is `nucleotide_from_end(1)`.
    pub fn nucleotide_from_end(&self, back: usize) -> Option<&Nucleotide> {
        self.nucleotide((self.nucleotides.len() + 1).checked_sub(back)?)
    }

    /// The 5′ end: the 5′ carbon of the first nucleotide, whatever is on
    /// its oxygen. `None` for a cyclic chain, which has no ends, and for
    /// one of no nucleotides.
    pub fn five_prime_end(&self) -> Option<AtomId> {
        let first = self.nucleotides.first().filter(|_| !self.cyclic)?;
        first.atom(NucleotideAtom::C5Prime)
    }

    /// The 3′ end: the 3′ carbon of the last nucleotide. `None` for a
    /// cyclic chain and for one of no nucleotides.
    pub fn three_prime_end(&self) -> Option<AtomId> {
        let last = self.nucleotides.last().filter(|_| !self.cyclic)?;
        last.atom(NucleotideAtom::C3Prime)
    }

    /// Every named atom of the chain as one numbering, each name after
    /// its nucleotide's position: `3.N9`, `1.C5'`.
    pub fn locants(&self) -> Locants {
        crate::amino::chain_locants(self.nucleotides.iter().map(Nucleotide::locants))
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
        let found = bases().find(0, mol, &base_atoms);
        let (base, base_names) = found.map_or((None, Vec::new()), |(b, l)| (Some(b), l));
        let mut names = phosphate_names(mol, unit);
        names.extend(unit.names());
        names.extend(base_names);
        Nucleotide {
            sugar: unit.sugar,
            anomeric: unit.c1,
            base,
            base_atoms,
            names,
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
    c2: AtomId,
    c3: AtomId,
    c4: AtomId,
    c5: AtomId,
    /// The ring's oxygen.
    o4: AtomId,
    /// The oxygens on the 2′, 3′ and 5′ carbons.
    o2: Option<AtomId>,
    o3: Option<AtomId>,
    o5: Option<AtomId>,
    sugar: Sugar,
}

impl Unit {
    /// The sugar's atoms by name, from the 5′ end round to 1′.
    fn names(&self) -> Vec<(NucleotideAtom, AtomId)> {
        use NucleotideAtom::*;
        [
            (O5Prime, self.o5),
            (C5Prime, Some(self.c5)),
            (C4Prime, Some(self.c4)),
            (O4Prime, Some(self.o4)),
            (C3Prime, Some(self.c3)),
            (O3Prime, self.o3),
            (C2Prime, Some(self.c2)),
            (O2Prime, self.o2),
            (C1Prime, Some(self.c1)),
        ]
        .into_iter()
        .filter_map(|(name, id)| Some((name, id?)))
        .collect()
    }
}

/// The phosphorus on a unit's 5′ oxygen and its oxygens that join nothing
/// else, by name: the double bonded one first, then in id order.
fn phosphate_names(mol: &Molecule, unit: &Unit) -> Vec<(NucleotideAtom, AtomId)> {
    use NucleotideAtom::*;
    let phosphorus = unit
        .o5
        .and_then(|o5| heavy(mol.atom(o5)).find(|p| p.element == Element::Phosphorus));
    let Some(phosphorus) = phosphorus else {
        return Vec::new();
    };
    let mut oxygens: Vec<(bool, AtomId)> = phosphorus
        .neighbours()
        .filter(|(to, _)| to.element == Element::Oxygen && heavy(*to).count() == 1)
        .map(|(to, bond)| (bond.order() != BondOrder::Double, to.id()))
        .collect();
    oxygens.sort();
    let mut names = vec![(P, phosphorus.id())];
    names.extend([OP1, OP2, OP3].into_iter().zip(oxygens.iter().map(|o| o.1)));
    names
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
        let o2 = on(c2, Element::Oxygen).map(|o| o.id());
        Some(Unit {
            c1,
            n: n.id(),
            c2,
            c3,
            c4,
            c5: c5.id(),
            o4: at(0),
            o2,
            o3: on(c3, Element::Oxygen).map(|o| o.id()),
            o5: heavy(c5)
                .find(|to| to.element == Element::Oxygen)
                .map(|o| o.id()),
            sugar: if o2.is_some() {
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
fn bases() -> &'static Named<Nucleobase, NucleotideAtom> {
    static BASES: OnceLock<Named<Nucleobase, NucleotideAtom>> = OnceLock::new();
    BASES.get_or_init(|| {
        let mut named = Named::new();
        for (base, _, smiles, names) in TABLE {
            let mol = reference(smiles);
            let unit = &units(&mol)[0];
            let atoms = base_atoms(&mol, unit);
            // The base is written first, so its atoms are the first ids.
            let labels: Vec<(AtomId, NucleotideAtom)> = mol
                .atoms()
                .zip(names.split(' '))
                .map(|(atom, name)| {
                    assert!(atoms.contains(&atom.id()), "{smiles}: {name}");
                    let name = NucleotideAtom::from_name(name);
                    (atom.id(), name.unwrap_or_else(|| panic!("{smiles}")))
                })
                .collect();
            assert_eq!(labels.len(), atoms.len(), "{smiles}");
            named.add(base, 0, &mol, &atoms, &labels);
        }
        named
    })
}
