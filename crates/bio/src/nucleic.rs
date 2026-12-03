//! Nucleotides, and the DNA and RNA they make.

use std::sync::OnceLock;

use mm_algo::neutralise;
use mm_core::{
    AtomId, AtomMap, AtomRef, BondOrder, Element, Locants, Molecule, Ring, UnknownHydrogens,
};

use crate::atoms::NucleotideAtom;
use crate::chain::{Chain, Unit, chains, names};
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
    /// The base as SMILES up to the nitrogen that carries the sugar, for
    /// a sugar's 1′ carbon to be written after.
    pub(crate) fn attached(self) -> &'static str {
        let nucleoside = TABLE[self as usize].2;
        let sugar = nucleoside
            .rfind("C1OC(")
            .expect("each is written base first");
        &nucleoside[..sugar]
    }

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
    pub(crate) names: Locants<NucleotideAtom>,
}

/// The atoms by name: [`atom`](Unit::atom) gives the one called `C1'`,
/// `P`, or adenine's `N6`, and `None` if this nucleotide has no such atom,
/// or the name is one of the base's and the base is not one of the five.
///
/// The phosphate named is the one on the 5′ oxygen. Of its oxygens
/// that join nothing else, the double bonded one is `OP1` and the
/// rest follow in id order. Hydrogens have no names.
impl Unit for Nucleotide {
    type Atom = NucleotideAtom;

    /// The base's letter, or `N` if it is not one of the five.
    fn letter(&self) -> char {
        self.base.map_or('N', Nucleobase::letter)
    }

    /// Every atom with a name: the phosphate's, the sugar's, the base's.
    fn names(&self) -> &Locants<NucleotideAtom> {
        &self.names
    }
}

/// A run of nucleotides joined 3′ to 5′ by phosphates, from the 5′ end to
/// the 3′ end: a [`Chain`] of [`Nucleotide`]s.
pub type NucleicAcid = Chain<Nucleotide>;

impl Chain<Nucleotide> {
    /// DNA if every sugar is deoxyribose, otherwise RNA.
    pub fn kind(&self) -> NucleicKind {
        if self.units.iter().all(|n| n.sugar == Sugar::Deoxyribose) {
            NucleicKind::Dna
        } else {
            NucleicKind::Rna
        }
    }

    /// The bases 5′ to 3′, with `N` for one that is not one of the five.
    pub fn sequence(&self) -> NucleicSequence {
        NucleicSequence::new(self.kind(), self.units.iter().map(|n| n.base))
    }

    /// The 5′ end: the 5′ carbon of the first nucleotide, whatever is on
    /// its oxygen. `None` for a cyclic chain, which has no ends, and for
    /// one of no nucleotides.
    pub fn five_prime_end(&self) -> Option<AtomId> {
        self.start()?.atom(NucleotideAtom::C5Prime)
    }

    /// The 3′ end: the 3′ carbon of the last nucleotide. `None` for a
    /// cyclic chain and for one of no nucleotides.
    pub fn three_prime_end(&self) -> Option<AtomId> {
        self.end()?.atom(NucleotideAtom::C3Prime)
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
///
/// `Err` if any atom's hydrogen count is not known
/// ([`Molecule::check_hydrogens`]).
pub fn nucleic_acids(mol: &Molecule) -> Result<Vec<NucleicAcid>, UnknownHydrogens> {
    mol.check_hydrogens()?;
    Ok(find_nucleic_acids(mol))
}

/// [`nucleic_acids`], on a molecule whose hydrogen counts are known.
pub(crate) fn find_nucleic_acids(mol: &Molecule) -> Vec<NucleicAcid> {
    let mol = &neutralise(mol);
    let units = units(mol);
    let follows: Vec<Option<usize>> = units
        .iter()
        .enumerate()
        .map(|(i, unit)| {
            let phosphorus = mol
                .atom(unit.o3?)
                .heavy_neighbours()
                .find(|p| p.element == Element::Phosphorus)?;
            phosphorus.heavy_neighbours().find_map(|o| {
                units
                    .iter()
                    .position(|next| next.o5 == Some(o.id()))
                    .filter(|&next| next != i)
            })
        })
        .collect();
    let nucleotide = |unit: &Placed| {
        let base_atoms = base_atoms(mol, unit);
        let found = bases().find(0, mol, &base_atoms);
        let (base, base_names) = found.map_or((None, Vec::new()), |(b, l)| (Some(b), l));
        let mut names = phosphate_names(mol, unit);
        names.extend(unit.names());
        names.extend(base_names);
        let names = self::names(names);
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
        .map(|run| Chain {
            units: run.units.iter().map(|&i| nucleotide(&units[i])).collect(),
            cyclic: run.cyclic,
        })
        .collect()
}

/// The atoms that place one nucleotide.
struct Placed {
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

impl Placed {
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
fn phosphate_names(mol: &Molecule, unit: &Placed) -> Vec<(NucleotideAtom, AtomId)> {
    use NucleotideAtom::*;
    let phosphorus = unit.o5.and_then(|o5| {
        mol.atom(o5)
            .heavy_neighbours()
            .find(|p| p.element == Element::Phosphorus)
    });
    let Some(phosphorus) = phosphorus else {
        return Vec::new();
    };
    let mut oxygens: Vec<(bool, AtomId)> = phosphorus
        .bonds()
        .filter(|(_, to)| to.element == Element::Oxygen && to.heavy_neighbours().count() == 1)
        .map(|(bond, to)| (bond.order() != BondOrder::Double, to.id()))
        .collect();
    oxygens.sort();
    let mut names = vec![(P, phosphorus.id())];
    names.extend([OP1, OP2, OP3].into_iter().zip(oxygens.iter().map(|o| o.1)));
    names
}

fn units(mol: &Molecule) -> Vec<Placed> {
    let mut units: Vec<Placed> = mol
        .rings()
        .iter()
        .filter_map(|ring| unit(mol, ring))
        .collect();
    units.sort_by_key(|unit| unit.c1);
    units
}

fn unit(mol: &Molecule, ring: &Ring) -> Option<Placed> {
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
        mol.atom(id)
            .heavy_neighbours()
            .find(|to| to.element == element && !ring.contains(to.id()))
    };

    // Numbered either way round from the oxygen: 1′ is the carbon with
    // the base, 4′ the one with the 5′ carbon.
    [[1, 2, 3, 4], [4, 3, 2, 1]].into_iter().find_map(|steps| {
        let [c1, c2, c3, c4] = steps.map(at);
        let n = on(c1, Element::Nitrogen)?;
        let c5 = on(c4, Element::Carbon)?;
        let o2 = on(c2, Element::Oxygen).map(|o| o.id());
        Some(Placed {
            c1,
            n: n.id(),
            c2,
            c3,
            c4,
            c5: c5.id(),
            o4: at(0),
            o2,
            o3: on(c3, Element::Oxygen).map(|o| o.id()),
            o5: c5
                .heavy_neighbours()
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
fn base_atoms(mol: &Molecule, unit: &Placed) -> Vec<AtomId> {
    let mut seen = AtomMap::new(mol, false);
    seen[unit.c1] = true;
    seen[unit.n] = true;
    let mut stack = vec![unit.n];
    let mut atoms = Vec::new();
    while let Some(id) = stack.pop() {
        atoms.push(id);
        for to in mol.atom(id).neighbours() {
            if !seen[to.id()] {
                seen[to.id()] = true;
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
