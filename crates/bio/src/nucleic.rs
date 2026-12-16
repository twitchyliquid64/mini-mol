//! Nucleotides, and the DNA and RNA that they form.

use std::sync::OnceLock;

use mm_algo::neutralise;
use mm_core::{AtomId, AtomMap, AtomRef, BondOrder, Element, Locants, Molecule, Ring};

use crate::RecogniseError;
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

/// Each base with its name, its nucleoside as SMILES with the base
/// written first, and the names of the base atoms in the order written.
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
    /// Returns the base as SMILES, up to and including the nitrogen that
    /// is bonded to the sugar. The 1′ carbon of a sugar can be written
    /// after it.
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

    /// Returns the letter of the base, for example `A`.
    pub const fn letter(self) -> char {
        match self {
            Nucleobase::A => 'A',
            Nucleobase::C => 'C',
            Nucleobase::G => 'G',
            Nucleobase::T => 'T',
            Nucleobase::U => 'U',
        }
    }

    /// Returns the name in lowercase, for example `adenine`.
    pub const fn name(self) -> &'static str {
        TABLE[self as usize].1
    }

    /// Returns the base with the letter `letter`. The comparison ignores
    /// ASCII case.
    pub fn from_letter(letter: char) -> Option<Nucleobase> {
        let letter = letter.to_ascii_uppercase();
        Nucleobase::ALL.into_iter().find(|b| b.letter() == letter)
    }
}

/// The sugar of a nucleotide.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Sugar {
    /// The sugar has an oxygen on the 2′ carbon. It is the sugar of RNA.
    Ribose,
    /// The sugar has no oxygen on the 2′ carbon. It is the sugar of DNA.
    Deoxyribose,
}

/// One nucleotide found in a molecule: a sugar ring bonded to a base, with
/// or without a phosphate.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Nucleotide {
    pub sugar: Sugar,
    /// The 1′ carbon of the sugar, which is bonded to the base.
    pub anomeric: AtomId,
    /// The atoms of the base, including explicit hydrogens. The nitrogen
    /// bonded to the sugar is first, and the others follow in id order.
    pub base_atoms: Vec<AtomId>,
    /// The identity of the base, if it is one of the five.
    pub base: Option<Nucleobase>,
    /// The named atoms.
    pub(crate) names: Locants<NucleotideAtom>,
}

/// Gives the atoms by name. [`atom`](Unit::atom) returns the atom named
/// `C1'`, `P`, or the `N6` of adenine. It returns `None` if this
/// nucleotide has no such atom, or if the name is of a base atom and the
/// base is not one of the five.
///
/// The named phosphate is the phosphate on the 5′ oxygen. Its oxygens
/// that are bonded to no other heavy atom have the names `OP1` to `OP3`.
/// The double-bonded oxygen is `OP1`. The others follow in id order.
/// Hydrogens have no names.
impl Unit for Nucleotide {
    type Atom = NucleotideAtom;

    /// Returns the letter of the base, or `N` if it is not one of the
    /// five.
    fn letter(&self) -> char {
        self.base.map_or('N', Nucleobase::letter)
    }

    /// Returns every named atom: the phosphate atoms, then the sugar
    /// atoms, then the base atoms.
    fn names(&self) -> &Locants<NucleotideAtom> {
        &self.names
    }
}

/// A sequence of nucleotides joined 3′ to 5′ by phosphates, from the 5′
/// end to the 3′ end: a [`Chain`] of [`Nucleotide`]s.
pub type NucleicAcid = Chain<Nucleotide>;

impl Chain<Nucleotide> {
    /// Returns DNA if every sugar is deoxyribose, otherwise RNA.
    pub fn kind(&self) -> NucleicKind {
        if self.units.iter().all(|n| n.sugar == Sugar::Deoxyribose) {
            NucleicKind::Dna
        } else {
            NucleicKind::Rna
        }
    }

    /// Returns the bases 5′ to 3′. A base that is not one of the five is
    /// unknown and is written `N`.
    pub fn sequence(&self) -> NucleicSequence {
        NucleicSequence::new(self.kind(), self.units.iter().map(|n| n.base))
    }

    /// Returns the 5′ end: the 5′ carbon of the first nucleotide, with or
    /// without a group on its oxygen. Returns `None` for a cyclic chain,
    /// which has no ends, and for an empty chain.
    pub fn five_prime_end(&self) -> Option<AtomId> {
        self.start()?.atom(NucleotideAtom::C5Prime)
    }

    /// Returns the 3′ end: the 3′ carbon of the last nucleotide. Returns
    /// `None` for a cyclic chain and for an empty chain.
    pub fn three_prime_end(&self) -> Option<AtomId> {
        self.end()?.atom(NucleotideAtom::C3Prime)
    }
}

/// Returns every chain of nucleotides in `mol` joined by phosphates. A
/// nucleotide or nucleoside joined to no other is a chain of one.
///
/// A nucleotide is a five-membered ring of four carbons and an oxygen,
/// with single bonds only. One carbon next to the ring oxygen has a
/// nitrogen substituent (the base, on the 1′ carbon). The other has a
/// carbon substituent (the 5′ carbon, on the 4′ carbon). Two nucleotides
/// are joined if the oxygen on the 3′ carbon of one and the oxygen on the
/// 5′ carbon of the other are bonded to the same phosphorus.
///
/// The stereochemistry of the sugar is not compared, so arabinose is
/// reported as ribose. A base bonded through carbon, as in pseudouridine,
/// is not found.
///
/// # Errors
///
/// - Returns [`RecogniseError::UnknownHydrogens`] if the hydrogen count
///   of any atom is unknown ([`Molecule::check_hydrogens`]).
/// - Returns [`RecogniseError::Wildcard`] if `mol` has a wildcard atom.
pub fn nucleic_acids(mol: &Molecule) -> Result<Vec<NucleicAcid>, RecogniseError> {
    crate::check(mol)?;
    Ok(find_nucleic_acids(mol))
}

/// Implements [`nucleic_acids`] for a molecule whose hydrogen counts are
/// known.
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
                .find(|p| p.is(Element::Phosphorus))?;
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

/// The atoms that locate one nucleotide.
struct Placed {
    c1: AtomId,
    /// The nitrogen of the base, bonded to `c1`.
    n: AtomId,
    c2: AtomId,
    c3: AtomId,
    c4: AtomId,
    c5: AtomId,
    /// The ring oxygen.
    o4: AtomId,
    /// The oxygens on the 2′, 3′ and 5′ carbons.
    o2: Option<AtomId>,
    o3: Option<AtomId>,
    o5: Option<AtomId>,
    sugar: Sugar,
}

impl Placed {
    /// Returns the sugar atoms by name, from the 5′ end round to the 1′
    /// carbon.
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

/// Returns the named atoms of the phosphate on the 5′ oxygen of a unit:
/// the phosphorus, then its oxygens that are bonded to no other heavy
/// atom. The double-bonded oxygen is first and the others follow in id
/// order.
fn phosphate_names(mol: &Molecule, unit: &Placed) -> Vec<(NucleotideAtom, AtomId)> {
    use NucleotideAtom::*;
    let phosphorus = unit.o5.and_then(|o5| {
        mol.atom(o5)
            .heavy_neighbours()
            .find(|p| p.is(Element::Phosphorus))
    });
    let Some(phosphorus) = phosphorus else {
        return Vec::new();
    };
    let mut oxygens: Vec<(bool, AtomId)> = phosphorus
        .bonds()
        .filter(|(_, to)| to.is(Element::Oxygen) && to.heavy_neighbours().count() == 1)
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
    let is = |id: AtomId, element| mol.atom(id).is(element);
    let oxygens = atoms.iter().filter(|&&id| is(id, Element::Oxygen)).count();
    let carbons = atoms.iter().filter(|&&id| is(id, Element::Carbon)).count();
    if atoms.len() != 5 || !single || oxygens != 1 || carbons != 4 {
        return None;
    }
    let oxygen = atoms.iter().position(|&id| is(id, Element::Oxygen))?;
    let at = |step: usize| atoms[(oxygen + step) % 5];
    // Finds an atom of `element` that is bonded to `id` and not in the ring.
    let on = |id: AtomId, element: Element| -> Option<AtomRef<'_>> {
        mol.atom(id)
            .heavy_neighbours()
            .find(|to| to.is(element) && !ring.contains(to.id()))
    };

    // Try both directions round the ring from the oxygen. 1′ is the carbon
    // with the base, and 4′ is the carbon with the 5′ carbon.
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
                .find(|to| to.is(Element::Oxygen))
                .map(|o| o.id()),
            sugar: if o2.is_some() {
                Sugar::Ribose
            } else {
                Sugar::Deoxyribose
            },
        })
    })
}

/// Returns the atoms of the base: every atom reachable from its nitrogen
/// without passing back through the sugar.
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

/// Returns the table of the five bases. Each is cut from [`TABLE`] in the
/// same way as from any molecule.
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
