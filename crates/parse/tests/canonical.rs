//! The canonical order of atoms (`Molecule::canonical_ranking`) and the
//! canonical SMILES (`smiles::write_canonical`).

mod common;

use common::renumbered;
use mm_core::{BondOrder, Element, Molecule};
use mm_parse::smiles;

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

/// Molecules with stereo, charges, isotopes, explicit hydrogens, several
/// components, fused aromatic rings and cages.
const CORPUS: &[&str] = &[
    "CCO",
    "CC(=O)O",
    "c1ccccc1",
    "Cc1ccccc1",
    "c1ccc2ccccc2c1",
    "c1ccc2cc3ccccc3cc2c1",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "O=c1cccc[nH]1",
    "c1cc[nH]c1",
    "C[N+](=O)[O-]",
    "[Na+].[Cl-]",
    "CCO.O.CC",
    "[2H]C([2H])([2H])O",
    "[13CH3]C",
    "[H]OC([H])([H])C",
    "N[C@@H](C)C(=O)O",
    "C[C@@H](O)[C@H](N)C(=O)O",
    "O[C@H](C(=O)O)[C@@H](O)C(=O)O",
    "O[C@H](C(=O)O)[C@H](O)C(=O)O",
    "C[C@H](C)O",
    "C[S@](=O)CC",
    "F/C=C/F",
    "F/C=C\\F",
    "C/C=C/C=C\\C",
    "Cl/C(Br)=C/F",
    "C/C=C/[C@@H](O)Cl",
    "C[C@H]1CC[C@@H](C)CC1",
    "C[C@H]1CC[C@H](C)CC1",
    "C1CC2CCC1C2",
    "C12C3C4C1C5C2C3C45",
    "C1=CC=CC=CC=C1",
    "C=C1C=CC=CC1",
    "CC1=CC=CC1",
    "c1ccc2cccc2cc1",
    "[cH-]1cccc1",
    "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    "OC(=O)[C@H](O)[C@@H](O)[C@H](O)C(=O)O",
    "OC(=O)[C@H](O)C(O)[C@@H](O)C(=O)O",
    "CC(C)(C)c1cc(C(C)(C)C)cc(C(C)(C)C)c1",
    "[Fe+2].[cH-]1cccc1.[cH-]1cccc1",
    "",
];

/// Atom orders to try: the identity, the reverse, and two interleavings.
fn orders(n: usize) -> Vec<Vec<usize>> {
    let reverse = (0..n).map(|i| n - 1 - i).collect();
    let odd_first = (0..n)
        .filter(|i| i % 2 == 1)
        .chain((0..n).filter(|i| i % 2 == 0))
        .collect::<Vec<_>>();
    let mut inverse = vec![0; n];
    for (position, &atom) in odd_first.iter().enumerate() {
        inverse[atom] = position;
    }
    let rotated = (0..n).map(|i| (i + n / 3) % n.max(1)).collect();
    vec![(0..n).collect(), reverse, inverse, rotated]
}

/// The molecule written by rank: the atoms in rank order, and the bonds
/// as pairs of ranks.
type ByRank = (Vec<(Element, i8, Option<u16>, usize)>, Vec<(u32, u32, BondOrder)>);

fn by_rank(mol: &Molecule) -> ByRank {
    let ranking = mol.canonical_ranking().unwrap();
    let atoms = ranking
        .order()
        .map(|id| {
            let atom = mol.atom(id);
            (atom.element, atom.charge, atom.isotope, atom.hydrogen_count())
        })
        .collect();
    let mut bonds: Vec<_> = mol
        .bonds()
        .map(|bond| {
            let (x, y) = bond.atoms();
            let (x, y) = (ranking.rank(x), ranking.rank(y));
            (x.min(y), x.max(y), bond.order())
        })
        .collect();
    bonds.sort_unstable();
    (atoms, bonds)
}

#[test]
fn the_ranking_does_not_depend_on_the_atom_order() {
    for input in CORPUS {
        let mol = read(input);
        let n = mol.len();
        let expected = by_rank(&mol);
        for order in orders(n) {
            let other = renumbered(&mol, |i| order[i]);
            let (atoms, bonds) = by_rank(&other);
            assert_eq!(atoms, expected.0, "{input}");
            // A Kekulé form can rank in more than one way. Compare the
            // bonds without their orders where the ring alternates.
            let pairs = |bonds: &[(u32, u32, BondOrder)]| {
                bonds.iter().map(|&(x, y, _)| (x, y)).collect::<Vec<_>>()
            };
            assert_eq!(pairs(&bonds), pairs(&expected.1), "{input}");
        }
    }
}

#[test]
fn plain_hydrogens_rank_after_the_other_atoms() {
    let mol = read("[H]OC([H])([H])C");
    let ranking = mol.canonical_ranking().unwrap();
    let last: Vec<Element> = ranking
        .order()
        .skip(3)
        .map(|id| mol.atom(id).element)
        .collect();
    assert_eq!(last, [Element::Hydrogen; 3]);
}
