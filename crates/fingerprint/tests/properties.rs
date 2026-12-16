//! Properties of the fingerprints that need no reference program: the
//! result does not depend on the order of the atoms in the SMILES string,
//! or on whether the hydrogens are atoms or counts.

use mm_core::{
    Atom, AtomId, CheckedMolecule, Element, Hydrogens, Molecule, MoleculeBuilder, Neighbour,
};
use mm_fingerprint::{CountFingerprint, Morgan, MorganOptions, Prepared};

const TABLE: &str = include_str!("data/morgan_rdkit.tsv");

/// Returns every seventh molecule of the table: 104 molecules.
fn molecules() -> impl Iterator<Item = (&'static str, CheckedMolecule)> {
    TABLE
        .lines()
        .filter(|line| !line.starts_with('#'))
        .step_by(7)
        .map(|line| {
            let mut fields = line.split('\t');
            let name = fields.next().unwrap();
            let smiles = fields.next().unwrap();
            (
                name,
                mm_parse::smiles::parse(smiles).unwrap().into_checked(),
            )
        })
}

/// A linear congruential generator, so that the test needs no dependency
/// and gives the same orders on each run.
struct Lcg(u64);

impl Lcg {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 33) % n as u64) as usize
    }

    /// Returns a random permutation of `0..n`.
    fn permutation(&mut self, n: usize) -> Vec<usize> {
        let mut order: Vec<usize> = (0..n).collect();
        (1..n).rev().for_each(|i| order.swap(i, self.below(i + 1)));
        order
    }
}

/// Returns `molecule` with its atoms and bonds in a random order, with the
/// stereo kept.
fn shuffled(molecule: &Molecule, random: &mut Lcg) -> Molecule {
    let position = random.permutation(molecule.len());
    let mut source = vec![0; molecule.len()];
    position
        .iter()
        .enumerate()
        .for_each(|(old, &new)| source[new] = old);
    let atoms: Vec<_> = molecule.atoms().collect();
    let mut b = MoleculeBuilder::new();
    let new: Vec<AtomId> = source.iter().map(|&old| b.add_atom(*atoms[old])).collect();
    let id = |old: AtomId| new[position[old.index()]];
    let bonds: Vec<_> = molecule.bonds().collect();
    random.permutation(bonds.len()).into_iter().for_each(|i| {
        let (x, y) = bonds[i].atoms();
        b.add_bond(id(x), id(y), bonds[i].order()).unwrap();
    });
    molecule.stereocentres().iter().for_each(|centre| {
        let neighbours = centre.neighbours().map(|n| match n {
            Neighbour::Atom(a) => Neighbour::Atom(id(a)),
            other => other,
        });
        b.set_tetrahedral(id(centre.centre()), neighbours, centre.winding())
            .unwrap();
    });
    molecule.bonds().for_each(|bond| {
        if let Some(stereo) = bond.stereo() {
            let (x, y) = bond.atoms();
            let (beside_x, beside_y) = stereo.references();
            b.set_bond_stereo(
                (id(x), id(beside_x)),
                (id(y), id(beside_y)),
                stereo.geometry(),
            )
            .unwrap();
        }
    });
    b.build(Hydrogens::AsStated).unwrap()
}

/// Returns `molecule` with each implicit hydrogen as a hydrogen atom, and
/// with no stereo.
fn with_hydrogen_atoms(molecule: &Molecule) -> CheckedMolecule {
    let mut b = MoleculeBuilder::new();
    let new: Vec<AtomId> = molecule
        .atoms()
        .map(|atom| {
            b.add_atom(Atom {
                hydrogens: Some(0),
                ..*atom
            })
        })
        .collect();
    molecule.bonds().for_each(|bond| {
        let (x, y) = bond.atoms();
        b.add_bond(new[x.index()], new[y.index()], bond.order())
            .unwrap();
    });
    molecule.atoms().for_each(|atom| {
        (0..atom.hydrogens.unwrap()).for_each(|_| {
            let hydrogen = b.add_atom(Atom {
                hydrogens: Some(0),
                ..Atom::from(Element::Hydrogen)
            });
            b.add_bond(new[atom.id().index()], hydrogen, mm_core::BondOrder::Single)
                .unwrap();
        });
    });
    b.build_checked(Hydrogens::AsStated).unwrap()
}

fn counts(morgan: &Morgan, molecule: &CheckedMolecule) -> CountFingerprint {
    morgan.sparse_counts(&Prepared::new(molecule))
}

#[test]
fn the_order_of_the_atoms_does_not_change_the_counts() {
    let plain = Morgan::new(MorganOptions::default()).unwrap();
    let chiral = Morgan::new(MorganOptions {
        chirality: true,
        ..MorganOptions::ecfp4()
    })
    .unwrap();
    let mut random = Lcg(20_261_214);
    for (name, molecule) in molecules() {
        for _ in 0..10 {
            let smiles = mm_parse::smiles::write(&shuffled(&molecule, &mut random));
            let copy = mm_parse::smiles::parse(&smiles).unwrap().into_checked();
            for morgan in [&plain, &chiral] {
                assert_eq!(
                    counts(morgan, &copy),
                    counts(morgan, &molecule),
                    "{name} as {smiles}"
                );
            }
        }
    }
}

#[test]
fn hydrogen_atoms_give_the_counts_of_hydrogen_counts() {
    let morgan = Morgan::new(MorganOptions::default()).unwrap();
    for (name, molecule) in molecules() {
        assert_eq!(
            counts(&morgan, &with_hydrogen_atoms(&molecule)),
            counts(&morgan, &molecule),
            "{name}"
        );
    }
}

#[test]
fn the_bit_information_names_the_atoms_of_the_caller() {
    // Water with hydrogen atoms: the oxygen is atom 1 of the caller and
    // atom 0 of the prepared molecule.
    let water = mm_parse::smiles::parse("[H]O[H]").unwrap().into_checked();
    let prepared = Prepared::new(&water);
    let (_, info) = Morgan::new(MorganOptions::default())
        .unwrap()
        .explain(&prepared);
    let centres: Vec<_> = info
        .iter()
        .flat_map(|(_, environments)| environments.to_vec())
        .map(|environment| match environment {
            mm_fingerprint::Environment::Morgan { centre, .. } => centre.index(),
            other => panic!("{other:?}"),
        })
        .collect();
    assert_eq!(centres, [1]);
}
