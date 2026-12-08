//! Properties that every descriptor has: it does not depend on the order
//! of the atoms or on explicit hydrogen atoms, and the atom contributions
//! sum to the totals.

use mm_core::{AtomId, Hydrogens, Molecule, MoleculeBuilder, Neighbour};
use mm_descriptors::{Descriptors, PolarAtoms};

const TABLE: &str = include_str!("data/descriptors_rdkit.tsv");

/// Returns the name and SMILES of each molecule of the RDKit test data.
fn molecules() -> impl Iterator<Item = (&'static str, Molecule)> {
    TABLE
        .lines()
        .filter(|line| !line.starts_with('#'))
        .skip(1)
        .map(|line| {
            let mut fields = line.split('\t');
            let name = fields.next().unwrap();
            let smiles = fields.next().unwrap();
            (
                name,
                mm_parse::smiles::parse(smiles).unwrap().into_molecule(),
            )
        })
}

/// Returns every descriptor of `d`, with its name.
fn all(d: &Descriptors) -> Vec<(&'static str, f64)> {
    let n = |x: usize| x as f64;
    vec![
        ("molecular_weight", d.molecular_weight().unwrap_or(f64::NAN)),
        ("exact_mass", d.exact_mass().unwrap_or(f64::NAN)),
        ("heavy_atoms", n(d.heavy_atoms())),
        ("formal_charge", f64::from(d.formal_charge())),
        ("hbond_donors", n(d.hbond_donors())),
        ("hbond_acceptors", n(d.hbond_acceptors())),
        ("lipinski_donors", n(d.lipinski_donors())),
        ("lipinski_acceptors", n(d.lipinski_acceptors())),
        ("rotatable_bonds", n(d.rotatable_bonds())),
        ("tpsa", d.tpsa(PolarAtoms::NitrogenOxygen)),
        ("tpsa_s_and_p", d.tpsa(PolarAtoms::WithPhosphorusSulfur)),
        ("crippen_log_p", d.crippen_log_p()),
        ("crippen_mr", d.crippen_mr()),
        ("fraction_sp3", d.fraction_sp3()),
        ("rings", n(d.rings())),
        ("aromatic_rings", n(d.aromatic_rings())),
        ("aromatic_heterocycles", n(d.aromatic_heterocycles())),
        ("aromatic_carbocycles", n(d.aromatic_carbocycles())),
        ("aliphatic_rings", n(d.aliphatic_rings())),
        ("aliphatic_heterocycles", n(d.aliphatic_heterocycles())),
        ("aliphatic_carbocycles", n(d.aliphatic_carbocycles())),
        ("saturated_rings", n(d.saturated_rings())),
        ("saturated_heterocycles", n(d.saturated_heterocycles())),
        ("saturated_carbocycles", n(d.saturated_carbocycles())),
        ("heterocycles", n(d.heterocycles())),
        ("heteroatoms", n(d.heteroatoms())),
    ]
}

/// Asserts that two lists of descriptors are equal, to rounding.
fn assert_same(name: &str, a: &[(&str, f64)], b: &[(&str, f64)]) {
    for (&(column, x), &(_, y)) in a.iter().zip(b) {
        let same = (x - y).abs() <= 1e-9 * x.abs().max(1.0) || (x.is_nan() && y.is_nan());
        assert!(same, "{name}: {column} is {x} and {y}");
    }
}

/// The same molecule with its atoms in the reverse order.
fn reversed(mol: &Molecule) -> Molecule {
    let n = mol.len();
    let mut b = MoleculeBuilder::new();
    // The atoms are added last first, so `added[k]` is the copy of atom
    // `n - 1 - k`.
    let atoms: Vec<_> = mol.atoms().collect();
    let added: Vec<AtomId> = atoms.iter().rev().map(|atom| b.add_atom(**atom)).collect();
    let id = |old: AtomId| added[n - 1 - old.index()];
    for bond in mol.bonds() {
        let (x, y) = bond.atoms();
        b.add_bond(id(x), id(y), bond.order()).unwrap();
    }
    for centre in mol.stereocentres() {
        let neighbours = centre.neighbours().map(|n| match n {
            Neighbour::Atom(a) => Neighbour::Atom(id(a)),
            other => other,
        });
        b.set_tetrahedral(id(centre.centre()), neighbours, centre.winding())
            .unwrap();
    }
    for bond in mol.bonds() {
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
    }
    b.build(Hydrogens::AsStated).unwrap()
}

#[test]
fn descriptors_do_not_depend_on_the_atom_order() {
    for (name, molecule) in molecules() {
        let d = Descriptors::new(&molecule).unwrap();
        let r = Descriptors::new(&reversed(&molecule)).unwrap();
        assert_same(name, &all(&d), &all(&r));
        let canonical = molecule.canonical_form().unwrap().into_molecule();
        let c = Descriptors::new(&canonical).unwrap();
        assert_same(name, &all(&d), &all(&c));
    }
}

#[test]
fn explicit_hydrogen_atoms_give_the_same_descriptors() {
    let pairs = [
        ("[H]OC([H])([H])[H]", "CO"),
        ("[H]c1c([H])c([H])c([H])c([H])c1[H]", "c1ccccc1"),
        ("N[C@]([H])(C)C(=O)O", "N[C@@H](C)C(=O)O"),
        ("[H]N([H])C(=O)C", "NC(=O)C"),
    ];
    for (explicit, implicit) in pairs {
        let a = mm_parse::smiles::parse(explicit).unwrap().into_molecule();
        let b = mm_parse::smiles::parse(implicit).unwrap().into_molecule();
        let (a, b) = (Descriptors::new(&a).unwrap(), Descriptors::new(&b).unwrap());
        assert_same(explicit, &all(&a), &all(&b));
    }
}

#[test]
fn atom_contributions_sum_to_the_totals() {
    for (name, molecule) in molecules() {
        let d = Descriptors::new(&molecule).unwrap();
        let crippen = d.crippen_contributions();
        assert_eq!(crippen.len(), molecule.len(), "{name}");
        let log_p: f64 = crippen.values().iter().map(|c| c.log_p).sum();
        let mr: f64 = crippen.values().iter().map(|c| c.mr).sum();
        assert!((log_p - d.crippen_log_p()).abs() < 1e-9, "{name}");
        assert!((mr - d.crippen_mr()).abs() < 1e-9, "{name}");
        for polar in [PolarAtoms::NitrogenOxygen, PolarAtoms::WithPhosphorusSulfur] {
            let tpsa = d.tpsa_contributions(polar);
            assert_eq!(tpsa.len(), molecule.len(), "{name}");
            let sum: f64 = tpsa.values().iter().sum();
            assert!((sum - d.tpsa(polar)).abs() < 1e-9, "{name}");
        }
    }
}

#[test]
fn a_plain_hydrogen_atom_contributes_nothing_itself() {
    let methanol = mm_parse::smiles::parse("[H]OC([H])([H])[H]")
        .unwrap()
        .into_molecule();
    let d = Descriptors::new(&methanol).unwrap();
    let contributions = d.crippen_contributions();
    for atom in methanol.atoms() {
        let c = contributions[atom.id()];
        if atom.is_plain_hydrogen() {
            assert_eq!((c.log_p, c.mr), (0.0, 0.0));
        } else {
            assert_ne!(c.mr, 0.0);
        }
    }
}

#[test]
fn an_unknown_hydrogen_count_is_an_error() {
    let mut b = MoleculeBuilder::new();
    b.add_atom(mm_core::Element::Carbon);
    let carbon = b.build(Hydrogens::AsStated).unwrap();
    assert!(Descriptors::new(&carbon).is_err());
}

#[test]
fn an_isotope_with_no_known_mass_has_no_mass() {
    let molecule = mm_parse::smiles::parse("[99C]").unwrap().into_molecule();
    let d = Descriptors::new(&molecule).unwrap();
    assert_eq!(d.molecular_weight(), None);
    assert_eq!(d.exact_mass(), None);
    assert_eq!(d.heavy_atoms(), 1);
}
