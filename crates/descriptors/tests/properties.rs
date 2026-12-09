//! Tests of the properties that every descriptor has. A descriptor does
//! not depend on the order of the atoms or on explicit hydrogen atoms. The
//! atom contributions sum to the totals.

use std::collections::HashMap;

use mm_core::{Hydrogens, Molecule, MoleculeBuilder};
use mm_descriptors::{Descriptors, PolarAtoms, QedWeights, Value};

const TABLE: &str = include_str!("data/descriptors_rdkit.tsv");

/// Returns the name and the parsed molecule of each row of the RDKit test
/// data.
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

/// Returns every descriptor of `d`, with its name, and also TPSA with
/// sulfur and phosphorus.
fn all(d: &Descriptors) -> Vec<(&'static str, f64)> {
    d.entries()
        .into_iter()
        .map(|entry| {
            let value = match entry.value {
                Value::Integer(n) => n as f64,
                Value::Real(x) => x,
                Value::Unknown => f64::NAN,
            };
            (entry.name, value)
        })
        .chain([("tpsa_s_and_p", d.tpsa(PolarAtoms::WithPhosphorusSulfur))])
        .collect()
}

/// Asserts that two lists of descriptors are equal within rounding error.
fn assert_same(name: &str, a: &[(&str, f64)], b: &[(&str, f64)]) {
    for (&(column, x), &(_, y)) in a.iter().zip(b) {
        let same = (x - y).abs() <= 1e-9 * x.abs().max(1.0) || (x.is_nan() && y.is_nan());
        assert!(same, "{name}: {column} is {x} and {y}");
    }
}

#[test]
fn descriptors_do_not_depend_on_the_atom_order() {
    for (name, molecule) in molecules() {
        // The canonical form has the atoms in another order, and can have
        // another Kekulé form.
        let canonical = molecule.canonical_form().unwrap().into_molecule();
        let d = Descriptors::new(&molecule).unwrap();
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
        // Hydrogen atoms on a charged atom and on an aromatic nitrogen.
        ("C[N+]([H])([H])[H]", "C[NH3+]"),
        ("[H][n+]1ccccc1", "[nH+]1ccccc1"),
        ("[H]n1cccc1", "[nH]1cccc1"),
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
fn lipinski_violations_count_the_broken_limits() {
    let cases = [
        // Aspirin breaks no limit.
        ("CC(=O)Oc1ccccc1C(=O)O", 0),
        // Hexadecane has a log P above 5.
        ("CCCCCCCCCCCCCCCC", 1),
        // Sucrose has 8 O-H donors and 11 oxygen atoms.
        (
            "OC[C@H]1O[C@@](CO)(O[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@@H](O)[C@@H]1O",
            2,
        ),
    ];
    for (smiles, expected) in cases {
        let molecule = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
        let d = Descriptors::new(&molecule).unwrap();
        assert_eq!(d.lipinski_violations(), expected, "{smiles}");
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
    assert_eq!(d.qed(QedWeights::Mean), None);
    assert_eq!(d.heavy_atoms(), 1);
}

/// Returns the SMILES and the RDKit values of each molecule of the test
/// data. The values are by column name.
fn rdkit_rows() -> Vec<(String, HashMap<&'static str, f64>)> {
    let mut lines = TABLE.lines().filter(|line| !line.starts_with('#'));
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let values = header
                .iter()
                .zip(&fields)
                .skip(2)
                .map(|(&column, text)| (column, text.parse().unwrap()))
                .collect();
            (fields[1].to_owned(), values)
        })
        .collect()
}

#[test]
fn lipinski_violations_agree_with_the_limits_of_the_rdkit_values() {
    let mut weight_only = 0;
    for (smiles, rdkit) in rdkit_rows() {
        let broken = [
            rdkit["molecular_weight"] > 500.0,
            rdkit["crippen_log_p"] > 5.0,
            rdkit["lipinski_donors"] > 5.0,
            rdkit["lipinski_acceptors"] > 10.0,
        ];
        let expected = broken.iter().filter(|&&limit| limit).count();
        let molecule = mm_parse::smiles::parse(&smiles).unwrap().into_molecule();
        let d = Descriptors::new(&molecule).unwrap();
        assert_eq!(d.lipinski_violations(), expected, "{smiles}");
        weight_only += usize::from(broken == [true, false, false, false]);
    }
    // The data has molecules that break only the limit on the weight.
    assert!(weight_only > 0);
}

#[test]
fn an_unknown_weight_is_not_a_lipinski_violation() {
    // The isotope has no known mass, and the chain has a log P above 5.
    let molecule = mm_parse::smiles::parse("[99C]CCCCCCCCCCCCCCCC")
        .unwrap()
        .into_molecule();
    let d = Descriptors::new(&molecule).unwrap();
    assert_eq!(d.molecular_weight(), None);
    assert!(d.crippen_log_p() > 5.0);
    assert_eq!(d.lipinski_violations(), 1);
}

#[test]
fn the_empty_molecule_has_zero_descriptors() {
    let empty = MoleculeBuilder::new().build(Hydrogens::AsStated).unwrap();
    let d = Descriptors::new(&empty).unwrap();
    for entry in d.entries() {
        match (entry.name, entry.value) {
            // QED maps each property to a desirability, so a molecule with
            // no atoms still has a value.
            ("qed", Value::Real(x)) => assert!((0.0..=1.0).contains(&x)),
            (_, Value::Integer(n)) => assert_eq!(n, 0, "{}", entry.name),
            (_, Value::Real(x)) => assert_eq!(x, 0.0, "{}", entry.name),
            (_, Value::Unknown) => panic!("{} is unknown", entry.name),
        }
    }
}
