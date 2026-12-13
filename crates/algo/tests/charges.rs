//! `partial_charges`, against RDKit.

use mm_algo::partial_charges;
use mm_core::{BondOrder, Element, Hydrogens, MoleculeBuilder};
use mm_parse::smiles;

/// The charge on each atom as RDKit 2026.09.3 gives it, from
///
/// ```python
/// m = Chem.MolFromSmiles(smiles)
/// AllChem.ComputeGasteigerCharges(m)
/// [a.GetDoubleProp("_GasteigerCharge") for a in m.GetAtoms()]
/// ```
///
/// which keeps the atoms in the order written.
const RDKIT: &[(&str, &[f64])] = &[
    ("C", &[-0.0776]),
    ("CC", &[-0.0683, -0.0683]),
    ("C=C", &[-0.1063, -0.1063]),
    ("C#C", &[-0.1235, -0.1235]),
    ("c1ccccc1", &[-0.0623; 6]),
    // Halides.
    ("CF", &[0.0785, -0.2547]),
    ("FC(F)F", &[-0.1742, 0.3786, -0.1742, -0.1742]),
    ("CCl", &[0.0108, -0.1304]),
    ("CBr", &[-0.0085, -0.0966]),
    ("CI", &[-0.0121, -0.0901]),
    // Oxygen.
    ("CO", &[0.0319, -0.3996]),
    ("CCO", &[-0.0418, 0.0402, -0.3967]),
    ("CC(C)(C)O", &[-0.0366, 0.0563, -0.0366, -0.0366, -0.3908]),
    ("CC=O", &[-0.0087, 0.1164, -0.3037]),
    ("CC(C)=O", &[-0.0060, 0.1263, -0.0060, -0.3003]),
    ("CC(=O)O", &[0.0338, 0.2997, -0.2528, -0.4814]),
    ("CC(=O)OC", &[0.0339, 0.3018, -0.2526, -0.4692, 0.0806]),
    (
        "Oc1ccccc1",
        &[-0.5080, 0.1151, -0.0202, -0.0586, -0.0620, -0.0586, -0.0202],
    ),
    ("c1ccoc1", &[-0.0239, -0.0239, 0.0902, -0.4726, 0.0902]),
    // Nitrogen.
    ("CN", &[-0.0195, -0.3333]),
    ("CC#N", &[0.0236, 0.0587, -0.1987]),
    ("CC(N)=O", &[0.0146, 0.2138, -0.3699, -0.2757]),
    (
        "c1ccncc1",
        &[-0.0592, -0.0438, 0.0267, -0.2647, 0.0267, -0.0438],
    ),
    ("c1cc[nH]c1", &[-0.0447, -0.0447, 0.0005, -0.3676, 0.0005]),
    // Sulfur, phosphorus, silicon and boron.
    ("CS", &[-0.0215, -0.1828]),
    ("CSC", &[-0.0187, -0.1689, -0.0187]),
    ("C=S", &[-0.0351, -0.0973]),
    ("c1ccsc1", &[-0.0515, -0.0515, -0.0093, -0.1525, -0.0093]),
    ("CS(C)=O", &[0.0116, 0.0148, 0.0116, -0.2602]),
    ("CS(C)(=O)=O", &[0.0385, 0.1441, 0.0385, -0.2294, -0.2294]),
    ("CS(=O)(=O)N", &[0.0528, 0.2057, -0.2130, -0.2130, -0.2290]),
    (
        "FS(=O)(=O)c1ccccc1",
        &[
            -0.1002, 0.3316, -0.1893, -0.1893, 0.0985, -0.0408, -0.0609, -0.0622, -0.0609, -0.0408,
        ],
    ),
    ("CP(C)C", &[-0.0449, -0.1163, -0.0449, -0.0449]),
    (
        "COP(=O)(O)O",
        &[0.0475, -0.2905, 0.4688, -0.2283, -0.3026, -0.3026],
    ),
    (
        "C[Si](C)(C)C",
        &[-0.0697, 0.0411, -0.0697, -0.0697, -0.0697],
    ),
    ("CB(C)C", &[-0.0865, 0.1297, -0.0865, -0.0865]),
    // Ions. The formal charge is the start value of the atom's charge.
    ("C[NH3+]", &[0.0634, -0.3600]),
    ("C[N+](C)(C)C", &[0.0675, -0.3334, 0.0675, 0.0675, 0.0675]),
    (
        "[O-]c1ccccc1",
        &[
            -0.8724, -0.1091, -0.0702, -0.0629, -0.0623, -0.0629, -0.0702,
        ],
    ),
    ("C[S+](C)[O-]", &[0.0946, -0.0601, 0.0946, -0.6168]),
    (
        "CS(=O)(=O)[O-]",
        &[0.0268, 0.0916, -0.2428, -0.2428, -0.7482],
    ),
    (
        "COP(=O)([O-])[O-]",
        &[0.0407, -0.3542, 0.0592, -0.3261, -0.7899, -0.7899],
    ),
    // The oxygens of a carboxylate share its charge. A nitro group gives
    // the same charges in both of its forms.
    ("CC(=O)[O-]", &[-0.0250, 0.0383, -0.5505, -0.5505]),
    ("C[N+](=O)[O-]", &[0.1940, 0.0163, -0.2648, -0.2648]),
    ("CN(=O)=O", &[0.1940, 0.0163, -0.2648, -0.2648]),
    ("NCC(=O)O", &[-0.3210, 0.0918, 0.3168, -0.2509, -0.4803]),
    (
        "[NH3+]CC(=O)[O-]",
        &[-0.3528, 0.1143, 0.0957, -0.5441, -0.5441],
    ),
    // Caffeine and aspirin.
    (
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        &[
            0.0130, -0.3279, 0.0975, -0.2184, 0.1674, 0.1518, 0.2817, -0.2667, -0.2615, 0.0195,
            0.3317, -0.2475, -0.2792, 0.0179,
        ],
    ),
    (
        "CC(=O)Oc1ccccc1C(=O)O",
        &[
            0.0344, 0.3075, -0.2522, -0.4258, 0.1449, -0.0183, -0.0585, -0.0611, -0.0439, 0.1022,
            0.3390, -0.2462, -0.4775,
        ],
    ),
];

fn charges(input: &str) -> Vec<f64> {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    partial_charges(&mol).unwrap().into_values()
}

#[test]
fn charges_agree_with_rdkit() {
    for &(input, expected) in RDKIT {
        let found = charges(input);
        assert_eq!(found.len(), expected.len(), "{input}");
        for (i, (found, expected)) in found.iter().zip(expected).enumerate() {
            assert!(
                (found - expected).abs() < 6e-5,
                "{input}, atom {}: {found:+.4}, RDKit {expected:+.4}",
                i + 1
            );
        }
    }
}

#[test]
fn hydrogens_as_atoms_or_as_a_count() {
    // Methanol with explicit hydrogens: three on the carbon, then one on
    // the oxygen.
    let counted = charges("CO");
    let written = charges("[H]C([H])([H])O[H]");
    assert!((written[1] - counted[0]).abs() < 1e-12);
    assert!((written[4] - counted[1]).abs() < 1e-12);
    // When all atoms are explicit, the charges sum to the total charge.
    assert!(written.iter().sum::<f64>().abs() < 1e-12);
    let ammonium = charges("[H][N+]([H])([H])[H]");
    assert!((ammonium.iter().sum::<f64>() - 1.0).abs() < 1e-12);
}

#[test]
fn an_element_with_no_parameters_keeps_its_charge() {
    assert_eq!(charges("[Na+].[Cl-]"), [1.0, -1.0]);
    // It also takes no charge from its neighbours.
    let found = charges("C[Zn]C");
    assert_eq!(found[1], 0.0);
    assert!((found[0] - charges("C")[0]).abs() < 0.02);
}

#[test]
fn an_unknown_hydrogen_count_is_an_error() {
    let mut b = MoleculeBuilder::new();
    let carbon = b.add_atom(Element::Carbon);
    let oxygen = b.add_atom(Element::Oxygen);
    b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    let skeleton = b.build(Hydrogens::AsStated).unwrap();
    let unknown = partial_charges(&skeleton).unwrap_err();
    assert_eq!(unknown.atoms(), [carbon, oxygen]);
}
