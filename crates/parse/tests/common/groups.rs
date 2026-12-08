//! Groups of SMILES for the tests of molecule identity. In a `SAME` group,
//! each string is the same molecule as every other. In a `DIFFERENT`
//! group, no string is the same molecule as another.
//!
//! `same_molecule.rs` tests `Molecule::is_same_molecule` with them, and
//! `canonical.rs` tests the canonical SMILES with them.

/// The order of the atoms does not matter.
pub const ORDER_SAME: &[&[&str]] = &[
    &["CCO", "OCC", "C(O)C", "C(C)O"],
    &["CC(=O)O", "OC(C)=O", "O=C(O)C"],
    &["CC(C)CC", "CCC(C)C", "C(C)(C)CC"],
    &["C1CC2CCC1C2", "C1CC2CC1CC2", "C12CCC(C1)CC2"],
    &["C12C3C4C1C5C2C3C45", "C12C3C4C5C3C1C5C24"],
    &["[Na+].[Cl-]", "[Cl-].[Na+]"],
    &["CCO.O.CC", "CC.OCC.O", "O.CC.C(C)O"],
    &[
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        "CN1C=NC2=C1C(=O)N(C)C(=O)N2C",
        "O=c1n(C)c(=O)c2n(C)cnc2n1C",
        "c1nc2n(C)c(=O)n(C)c(=O)c2n1C",
    ],
    &["", ""],
];

pub const DIFFERENT: &[&[&str]] = &[
    // Isomers: the same atoms with different bonds.
    &["CCCO", "CC(O)C", "COCC"],
    &["CCCC", "CC(C)C", "C1CCC1", "CC=CC", "C=CCC"],
    &["Cc1ccccc1C", "Cc1cccc(C)c1", "Cc1ccc(C)cc1"],
    &["C1=CC=CCC1", "C1=CCC=CC1"],
    &["C=CC=C", "CC#CC", "C=C=CC"],
    // Different charge, isotope and hydrogens.
    &["N", "[NH4+]", "[NH2-]", "[NH2]", "[15NH3]"],
    &["O", "[2H]O[2H]", "[2H]O"],
    // A different number of the same component.
    &["O", "O.O", "O.O.O"],
    &["", "C"],
];

/// Atoms that are alike in themselves and in their neighbours, in
/// molecules that are still different.
pub const ALIKE_DIFFERENT: &[&[&str]] = &[
    // Each has 8 CH2, each next to a CH2 and to a CH2 or a CH. Each has
    // 2 CH, next to each other and to two CH2. Only the rings differ.
    &["C1CCC2CCCCC2C1", "C1CCC(C1)C1CCCC1"],
    // Two six-membered rings, or a three- and a nine-membered ring. All
    // atoms are CH2.
    &["C1CCCCC1.C1CCCCC1", "C1CC1.C1CCCCCCCC1"],
];

pub const KEKULE_SAME: &[&[&str]] = &[
    &["c1ccccc1", "C1=CC=CC=C1", "C=1C=CC=CC=1"],
    &["Cc1ccccc1", "c1ccccc1C", "CC1=CC=CC=C1", "CC=1C=CC=CC=1"],
    // With and without the double bond between the methyls.
    &["CC1=C(C)C=CC=C1", "CC1=CC=CC=C1C", "Cc1ccccc1C"],
    &[
        "c1ccc2ccccc2c1",
        "C1=CC=C2C=CC=CC2=C1",
        "C1=CC2=CC=CC=C2C=C1",
    ],
    &["c1ccc2cccc2cc1", "C1=CC=C2C=CC=C2C=C1"],
    &["Oc1ccccn1", "OC1=NC=CC=C1", "OC=1N=CC=CC=1"],
    &["c1cc[nH]c1", "C1=CNC=C1", "N1C=CC=C1"],
    // Charged rings.
    &["[cH-]1cccc1", "c1cc[cH-]c1", "[CH-]1C=CC=C1"],
    &["c1cc[n+]([O-])cc1", "[O-][n+]1ccccc1", "[O-][N+]1=CC=CC=C1"],
];

pub const FIXED_DOUBLES_SAME: &[&[&str]] = &[&["CC1=CC=CC1", "C1C(C)=CC=C1"]];

/// Double bonds that are not in rings of alternating bonds.
pub const FIXED_DOUBLES_DIFFERENT: &[&[&str]] = &[
    &["C=CC=C", "CC=CC", "C=CCC"],
    &["C=CC=CC", "CC=C=CC", "C=CCC=C"],
    &["C1=CC=CC1", "C1=CCC=C1C", "CC1=CC=CC1"],
    // 2-pyridone and its tautomer 2-hydroxypyridine.
    &["O=c1cccc[nH]1", "Oc1ccccn1"],
    // An exocyclic double bond fixes the double bonds of the ring.
    &["C=C1C=CCC=C1", "C=C1C=CC=CC1", "Cc1ccccc1"],
    // A nitro group drawn with charges and without.
    &["C[N+](=O)[O-]", "CN(=O)=O"],
];

pub const HYDROGENS_SAME: &[&[&str]] = &[
    &["O", "[H]O[H]", "[OH2]", "[H]O", "O[H]"],
    &["C", "[H]C([H])([H])[H]", "[CH4]", "[H][CH3]"],
    &["CCO", "[H]OC([H])([H])C", "C(O[H])C"],
    &["[NH4+]", "[H][N+]([H])([H])[H]"],
];

/// Hydrogens that stay as atoms.
pub const HYDROGENS_DIFFERENT: &[&[&str]] = &[
    &["[H][H]", "[H]", "[H+]", "[2H][2H]", "[H-]"],
    &["O", "[2H]O", "[OH-]", "[O]"],
];

/// L-alanine.
const L_ALANINE: &[&str] = &[
    "N[C@@H](C)C(=O)O",
    "C[C@H](N)C(=O)O",
    "[C@H](N)(C)C(=O)O",
    "OC(=O)[C@@H](N)C",
    "N[C@@]([H])(C)C(=O)O",
    "[H][C@](N)(C)C(=O)O",
];

/// D-alanine, the mirror image of L-alanine.
const D_ALANINE: &[&str] = &["N[C@H](C)C(=O)O", "C[C@@H](N)C(=O)O", "N[C@]([H])(C)C(=O)O"];

pub const CENTRES_SAME: &[&[&str]] = &[
    L_ALANINE,
    D_ALANINE,
    &["C[S@](=O)CC", "CC[S@@](=O)C", "O=[S@@](C)CC"],
    &["C[C@H]1CCCCO1", "O1CCCC[C@@H]1C"],
    // L-threonine.
    &["C[C@@H](O)[C@H](N)C(=O)O", "OC(=O)[C@@H](N)[C@H](O)C"],
    // Meso tartaric acid is its own mirror image.
    &[
        "O[C@H](C(=O)O)[C@@H](O)C(=O)O",
        "O[C@@H](C(=O)O)[C@H](O)C(=O)O",
    ],
    // A centre with two equivalent neighbours matches both configurations.
    &["C[C@H](C)O", "C[C@@H](C)O", "O[C@H](C)C"],
    // Two hydrogens, one of them an atom. The stereo is not stated.
    &["N[C@H]([H])C", "N[C@@H]([H])C", "NCC"],
];

pub const CENTRES_DIFFERENT: &[&[&str]] = &[
    &["N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O", "NC(C)C(=O)O"],
    &[
        "N[C@@]([H])(C)C(=O)O",
        "N[C@]([H])(C)C(=O)O",
        "NC([H])(C)C(=O)O",
    ],
    &["C[S@](=O)CC", "C[S@@](=O)CC", "CS(=O)CC"],
    // L-threonine has two centres, so there are four stereoisomers.
    &[
        "C[C@@H](O)[C@H](N)C(=O)O",
        "C[C@H](O)[C@H](N)C(=O)O",
        "C[C@@H](O)[C@@H](N)C(=O)O",
        "C[C@H](O)[C@@H](N)C(=O)O",
        "C[C@@H](O)C(N)C(=O)O",
        "CC(O)C(N)C(=O)O",
    ],
    // The two enantiomers of tartaric acid and the meso form.
    &[
        "O[C@H](C(=O)O)[C@H](O)C(=O)O",
        "O[C@@H](C(=O)O)[C@@H](O)C(=O)O",
        "O[C@H](C(=O)O)[C@@H](O)C(=O)O",
    ],
    // A stated centre is still different from an unstated one.
    &["C[C@H](C)O", "CC(C)O"],
];

pub const GEOMETRY_SAME: &[&[&str]] = &[
    &["F/C=C/F", "F\\C=C\\F", "C(\\F)=C/F", "F/C=C/1.F1"],
    &["F/C=C\\F", "F\\C=C/F", "C(/F)=C/F"],
    // Either neighbour at an end can give the geometry.
    &["Cl/C(Br)=C/F", "Br\\C(Cl)=C/F", "F/C=C(Br)/Cl"],
    // A hydrogen atom can give the geometry.
    &["F/C=C/F", "[H]\\C(F)=C/F", "[H]/C(F)=C(/[H])F"],
    &["F/C=C\\F", "[H]/C(F)=C/F"],
    // If one end has only hydrogens, the geometry is not stated.
    &["[H]/C([H])=C/F", "C=CF"],
    &["F/C=C/C=C\\Cl", "Cl\\C=C/C=C/F"],
    &["c1ccccc1/C=C/c1ccccc1", "C(=C/C1=CC=CC=C1)\\c1ccccc1"],
    &["C/C=C/[C@@H](O)Cl", "Cl[C@H](O)/C=C/C"],
];

pub const GEOMETRY_DIFFERENT: &[&[&str]] = &[
    &["F/C=C/F", "F/C=C\\F", "FC=CF"],
    &["Cl/C(Br)=C/F", "Cl/C(Br)=C\\F"],
    &[
        "F/C=C/C=C/Cl",
        "F/C=C/C=C\\Cl",
        "F/C=C\\C=C\\Cl",
        "F/C=C\\C=C/Cl",
        "F/C=C/C=CCl",
    ],
    &["c1ccccc1/C=C/c1ccccc1", "c1ccccc1/C=C\\c1ccccc1"],
    &[
        "C/C=C/[C@@H](O)Cl",
        "C/C=C\\[C@@H](O)Cl",
        "C/C=C/[C@H](O)Cl",
    ],
];

/// Every group of strings that are the same molecule.
pub const ALL_SAME: &[&[&[&str]]] = &[
    ORDER_SAME,
    KEKULE_SAME,
    FIXED_DOUBLES_SAME,
    HYDROGENS_SAME,
    CENTRES_SAME,
    GEOMETRY_SAME,
];

/// Every group of strings that are different molecules.
pub const ALL_DIFFERENT: &[&[&[&str]]] = &[
    DIFFERENT,
    ALIKE_DIFFERENT,
    FIXED_DOUBLES_DIFFERENT,
    HYDROGENS_DIFFERENT,
    CENTRES_DIFFERENT,
    GEOMETRY_DIFFERENT,
];
