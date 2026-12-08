//! Compares the descriptors with the values that RDKit gives, from
//! `data/descriptors_rdkit.tsv`. `data/descriptors_rdkit.py` makes the
//! file.

use mm_descriptors::{Descriptors, PolarAtoms};

const TABLE: &str = include_str!("data/descriptors_rdkit.tsv");

/// Columns with a value of mm-descriptors.
type Columns = &'static [(&'static str, &'static str)];

/// The cases where mm-descriptors and RDKit give different values because
/// their models are different: the name of the molecule, each column that
/// differs with the value of mm-descriptors, and the reason.
const DIFFERENCES: &[(&str, Columns, &str)] = &[
    (
        "azulene",
        AZULENE,
        "Hückel's rule here makes both rings of azulene aromatic. RDKit makes \
         only the ten-atom perimeter aromatic, so neither ring has only \
         aromatic bonds.",
    ),
    ("azulene kekule", AZULENE, "As azulene."),
    ("guaiazulene", AZULENE, "As azulene."),
    (
        "piroxicam",
        &[
            ("aromatic_rings", "3"),
            ("aromatic_heterocycles", "2"),
            ("aliphatic_rings", "0"),
            ("aliphatic_heterocycles", "0"),
            ("hbond_acceptors", "6"),
            ("tpsa", "101.2900"),
            ("tpsa_s_and_p", "101.2900"),
        ],
        "Hückel's rule here gives the sulfone sulfur of the benzothiazine \
         ring no π electrons, as an exocyclic C=O, and the ring has six. \
         RDKit does not make a ring with a sulfone aromatic. The aromatic \
         sulfur then matches the term `s` of the acceptor pattern. For TPSA, \
         the ring nitrogen has two aromatic bonds and one single bond, not \
         three single bonds. No TPSA rule applies to a sulfur with two \
         aromatic bonds and two double bonds, and it contributes 0.",
    ),
    (
        "meloxicam",
        &[
            ("aromatic_rings", "3"),
            ("aromatic_heterocycles", "2"),
            ("aliphatic_rings", "0"),
            ("aliphatic_heterocycles", "0"),
            ("hbond_acceptors", "7"),
            ("tpsa", "101.2900"),
            ("tpsa_s_and_p", "129.5300"),
        ],
        "As piroxicam.",
    ),
    (
        "riboflavin",
        &[
            ("aromatic_rings", "3"),
            ("aromatic_heterocycles", "2"),
            ("aliphatic_rings", "0"),
            ("aliphatic_heterocycles", "0"),
        ],
        "Hückel's rule here makes the two rings of the isoalloxazine with \
         exocyclic C=O and N-C=N bonds aromatic. RDKit marks their atoms \
         aromatic but not each of their bonds, so it counts only the \
         benzene ring.",
    ),
    (
        "porphine",
        PORPHYRIN,
        "Hückel's rule here makes each of the four pyrrole rings of a \
         porphyrin aromatic, and also the macrocycle. RDKit makes the \
         macrocycle and two of the pyrrole rings aromatic. The β carbons of \
         the other two pyrrole rings are not aromatic in RDKit.",
    ),
    ("chlorophyll fragment porphine", PORPHYRIN, "As porphine."),
    ("heme b", PORPHYRIN, "As porphine."),
    (
        "borazine",
        &[
            ("aromatic_rings", "1"),
            ("aromatic_heterocycles", "1"),
            ("aliphatic_rings", "0"),
            ("aliphatic_heterocycles", "0"),
            ("saturated_rings", "0"),
            ("saturated_heterocycles", "0"),
            ("hbond_acceptors", "0"),
            ("tpsa", "47.3700"),
            ("tpsa_s_and_p", "47.3700"),
        ],
        "Hückel's rule here counts the empty p orbital of each boron and the \
         lone pair of each nitrogen, and the ring has six π electrons. RDKit \
         does not make a ring with boron aromatic. An aromatic nitrogen with \
         a hydrogen is not an acceptor, and an aliphatic one is. The TPSA \
         rule of an aromatic N-H differs from that of an N-H with two single \
         bonds.",
    ),
    (
        "arsole",
        &[
            ("aromatic_rings", "1"),
            ("aromatic_heterocycles", "1"),
            ("aliphatic_rings", "0"),
            ("aliphatic_heterocycles", "0"),
        ],
        "Hückel's rule here counts the lone pair of the arsenic, as for the \
         nitrogen of pyrrole. RDKit does not make a ring with a trivalent \
         arsenic aromatic.",
    ),
    (
        "perchlorate",
        &[("tpsa", "74.2700"), ("tpsa_s_and_p", "74.2700")],
        "RDKit's SMILES reader (MolOps::cleanUp) changes Cl(=O)(=O)(=O)[O-] \
         to [Cl+3] with four [O-]. mini-mol keeps the molecule as written, \
         with a double bond to three of the oxygens.",
    ),
    (
        "nitro pentavalent",
        &[("tpsa", "45.8200"), ("tpsa_s_and_p", "45.8200")],
        "RDKit's SMILES reader (MolOps::cleanUp) changes N(=O)=O to \
         [N+](=O)[O-]. mini-mol keeps the molecule as written.",
    ),
];

const AZULENE: Columns = &[
    ("aromatic_rings", "2"),
    ("aromatic_carbocycles", "2"),
    ("aliphatic_rings", "0"),
    ("aliphatic_carbocycles", "0"),
];

const PORPHYRIN: Columns = &[
    ("aromatic_rings", "5"),
    ("aromatic_heterocycles", "5"),
    ("aliphatic_rings", "0"),
    ("aliphatic_heterocycles", "0"),
];

/// A value of one descriptor.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Value {
    Count(i64),
    Real(f64),
}

impl Value {
    fn parse(text: &str) -> Value {
        text.parse()
            .map(Value::Count)
            .unwrap_or_else(|_| Value::Real(text.parse().unwrap()))
    }

    /// Returns whether `self` agrees with RDKit's `expected` within the
    /// tolerance of `column`.
    fn agrees(self, expected: Value, column: &str) -> bool {
        let tolerance = match column {
            "molecular_weight" | "exact_mass" | "fraction_sp3" => 1e-6,
            "crippen_log_p" | "crippen_mr" | "qed" => 1e-4,
            "tpsa" | "tpsa_s_and_p" => 1e-2,
            _ => 0.0,
        };
        let real = |v: Value| match v {
            Value::Count(n) => n as f64,
            Value::Real(x) => x,
        };
        (real(self) - real(expected)).abs() <= tolerance
    }

    fn text(self) -> String {
        match self {
            Value::Count(n) => n.to_string(),
            Value::Real(x) => format!("{x:.4}"),
        }
    }
}

/// Returns the value of the descriptor `column`, or `None` if the
/// descriptor has no value for the molecule.
fn calculate(d: &Descriptors, column: &str) -> Option<Value> {
    let count = |n: usize| Some(Value::Count(n as i64));
    match column {
        "molecular_weight" => d.molecular_weight().map(Value::Real),
        "exact_mass" => d.exact_mass().map(Value::Real),
        "heavy_atoms" => count(d.heavy_atoms()),
        "formal_charge" => Some(Value::Count(i64::from(d.formal_charge()))),
        "fraction_sp3" => Some(Value::Real(d.fraction_sp3())),
        "rings" => count(d.rings()),
        "aromatic_rings" => count(d.aromatic_rings()),
        "aromatic_heterocycles" => count(d.aromatic_heterocycles()),
        "aromatic_carbocycles" => count(d.aromatic_carbocycles()),
        "aliphatic_rings" => count(d.aliphatic_rings()),
        "aliphatic_heterocycles" => count(d.aliphatic_heterocycles()),
        "aliphatic_carbocycles" => count(d.aliphatic_carbocycles()),
        "saturated_rings" => count(d.saturated_rings()),
        "saturated_heterocycles" => count(d.saturated_heterocycles()),
        "saturated_carbocycles" => count(d.saturated_carbocycles()),
        "heterocycles" => count(d.heterocycles()),
        "heteroatoms" => count(d.heteroatoms()),
        "hbond_donors" => count(d.hbond_donors()),
        "hbond_acceptors" => count(d.hbond_acceptors()),
        "lipinski_donors" => count(d.lipinski_donors()),
        "lipinski_acceptors" => count(d.lipinski_acceptors()),
        "rotatable_bonds" => count(d.rotatable_bonds()),
        "tpsa" => Some(Value::Real(d.tpsa(PolarAtoms::NitrogenOxygen))),
        "tpsa_s_and_p" => Some(Value::Real(d.tpsa(PolarAtoms::WithPhosphorusSulfur))),
        other => panic!("no descriptor for the column {other}"),
    }
}

/// The columns that the test does not compare yet.
const LATER: &[&str] = &[
    "crippen_log_p",
    "crippen_mr",
    "stereocentres",
    "unspecified_stereocentres",
    "qed",
    "qed_acceptors",
    "qed_aromatic_rings",
    "qed_alerts",
];

#[test]
fn descriptors_agree_with_rdkit() {
    let mut lines = TABLE.lines().filter(|line| !line.starts_with('#'));
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let mut unexplained = Vec::new();
    let mut seen = Vec::new();
    for line in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        assert_eq!(fields.len(), header.len(), "{line}");
        let (name, smiles) = (fields[0], fields[1]);
        let molecule = mm_parse::smiles::parse(smiles)
            .unwrap_or_else(|e| panic!("{name}: {}", e.pointed(smiles)))
            .into_molecule();
        let d = Descriptors::new(&molecule).unwrap_or_else(|e| panic!("{name}: {e}"));
        for (&column, &text) in header.iter().zip(&fields).skip(2) {
            if LATER.contains(&column) {
                continue;
            }
            let expected = Value::parse(text);
            let actual = calculate(&d, column);
            if actual.is_some_and(|actual| actual.agrees(expected, column)) {
                continue;
            }
            let actual = actual.map_or("none".to_owned(), Value::text);
            let listed = DIFFERENCES
                .iter()
                .any(|&(n, columns, _)| n == name && columns.contains(&(column, actual.as_str())));
            if listed {
                seen.push((name, column));
            } else {
                unexplained.push(format!("{name}\t{column}\t{actual}\t{text}\t{smiles}"));
            }
        }
    }
    let stale: Vec<_> = DIFFERENCES
        .iter()
        .flat_map(|&(n, columns, _)| columns.iter().map(move |&(c, _)| (n, c)))
        .filter(|listed| !seen.contains(listed))
        .collect();
    assert!(
        unexplained.is_empty() && stale.is_empty(),
        "{} differences not listed (name, column, mm, RDKit, SMILES):\n{}\n\
         listed differences that no longer occur: {stale:#?}",
        unexplained.len(),
        unexplained.join("\n"),
    );
}
