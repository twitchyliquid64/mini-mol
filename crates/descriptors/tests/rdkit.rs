//! Compares the descriptors with the values that RDKit gives, from
//! `data/descriptors_rdkit.tsv`. `data/descriptors_rdkit.py` makes the
//! file.

use mm_descriptors::{Descriptors, PolarAtoms, QedWeights};

const TABLE: &str = include_str!("data/descriptors_rdkit.tsv");

/// A list of (column, value) pairs. Each value is the value that
/// mm-descriptors calculates.
type Columns = &'static [(&'static str, &'static str)];

/// The reason for a difference in a molecule with a wildcard atom.
const WILDCARD_IS_NO_HETEROATOM: &str = "A wildcard has no element. mini-mol does not count it as a heteroatom, \
     and a ring is a heterocycle only if it has an atom of an element that \
     is not carbon. RDKit counts each atom that is not carbon and not \
     hydrogen, so it counts a wildcard.";

/// The reason for the differences in `[*H2]C`.
const WILDCARD_HYDROGENS: &str = "The heteroatom count differs as for each other wildcard. RDKit also gives \
     a hydrogen on a wildcard the Crippen type of a hydrogen on a \
     heteroatom. mini-mol gives it no type, because the atom is not known. \
     QED uses the Crippen log P.";

/// The cases where mm-descriptors and RDKit give different values because
/// their models are different: the name of the molecule, each column that
/// differs with the value of mm-descriptors, and the reason.
const DIFFERENCES: &[(&str, Columns, &str)] = &[
    (
        "azulene",
        &[
            ("crippen_log_p", "2.8398"),
            ("crippen_mr", "43.9480"),
            ("aromatic_rings", "2"),
            ("aromatic_carbocycles", "2"),
            ("aliphatic_rings", "0"),
            ("aliphatic_carbocycles", "0"),
        ],
        "In mini-mol, Hückel's rule makes both rings of azulene aromatic. RDKit makes \
         only the ten-atom perimeter aromatic, so neither ring has only \
         aromatic bonds. The Crippen types of the ring carbons then differ. QED \
         uses these values, so it differs too.",
    ),
    (
        "hypophosphorous acid",
        &[("stereocentres", "0"), ("unspecified_stereocentres", "0")],
        "RDKit's FindPotentialStereo makes the phosphorus of O[PH2]=O a \
         tetrahedral centre, although two of its four neighbours are hydrogens. \
         mini-mol does not.",
    ),
    (
        "sulfur hexafluoride",
        &[("stereocentres", "0"), ("unspecified_stereocentres", "0")],
        "RDKit counts an octahedral centre. mini-mol has only tetrahedral \
         centres.",
    ),
    (
        "riboflavin",
        &[
            ("crippen_log_p", "-1.6752"),
            ("crippen_mr", "96.5049"),
            ("aromatic_rings", "3"),
            ("aromatic_heterocycles", "2"),
            ("aliphatic_rings", "0"),
            ("aliphatic_heterocycles", "0"),
            ("qed", "0.3301"),
            ("qed_max", "0.3655"),
            ("qed_unweighted", "0.2604"),
        ],
        "In mini-mol, Hückel's rule makes the two rings of the isoalloxazine with \
         exocyclic C=O and N-C=N bonds aromatic. RDKit marks their atoms \
         aromatic but not each of their bonds, so it counts only the benzene \
         ring. The Crippen types of some ring atoms differ. QED uses these \
         values, so it differs too.",
    ),
    (
        "heme b",
        &[
            ("crippen_log_p", "6.6798"),
            ("crippen_mr", "167.3676"),
            ("aromatic_rings", "5"),
            ("aromatic_heterocycles", "5"),
            ("aliphatic_rings", "0"),
            ("aliphatic_heterocycles", "0"),
            ("qed", "0.1849"),
            ("qed_max", "0.2402"),
            ("qed_unweighted", "0.1683"),
            ("qed_aromatic_rings", "5"),
        ],
        "The reason is the same as for porphine.",
    ),
    (
        "chlorophyll fragment porphine",
        &[
            ("crippen_log_p", "4.8700"),
            ("crippen_mr", "98.3854"),
            ("aromatic_rings", "5"),
            ("aromatic_heterocycles", "5"),
            ("aliphatic_rings", "0"),
            ("aliphatic_heterocycles", "0"),
            ("qed", "0.4285"),
            ("qed_max", "0.5110"),
            ("qed_unweighted", "0.4462"),
        ],
        "The reason is the same as for porphine.",
    ),
    (
        "perchlorate",
        &[
            ("tpsa", "74.2700"),
            ("tpsa_s_and_p", "74.2700"),
            ("crippen_log_p", "-0.8559"),
            ("crippen_mr", "7.9125"),
            ("qed", "0.3962"),
            ("qed_max", "0.4216"),
            ("qed_unweighted", "0.4549"),
        ],
        "RDKit's SMILES reader (MolOps::cleanUp) changes Cl(=O)(=O)(=O)[O-] to \
         [Cl+3] with four [O-]. mini-mol keeps the molecule as written, with a \
         double bond to three of the oxygens. TPSA, Crippen and QED differ for \
         the two forms.",
    ),
    (
        "porphine",
        &[
            ("crippen_log_p", "4.8700"),
            ("crippen_mr", "98.3854"),
            ("aromatic_rings", "5"),
            ("aromatic_heterocycles", "5"),
            ("aliphatic_rings", "0"),
            ("aliphatic_heterocycles", "0"),
            ("qed", "0.4285"),
            ("qed_max", "0.5110"),
            ("qed_unweighted", "0.4462"),
        ],
        "In mini-mol, Hückel's rule makes each of the four pyrrole rings of a porphyrin \
         aromatic, and also the macrocycle. RDKit makes the macrocycle and two \
         of the pyrrole rings aromatic. The β carbons of the other two pyrrole \
         rings are not aromatic in RDKit, and their Crippen types differ. QED \
         uses these values, so it differs too.",
    ),
    (
        "azulene kekule",
        &[
            ("crippen_log_p", "2.8398"),
            ("crippen_mr", "43.9480"),
            ("aromatic_rings", "2"),
            ("aromatic_carbocycles", "2"),
            ("aliphatic_rings", "0"),
            ("aliphatic_carbocycles", "0"),
        ],
        "The reason is the same as for azulene.",
    ),
    (
        "guaiazulene",
        &[
            ("crippen_log_p", "4.5800"),
            ("crippen_mr", "67.5110"),
            ("aromatic_rings", "2"),
            ("aromatic_carbocycles", "2"),
            ("aliphatic_rings", "0"),
            ("aliphatic_carbocycles", "0"),
            ("qed", "0.6288"),
            ("qed_max", "0.6712"),
            ("qed_unweighted", "0.3892"),
        ],
        "The reason is the same as for azulene.",
    ),
    (
        "borazine",
        &[
            ("hbond_acceptors", "0"),
            ("tpsa", "47.3700"),
            ("tpsa_s_and_p", "47.3700"),
            ("crippen_log_p", "-2.2746"),
            ("crippen_mr", "30.9411"),
            ("aromatic_rings", "1"),
            ("aromatic_heterocycles", "1"),
            ("aliphatic_rings", "0"),
            ("aliphatic_heterocycles", "0"),
            ("saturated_rings", "0"),
            ("saturated_heterocycles", "0"),
            ("qed", "0.3147"),
            ("qed_max", "0.3549"),
            ("qed_unweighted", "0.2519"),
            ("qed_acceptors", "0"),
            ("qed_aromatic_rings", "1"),
            ("qed_alerts", "0"),
        ],
        "In mini-mol, Hückel's rule counts the empty p orbital of each boron and the \
         lone pair of each nitrogen, and the ring has six π electrons. RDKit \
         does not make a ring with boron aromatic. An aromatic nitrogen with a \
         hydrogen is not an acceptor, and an aliphatic one is. The TPSA rule \
         and the Crippen type of an aromatic N-H differ from those of an N-H \
         with two single bonds. QED uses these values, so it differs too.",
    ),
    (
        "arsole",
        &[
            ("crippen_log_p", "0.9682"),
            ("crippen_mr", "28.9650"),
            ("aromatic_rings", "1"),
            ("aromatic_heterocycles", "1"),
            ("aliphatic_rings", "0"),
            ("aliphatic_heterocycles", "0"),
            ("qed", "0.4732"),
            ("qed_max", "0.4929"),
            ("qed_unweighted", "0.3201"),
            ("qed_aromatic_rings", "1"),
        ],
        "In mini-mol, Hückel's rule counts the lone pair of the arsenic, as for the \
         nitrogen of pyrrole. RDKit does not make a ring with a trivalent \
         arsenic aromatic. The Crippen types of the ring atoms differ. QED uses \
         these values, so it differs too.",
    ),
    (
        "nitro pentavalent",
        &[
            ("tpsa", "45.8200"),
            ("tpsa_s_and_p", "45.8200"),
            ("crippen_log_p", "0.4161"),
            ("crippen_mr", "15.0860"),
            ("qed", "0.4070"),
            ("qed_max", "0.4195"),
            ("qed_unweighted", "0.4871"),
            ("qed_alerts", "0"),
        ],
        "RDKit's SMILES reader (MolOps::cleanUp) changes N(=O)=O to \
         [N+](=O)[O-]. mini-mol keeps the molecule as written. TPSA, Crippen \
         and the nitro alert of QED differ for the two forms.",
    ),
    (
        "ionic liquid bmim",
        &[("stereocentres", "0"), ("unspecified_stereocentres", "0")],
        "RDKit counts the octahedral phosphorus of PF6-. mini-mol has only \
         tetrahedral centres.",
    ),
    (
        "wildcard",
        &[("heteroatoms", "0")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "methyl with a wildcard",
        &[("heteroatoms", "0")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "methyl with a labelled wildcard",
        &[("heteroatoms", "0")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "phenyl with a wildcard",
        &[("heteroatoms", "0")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "phenylene with two labels",
        &[("heteroatoms", "0")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "ring with a wildcard",
        &[
            ("aliphatic_heterocycles", "0"),
            ("saturated_heterocycles", "0"),
            ("heterocycles", "0"),
            ("heteroatoms", "0"),
        ],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "carbonyl with two wildcards",
        &[("heteroatoms", "1")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "amine with a wildcard",
        &[("heteroatoms", "1")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "hydroxyl with a wildcard",
        &[("heteroatoms", "1")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "ether with two wildcards",
        &[("heteroatoms", "1")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "wildcard with hydrogens",
        &[
            ("crippen_log_p", "0.5838"),
            ("crippen_mr", "5.8640"),
            ("heteroatoms", "0"),
            ("qed", "0.3592"),
            ("qed_max", "0.3953"),
            ("qed_unweighted", "0.2506"),
        ],
        WILDCARD_HYDROGENS,
    ),
    (
        "wildcard ions",
        &[("heteroatoms", "0")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "alanine residue with wildcards",
        &[("heteroatoms", "2")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "centre with two labels",
        &[("heteroatoms", "1")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "centre with two wildcards",
        &[("heteroatoms", "1")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "pyridyl with a wildcard",
        &[("heteroatoms", "1")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "wildcard on a pyrrole nitrogen",
        &[("heteroatoms", "1")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "indane with a wildcard in the ring",
        &[
            ("aliphatic_heterocycles", "0"),
            ("heterocycles", "0"),
            ("heteroatoms", "0"),
        ],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "benzamide with labels",
        &[("heteroatoms", "2")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "trifluoromethyl with a wildcard",
        &[("heteroatoms", "3")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "sulfonamide with wildcards",
        &[("heteroatoms", "4")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "alkene with wildcards",
        &[("heteroatoms", "0")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
    (
        "butyl chain with a wildcard",
        &[("heteroatoms", "0")],
        WILDCARD_IS_NO_HETEROATOM,
    ),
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
            "crippen_log_p" | "crippen_mr" | "qed" | "qed_max" | "qed_unweighted" => 1e-4,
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
        "crippen_log_p" => Some(Value::Real(d.crippen_log_p())),
        "crippen_mr" => Some(Value::Real(d.crippen_mr())),
        "stereocentres" => count(d.stereocentres()),
        "unspecified_stereocentres" => count(d.unspecified_stereocentres()),
        "qed" => d.qed(QedWeights::Mean).map(Value::Real),
        "qed_max" => d.qed(QedWeights::Max).map(Value::Real),
        "qed_unweighted" => d.qed(QedWeights::Unweighted).map(Value::Real),
        "qed_acceptors" => d.qed_properties().map(|p| Value::Count(p.acceptors as i64)),
        "qed_aromatic_rings" => d
            .qed_properties()
            .map(|p| Value::Count(p.aromatic_rings as i64)),
        "qed_alerts" => d.qed_properties().map(|p| Value::Count(p.alerts as i64)),
        other => panic!("no descriptor for the column {other}"),
    }
}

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
            .into_checked();
        let d = Descriptors::new(&molecule);
        for (&column, &text) in header.iter().zip(&fields).skip(2) {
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
