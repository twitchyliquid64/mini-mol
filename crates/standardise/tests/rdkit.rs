//! Compares each operation with the result that RDKit gives, from
//! `data/standardise_rdkit.tsv`. `data/standardise_rdkit.py` makes the
//! file.

mod common;

use common::{apply, parse, rows};
use mm_parse::smiles;

/// The reason for a difference in the charge of two metals.
const ONE_OF_TWO_METALS: &str = "The chloride was bonded to two metals and gives one unit of charge \
     to one of them. RDKit selects the metal with the lower index in the \
     input. mini-mol selects the metal in canonical order.";

/// The reason for a difference in the match of a normalisation rule.
const FIRST_MATCH: &str = "The rule matches in two ways. `Cleanup` of RDKit changes the molecule \
     in place and uses the first match in the order of the input atoms. \
     `Normalizer::normalize` of RDKit and mini-mol use the result whose \
     canonical SMILES sorts first, so `normalise` agrees for this input.";

/// The reason for a difference in the carbon that loses a proton.
const ONE_OF_TWO_ACIDS: &str = "The ketone has two alpha carbons, and one of them gives its proton \
     to the propyl anion. RDKit selects the first match in the order of the \
     input atoms. mini-mol selects the atom in canonical order.";

/// The reason for a difference in the oxygens of a halogen.
const HYPERVALENT_IODINE: &str = "The rule `Charge normalization` gives a neutral iodine with five \
     bonds. RDKit allows the valences 1, 3 and 5 for iodine. In mini-mol, \
     the only normal valence of iodine is 1, so `Transform` gives no \
     product with too many bonds, and the rule does not apply.";

/// The reason for a difference in the canonical tautomer of adenine.
const FUSED_RINGS: &str = "The tautomer with the hydrogen on N3 has 10 π electrons in its two \
     rings together. Hückel's rule in mini-mol accepts the two rings as \
     aromatic, and RDKit gives them no score. Three tautomers then have \
     the highest score here, and the canonical SMILES of mini-mol selects \
     this one. RDKit selects the tautomer with the hydrogen on N9.";

/// The reason for a difference between two tautomers with the same score.
const SMILES_ORDER: &str = "Two tautomers have the highest score in both toolkits. Each toolkit \
     selects the tautomer whose canonical SMILES sorts first, and the two \
     toolkits write different canonical SMILES.";

/// The reason for a difference in the tautomers of a carbanion.
const CARBANION: &str = "The cleanup gives a carbanion on another carbon than RDKit, as the \
     same input of `cleanup` shows. The tautomers of the two carbanions \
     are different.";

/// The cases where mm-standardise and RDKit give different molecules on
/// purpose: the operation, the input SMILES, the canonical SMILES of the
/// result of mm-standardise, and the reason.
const DIFFERENCES: &[(&str, &str, &str, &str)] = &[
    (
        "canonical_tautomer",
        "Nc1ncnc2[nH]cnc12",
        "Nc1[nH]cnc2ncnc12",
        FUSED_RINGS,
    ),
    (
        "canonical_tautomer",
        "Nc1ncnc2nc[nH]c12",
        "Nc1[nH]cnc2ncnc12",
        FUSED_RINGS,
    ),
    (
        "canonical_tautomer",
        "N=c1[nH]cnc2[nH]cnc12",
        "Nc1[nH]cnc2ncnc12",
        FUSED_RINGS,
    ),
    (
        "canonical_tautomer",
        "c1ccc2[nH]ncc2c1",
        "c1[nH]nc2ccccc12",
        SMILES_ORDER,
    ),
    (
        "canonical_tautomer",
        "c1ccc2n[nH]cc2c1",
        "c1[nH]nc2ccccc12",
        SMILES_ORDER,
    ),
    (
        "canonical_tautomer",
        "c1c[nH]nn1",
        "c1cn[nH]n1",
        SMILES_ORDER,
    ),
    (
        "canonical_tautomer",
        "c1cnn[nH]1",
        "c1cn[nH]n1",
        SMILES_ORDER,
    ),
    (
        "tautomer_parent",
        "Nc1ncnc2[nH]cnc12",
        "Nc1[nH]cnc2ncnc12",
        FUSED_RINGS,
    ),
    (
        "tautomer_parent",
        "Nc1ncnc2nc[nH]c12",
        "Nc1[nH]cnc2ncnc12",
        FUSED_RINGS,
    ),
    (
        "tautomer_parent",
        "N=c1[nH]cnc2[nH]cnc12",
        "Nc1[nH]cnc2ncnc12",
        FUSED_RINGS,
    ),
    (
        "tautomer_parent",
        "c1ccc2[nH]ncc2c1",
        "c1[nH]nc2ccccc12",
        SMILES_ORDER,
    ),
    (
        "tautomer_parent",
        "c1ccc2n[nH]cc2c1",
        "c1[nH]nc2ccccc12",
        SMILES_ORDER,
    ),
    ("tautomer_parent", "c1c[nH]nn1", "c1cn[nH]n1", SMILES_ORDER),
    ("tautomer_parent", "c1cnn[nH]1", "c1cn[nH]n1", SMILES_ORDER),
    (
        "super_parent",
        "Nc1ncnc2[nH]cnc12",
        "Nc1[nH]cnc2ncnc12",
        FUSED_RINGS,
    ),
    (
        "super_parent",
        "Nc1ncnc2nc[nH]c12",
        "Nc1[nH]cnc2ncnc12",
        FUSED_RINGS,
    ),
    (
        "super_parent",
        "N=c1[nH]cnc2[nH]cnc12",
        "Nc1[nH]cnc2ncnc12",
        FUSED_RINGS,
    ),
    (
        "super_parent",
        "c1ccc2[nH]ncc2c1",
        "c1[nH]nc2ccccc12",
        SMILES_ORDER,
    ),
    (
        "super_parent",
        "c1ccc2n[nH]cc2c1",
        "c1[nH]nc2ccccc12",
        SMILES_ORDER,
    ),
    ("super_parent", "c1c[nH]nn1", "c1cn[nH]n1", SMILES_ORDER),
    ("super_parent", "c1cnn[nH]1", "c1cn[nH]n1", SMILES_ORDER),
    (
        "tautomer_parent",
        "CCCCCCCCCCCCCCCCCC(=O)CC(=C)C(=O)O[V](=O)(OC(C)C)C(C)C",
        "[O-2].[V+5].C=C(CC(=O)[CH-]CCCCCCCCCCCCCCCC)C([O-])=O.CCC.CC(C)[O-]",
        CARBANION,
    ),
    (
        "tautomer_parent",
        "[Cu]Cl[Fe]",
        "[Cl-].[Fe+].[Cu]",
        ONE_OF_TWO_METALS,
    ),
    ("super_parent", "[Cu]Cl[Fe]", "[Cu]", ONE_OF_TWO_METALS),
    ("tautomer_parent", "CP(=O)=S", "C[P+](=O)[S-]", FIRST_MATCH),
    ("super_parent", "CP(=O)=S", "C[P+](=O)[S-]", FIRST_MATCH),
    (
        "tautomer_parent",
        "C[C+](N)NC",
        "CNC(C)=[NH2+]",
        FIRST_MATCH,
    ),
    (
        "normalise",
        "O=[I-](=O)=O",
        "O=[I-](=O)=O",
        HYPERVALENT_IODINE,
    ),
    (
        "cleanup",
        "O=[I-](=O)=O",
        "O=[I-](=O)=O",
        HYPERVALENT_IODINE,
    ),
    (
        "fragment_parent",
        "O=[I-](=O)=O",
        "O=[I-](=O)=O",
        HYPERVALENT_IODINE,
    ),
    (
        "tautomer_parent",
        "O=[I-](=O)=O",
        "O=[I-](=O)=O",
        HYPERVALENT_IODINE,
    ),
    (
        "super_parent",
        "O=[I-](=O)=O",
        "O=[IH](=O)=O",
        HYPERVALENT_IODINE,
    ),
    (
        "super_parent",
        "C[B-](C)(C)CC([NH3+])C[NH3+]",
        "C[B-](C)(C)CC([NH3+])CN",
        "As the same input of `uncharge`.",
    ),
    (
        "disconnect_metals",
        "[Cu]Cl[Fe]",
        "[Cl-].[Fe+].[Cu]",
        ONE_OF_TWO_METALS,
    ),
    (
        "cleanup",
        "[Cu]Cl[Fe]",
        "[Cl-].[Fe+].[Cu]",
        ONE_OF_TWO_METALS,
    ),
    ("fragment_parent", "[Cu]Cl[Fe]", "[Cu]", ONE_OF_TWO_METALS),
    ("charge_parent", "[Cu]Cl[Fe]", "[Cu]", ONE_OF_TWO_METALS),
    ("cleanup", "CP(=O)=S", "C[P+](=O)[S-]", FIRST_MATCH),
    ("fragment_parent", "CP(=O)=S", "C[P+](=O)[S-]", FIRST_MATCH),
    ("charge_parent", "CP(=O)=S", "C[P+](=O)[S-]", FIRST_MATCH),
    ("cleanup", "C[C+](N)NC", "CNC(C)=[NH2+]", FIRST_MATCH),
    (
        "fragment_parent",
        "C[C+](N)NC",
        "CNC(C)=[NH2+]",
        FIRST_MATCH,
    ),
    ("charge_parent", "C[C+](N)NC", "CNC(C)=N", FIRST_MATCH),
    (
        "cleanup",
        "CCCCCCCCCCCCCCCCCC(=O)CC(=C)C(=O)O[V](=O)(OC(C)C)C(C)C",
        "[O-2].[V+5].C=C([CH-]C(=O)CCCCCCCCCCCCCCCCC)C([O-])=O.CCC.CC(C)[O-]",
        ONE_OF_TWO_ACIDS,
    ),
    (
        "fragment_parent",
        "CCCCCCCCCCCCCCCCCC(=O)CC(=C)C(=O)O[V](=O)(OC(C)C)C(C)C",
        "C=C([CH-]C(=O)CCCCCCCCCCCCCCCCC)C([O-])=O",
        ONE_OF_TWO_ACIDS,
    ),
    (
        "charge_parent",
        "O=[I-](=O)=O",
        "O=[IH](=O)=O",
        HYPERVALENT_IODINE,
    ),
    (
        "charge_parent",
        "C[B-](C)(C)CC([NH3+])C[NH3+]",
        "C[B-](C)(C)CC([NH3+])CN",
        "As the same input of `uncharge`.",
    ),
    (
        "uncharge",
        "C[B-](C)(C)CC([NH3+])C[NH3+]",
        "C[B-](C)(C)CC([NH3+])CN",
        "The borate keeps its charge, so one of the two ammonium groups keeps \
         its charge too. RDKit takes the positive atoms in the order of the \
         input, and its result depends on that order. mini-mol takes them in \
         canonical order.",
    ),
    (
        "uncharge",
        "F[B-](F)(F)F.[NH3+]CC=C[NH3+]",
        "NC=CC[NH3+].F[B-](F)(F)F",
        "As the borate above: one of the two ammonium groups keeps its \
         charge, and mini-mol selects it in canonical order.",
    ),
];

#[test]
fn every_operation_agrees_with_rdkit() {
    let mut failures = Vec::new();
    let mut seen = vec![false; DIFFERENCES.len()];
    let mut count = 0;
    for (operation, input, expected) in rows() {
        count += 1;
        let got = apply(operation, &parse(input)).unwrap();
        let name = smiles::write_canonical(got.as_checked().unwrap());
        let known = DIFFERENCES
            .iter()
            .position(|&(op, from, _, _)| (op, from) == (operation, input));
        if let Some(at) = known {
            seen[at] = true;
        }
        match (got.is_same_molecule(&parse(expected)), known) {
            (true, None) => {}
            (true, Some(_)) => failures.push(format!(
                "{operation} {input}: is in DIFFERENCES but agrees with RDKit"
            )),
            (false, None) => {
                failures.push(format!("{operation} {input}: got {name}, RDKit {expected}"));
            }
            (false, Some(at)) if name != DIFFERENCES[at].2 => failures.push(format!(
                "{operation} {input}: got {name}, DIFFERENCES has {}",
                DIFFERENCES[at].2
            )),
            (false, Some(_)) => {}
        }
    }
    failures.extend(
        DIFFERENCES
            .iter()
            .zip(&seen)
            .filter(|&(_, &seen)| !seen)
            .map(|(&(operation, input, _, _), _)| {
                format!("{operation} {input}: is in DIFFERENCES but not in the table")
            }),
    );
    assert!(count > 0, "the table is empty");
    assert!(
        failures.is_empty(),
        "{} of {count} rows:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
