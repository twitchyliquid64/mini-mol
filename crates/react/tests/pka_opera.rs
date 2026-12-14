//! Compares `acidity` with the experimental pKa values in water of
//! `data/pka_opera.tsv`: 346 simple molecules from the CC0 data of
//! Mansouri et al. (J. Cheminform. 2019, 11, 60). The header of the data
//! file names the source, the licence and the rules of the selection.
//!
//! For each row, the strongest acid (or base) of mini-mol has the class of
//! the row, and its pKa is within 2 units of the experimental value. Each
//! row that differs by more than 2 units is in `DIFFERENCES` with the
//! reason. The test fails if a difference is not listed, and also if a
//! listed difference no longer occurs.

use std::collections::HashMap;

use mm_parse::smiles;
use mm_react::{Reactant, acidity};

const DATA: &str = include_str!("data/pka_opera.tsv");

/// The largest difference from the experimental value for a row that is
/// not in `DIFFERENCES`.
const TOLERANCE: f64 = 2.0;

/// A substituent near the site moves the pKa: a halogen, a C=O, a C≡N, an
/// alkynyl group, an aryl group or a second OH on the carbon next to the
/// site, or a substituent on an aromatic ring. The model gives one value
/// for each class and leaves out substituent effects on purpose.
const SUBSTITUENT: &str = "substituent effect";

/// A pyrrole N–H with more nitrogens in the ring or in a fused ring
/// (pyrazole, triazole, tetrazole, benzimidazole, indazole, azaindole) or
/// a pyridone N–H. Each extra nitrogen stabilises the anion. The table has
/// only the value of pyrrole.
const AZOLE_ACID: &str = "azole N–H with more ring nitrogens";

/// A 1,2,4-triazole. The extra ring nitrogen makes the base weaker. The
/// table has only the value of imidazole.
const TRIAZOLE_BASE: &str = "triazole with the value of imidazole";

/// A diazine. The table gives each diazine the value of pyridine (an open
/// item of the plan).
const DIAZINE: &str = "diazine with the value of pyridine";

/// An aziridine. Its nitrogen is a weaker base than that of an open-chain
/// amine. The table has no row for it.
const AZIRIDINE: &str = "aziridine with the value of an open-chain amine";

/// A β-diketone that is not acetylacetone: a cyclic 1,3-dione or a
/// β-keto aldehyde, which is mostly enol in water and a stronger acid, or
/// a 3-alkyl diketone, which is a weaker acid.
const DIKETONE: &str = "β-diketone that is not acetylacetone";

/// An imide that is not phthalimide: an N-acyl carbamate (an
/// oxazolidinedione) is a stronger acid, and a six-membered imide such as
/// glutarimide is a weaker acid.
const IMIDE: &str = "imide that is not phthalimide";

/// An OH or SH on an electron-poor heteroaromatic ring. The phenol and
/// thiophenol values do not cover it.
const HETEROARYL: &str = "OH or SH on a heteroaromatic ring";

/// The experimental value belongs to another group of the molecule, which
/// has no class in the table (a dithiocarbamic acid, the enol of ascorbic
/// acid, a thiocarbamate N–H), or the row is labelled acidic for the
/// value of a base (a piperazine).
const OTHER_SITE: &str = "the value belongs to another site";

/// Each row that differs from the experimental value by more than
/// `TOLERANCE`: the SMILES and the reason.
const DIFFERENCES: &[(&str, &str)] = &[
    ("C#CCO", SUBSTITUENT),
    ("OCC(Cl)Cl", SUBSTITUENT),
    ("CCSC(O)O", SUBSTITUENT),
    ("CCSC(C)(O)O", SUBSTITUENT),
    ("OCCNC(=S)S", OTHER_SITE),
    ("C=CC(O)OCC(C)O", OTHER_SITE),
    ("OC(O)c1ccccc1", SUBSTITUENT),
    ("O=C1OC(C(O)=C1O)C(O)CO", OTHER_SITE),
    ("OCC1OC2NC(=S)OC2C1O", OTHER_SITE),
    ("OCCN1CCN(CCO)CC1", OTHER_SITE),
    ("C#CC(=O)O", SUBSTITUENT),
    ("NCC(=O)O", SUBSTITUENT),
    ("O=CC(=O)O", SUBSTITUENT),
    ("C=C(F)C(=O)O", SUBSTITUENT),
    ("CC#CC(=O)O", SUBSTITUENT),
    ("CC(=O)C(=O)O", SUBSTITUENT),
    ("N#CCC(=O)O", SUBSTITUENT),
    ("O=C(O)C#CBr", SUBSTITUENT),
    ("O=C(O)C#CCl", SUBSTITUENT),
    ("O=C(O)C#CI", SUBSTITUENT),
    ("O=C1COC(=O)N1", IMIDE),
    ("CN1CC(=O)NC1=O", IMIDE),
    ("O=C1CCCC(=O)N1", IMIDE),
    ("CC1(C)OC(=O)NC1=O", IMIDE),
    ("CN1CCC(=O)NC1=O", IMIDE),
    ("CCC1(C)OC(=O)NC1=O", IMIDE),
    ("O=S1(=O)CC(=O)NC(=O)N1", IMIDE),
    ("CCC1(CC)OC(=O)NC1=O", IMIDE),
    ("Cc1cccc2C(=O)NC(=O)c12", IMIDE),
    ("CC(=NO)N=O", SUBSTITUENT),
    ("CC(=O)C=NO", SUBSTITUENT),
    ("CC(=O)C(Cl)=NO", SUBSTITUENT),
    ("CCC(=NO)N=O", SUBSTITUENT),
    ("CCC(=O)C=NO", SUBSTITUENT),
    ("O=C(C=NO)CCl", SUBSTITUENT),
    ("ON=CC(Cl)=NO", SUBSTITUENT),
    ("CC(=NO)C(=O)CO", SUBSTITUENT),
    ("N#CC(=NO)C(N)=O", SUBSTITUENT),
    ("O=C(C=NO)C=NO", SUBSTITUENT),
    ("ON=Cc1cnns1", SUBSTITUENT),
    ("CC(=O)C(=NO)C(C)=O", SUBSTITUENT),
    ("CC(C)=CC(=O)C=NO", SUBSTITUENT),
    ("Cc1nnc(C=NO)s1", SUBSTITUENT),
    ("O=C1C=CC(C=C1)=NO", SUBSTITUENT),
    ("Oc1conc1", HETEROARYL),
    ("CCc1nsc(O)n1", HETEROARYL),
    ("c1nnn[nH]1", AZOLE_ACID),
    ("Brc1c[nH]nc1", AZOLE_ACID),
    ("Brc1nnn[nH]1", AZOLE_ACID),
    ("Cc1nnn[nH]1", AZOLE_ACID),
    ("Clc1nnn[nH]1", AZOLE_ACID),
    ("Ic1nnn[nH]1", AZOLE_ACID),
    ("CCc1nnn[nH]1", AZOLE_ACID),
    ("CNc1nnn[nH]1", AZOLE_ACID),
    ("O=c1cc[nH]cc1", AZOLE_ACID),
    ("CC(=O)c1cc[nH]n1", AZOLE_ACID),
    ("CC(C)c1nnn[nH]1", AZOLE_ACID),
    ("CCCc1nnn[nH]1", AZOLE_ACID),
    ("CCNc1nnn[nH]1", AZOLE_ACID),
    ("CN(C)c1nnn[nH]1", AZOLE_ACID),
    ("N#Cc1[nH]nnc1C#N", AZOLE_ACID),
    ("c1cc2cccnc2[nH]1", AZOLE_ACID),
    ("c1ccc2nn[nH]c2c1", AZOLE_ACID),
    ("c1nc2ccccc2[nH]1", AZOLE_ACID),
    ("CCN(CC)c1nnn[nH]1", AZOLE_ACID),
    ("Cc1cc(n[nH]1)C(F)(F)F", AZOLE_ACID),
    ("Cc1ccc2[nH]nnc2c1", AZOLE_ACID),
    ("NC(=O)CS", SUBSTITUENT),
    ("CNC(=O)CS", SUBSTITUENT),
    ("COC(=O)CS", SUBSTITUENT),
    ("NNC(=O)CS", SUBSTITUENT),
    ("CCNC(=O)CS", SUBSTITUENT),
    ("CN(C)C(=O)CS", SUBSTITUENT),
    ("Sc1nnco1", HETEROARYL),
    ("Fc1cc(F)c(F)c(S)c1F", SUBSTITUENT),
    ("O=CCC=O", DIKETONE),
    ("CC(=O)CC=O", DIKETONE),
    ("O=C1CCC(=O)C1", DIKETONE),
    ("CC(C)C(=O)CC=O", DIKETONE),
    ("O=C1CC(=O)C(=O)C1", DIKETONE),
    ("O=C1CSCC(=O)C1", DIKETONE),
    ("O=CC1CCCC1=O", DIKETONE),
    ("CC(=O)C(C=O)C(C)=O", DIKETONE),
    ("CC1(C)CC(=O)CC1=O", DIKETONE),
    ("CCC(C(C)=O)C(C)=O", DIKETONE),
    ("O=C1CC(=O)CS(=O)C1", DIKETONE),
    ("O=CC1CCCCC1=O", DIKETONE),
    ("CC(=O)C(C(C)=O)C(C)C", DIKETONE),
    ("CC(=O)C(C)C(=O)C(C)C", DIKETONE),
    ("CC(=O)CC(=O)C(F)(F)F", DIKETONE),
    ("CC1(C)CC(=O)CC(=O)C1", DIKETONE),
    ("CC1CC(C)C(=O)CC1=O", DIKETONE),
    ("N=C1Cc2ccccc2N1", SUBSTITUENT),
    ("CN(C)C=Nc1ccccc1", SUBSTITUENT),
    ("CN1C(=N)Cc2ccccc12", SUBSTITUENT),
    ("c1ccc(nc1)C1=NCCN1", SUBSTITUENT),
    ("CN(C)C=Nc1ccc(Br)cc1", SUBSTITUENT),
    ("CN(C)C=Nc1ccc(Cl)cc1", SUBSTITUENT),
    ("CN(C)C=Nc1ccc(O)cc1", SUBSTITUENT),
    ("CN(C)C=Nc1cccc(Br)c1", SUBSTITUENT),
    ("CN(C)C=Nc1cccc(Cl)c1", SUBSTITUENT),
    ("CN(C)C=Nc1cccc(O)c1", SUBSTITUENT),
    ("CN(C)C=Nc1ccccc1Br", SUBSTITUENT),
    ("CN(C)C=Nc1ccccc1Cl", SUBSTITUENT),
    ("CN(C)C=Nc1ccccc1O", SUBSTITUENT),
    ("Cc1ccc(cc1)N=CN(C)C", SUBSTITUENT),
    ("Cc1cccc(c1)N=CN(C)C", SUBSTITUENT),
    ("Cc1ccccc1N=CN(C)C", SUBSTITUENT),
    ("C1CN1", AZIRIDINE),
    ("C#CCN", SUBSTITUENT),
    ("CN1CC1", AZIRIDINE),
    ("N#CCN", SUBSTITUENT),
    ("NCCBr", SUBSTITUENT),
    ("NCCCl", SUBSTITUENT),
    ("C1CSCN1", SUBSTITUENT),
    ("CC(Cl)CN", SUBSTITUENT),
    ("CC1(C)CN1", AZIRIDINE),
    ("N=C(N)Nc1ccccc1", SUBSTITUENT),
    ("N=C(N)Nc1nc(N)nc(N)n1", SUBSTITUENT),
    ("c1ncn[nH]1", TRIAZOLE_BASE),
    ("Brc1c[nH]cn1", SUBSTITUENT),
    ("Cn1cncn1", TRIAZOLE_BASE),
    ("Nn1cnnc1", TRIAZOLE_BASE),
    ("CCn1cncn1", TRIAZOLE_BASE),
    ("CC(=O)n1ccnc1", SUBSTITUENT),
    ("CCCn1cncn1", TRIAZOLE_BASE),
    ("c1ccnnc1", DIAZINE),
    ("c1cncnc1", DIAZINE),
    ("Brc1ccccn1", SUBSTITUENT),
    ("Brc1cccnc1", SUBSTITUENT),
    ("Clc1ccccn1", SUBSTITUENT),
    ("Clc1cccnc1", SUBSTITUENT),
    ("Fc1ccccn1", SUBSTITUENT),
    ("Fc1cccnc1", SUBSTITUENT),
    ("Ic1ccccn1", SUBSTITUENT),
    ("Oc1cncnc1", DIAZINE),
    ("Sc1cccnc1", SUBSTITUENT),
    ("COc1cccnn1", DIAZINE),
];

/// One row of the data file.
struct Row {
    smiles: &'static str,
    is_acid: bool,
    pka: f64,
    class: &'static str,
}

fn rows() -> impl Iterator<Item = Row> {
    DATA.lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let [smiles, kind, pka, class, _ids] = fields[..] else {
                panic!("five fields on each line: {line}");
            };
            Row {
                smiles,
                is_acid: kind == "acid",
                pka: pka.parse().unwrap(),
                class,
            }
        })
}

/// Returns the class and the pKa of the strongest acid or base of `row`.
fn model(row: &Row) -> (&'static str, f64) {
    let mol = smiles::parse(row.smiles)
        .unwrap_or_else(|e| panic!("{}: {e}", row.smiles))
        .into_molecule();
    let found = acidity(&Reactant::new(&mol).unwrap());
    if row.is_acid {
        let acid = found
            .strongest_acid()
            .unwrap_or_else(|| panic!("{}: no acid", row.smiles));
        (acid.class().name(), acid.pka().value())
    } else {
        let base = found
            .strongest_base()
            .unwrap_or_else(|| panic!("{}: no base", row.smiles));
        (base.class().name(), base.conjugate_acid().value())
    }
}

#[test]
fn the_site_has_the_class_of_the_row() {
    let wrong: Vec<String> = rows()
        .filter_map(|row| {
            let (class, _) = model(&row);
            (class != row.class).then(|| format!("{}: {class}, not {}", row.smiles, row.class))
        })
        .collect();
    assert!(wrong.is_empty(), "{wrong:#?}");
}

#[test]
fn the_pka_is_within_two_units_except_for_the_listed_differences() {
    let listed: HashMap<&str, &str> = DIFFERENCES.iter().copied().collect();
    assert_eq!(listed.len(), DIFFERENCES.len(), "a SMILES is listed twice");
    let errors: Vec<(&str, f64)> = rows()
        .map(|row| (row.smiles, (model(&row).1 - row.pka).abs()))
        .collect();
    let unlisted: Vec<String> = errors
        .iter()
        .filter(|&&(smiles, error)| error > TOLERANCE && !listed.contains_key(smiles))
        .map(|(smiles, error)| format!("{smiles}: {error:.2}"))
        .collect();
    assert!(unlisted.is_empty(), "differences not listed: {unlisted:#?}");
    let gone: Vec<&str> = errors
        .iter()
        .filter(|&&(smiles, error)| error <= TOLERANCE && listed.contains_key(smiles))
        .map(|&(smiles, _)| smiles)
        .collect();
    assert!(
        gone.is_empty(),
        "listed differences that no longer occur: {gone:#?}"
    );
    let missing: Vec<&str> = DIFFERENCES
        .iter()
        .map(|&(smiles, _)| smiles)
        .filter(|smiles| errors.iter().all(|&(row, _)| row != *smiles))
        .collect();
    assert!(
        missing.is_empty(),
        "listed SMILES not in the data: {missing:#?}"
    );
}
