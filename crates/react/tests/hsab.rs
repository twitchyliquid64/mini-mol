//! The `hardness` of `reactive_sites` against the hard and soft acid–base
//! classification of Pearson. Atoms are given by their place in the
//! SMILES, from 0.
//!
//! The sources are:
//!
//! - **Pearson**: R. G. Pearson, "Hard and Soft Acids and Bases", J. Am.
//!   Chem. Soc. 1963, 85, 3533, doi:10.1021/ja00905a001. The acids come
//!   from Table I ("Classification of Lewis Acids"). The paper has no
//!   table of bases. Its text calls the hydride ion, alkide ions and the
//!   sulfide ion soft bases, and CO, olefins and aromatic hydrocarbons
//!   soft bases of negligible proton basicity.
//! - **Wikipedia**: the article "HSAB theory", revision 1379560602 of
//!   2026-10-10. The table "Examples of hard and soft acids and bases"
//!   gives the hard and soft bases. The text after it gives the
//!   borderline bases. The table puts Cl⁻ with the hard bases, and the
//!   text puts it with the borderline bases. This test uses the table.

use mm_parse::smiles;
use mm_react::{Hardness, Reactant, Role, reactive_sites};

use Hardness::{Borderline, Hard, Soft};
use Role::{Electrophile, Nucleophile};

/// The hardness of the site of `role` at `atom`, or `None` if
/// `reactive_sites` does not list the atom in that role.
fn hardness(input: &str, atom: usize, role: Role) -> Option<Hardness> {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    reactive_sites(&Reactant::new(&mol).unwrap())
        .of(role)
        .iter()
        .find(|site| site.atom.index() == atom)
        .map(|site| site.hardness)
}

/// The species: the name as the source writes it, a SMILES of the species,
/// the atom that donates or accepts the electron pair, the role, the class
/// of the source, and the source.
const SPECIES: &[(&str, &str, usize, Role, Hardness, &str)] = &[
    // Bases.
    ("OH-", "[OH-]", 0, Nucleophile, Hard, "Wikipedia"),
    ("RO-", "C[O-]", 1, Nucleophile, Hard, "Wikipedia"),
    ("F-", "[F-]", 0, Nucleophile, Hard, "Wikipedia"),
    ("Cl-", "[Cl-]", 0, Nucleophile, Hard, "Wikipedia"),
    ("NH3", "N", 0, Nucleophile, Hard, "Wikipedia"),
    ("CH3COO-", "CC(=O)[O-]", 2, Nucleophile, Hard, "Wikipedia"),
    ("CO3 2-", "[O-]C([O-])=O", 0, Nucleophile, Hard, "Wikipedia"),
    ("N2H4", "NN", 0, Nucleophile, Hard, "Wikipedia"),
    ("H-", "[H-]", 0, Nucleophile, Soft, "Pearson, Wikipedia"),
    ("RS-", "C[S-]", 1, Nucleophile, Soft, "Wikipedia"),
    ("I-", "[I-]", 0, Nucleophile, Soft, "Wikipedia"),
    ("PR3", "CP(C)C", 1, Nucleophile, Soft, "Wikipedia"),
    ("SCN-", "[S-]C#N", 0, Nucleophile, Soft, "Wikipedia"),
    (
        "CO",
        "[C-]#[O+]",
        0,
        Nucleophile,
        Soft,
        "Pearson, Wikipedia",
    ),
    (
        "C6H6",
        "c1ccccc1",
        0,
        Nucleophile,
        Soft,
        "Pearson, Wikipedia",
    ),
    ("olefin", "C=C", 0, Nucleophile, Soft, "Pearson"),
    ("alkide ion", "C[CH2-]", 1, Nucleophile, Soft, "Pearson"),
    ("sulfide ion", "[S-2]", 0, Nucleophile, Soft, "Pearson"),
    (
        "aniline",
        "Nc1ccccc1",
        0,
        Nucleophile,
        Borderline,
        "Wikipedia",
    ),
    (
        "pyridine",
        "c1ccncc1",
        3,
        Nucleophile,
        Borderline,
        "Wikipedia",
    ),
    ("N2", "N#N", 0, Nucleophile, Borderline, "Wikipedia"),
    (
        "azide",
        "[N-]=[N+]=[N-]",
        0,
        Nucleophile,
        Borderline,
        "Wikipedia",
    ),
    ("Br-", "[Br-]", 0, Nucleophile, Borderline, "Wikipedia"),
    (
        "nitrate",
        "[O-][N+](=O)[O-]",
        0,
        Nucleophile,
        Borderline,
        "Wikipedia",
    ),
    (
        "sulfate",
        "[O-]S(=O)(=O)[O-]",
        0,
        Nucleophile,
        Borderline,
        "Wikipedia",
    ),
    // Acids.
    ("BF3", "FB(F)F", 1, Electrophile, Hard, "Pearson"),
    ("BCl3", "ClB(Cl)Cl", 1, Electrophile, Hard, "Pearson"),
    ("B(OR)3", "COB(OC)OC", 2, Electrophile, Hard, "Pearson"),
    ("Al(CH3)3", "C[Al](C)C", 1, Electrophile, Hard, "Pearson"),
    ("RSO2+", "CS(=O)(=O)Cl", 1, Electrophile, Hard, "Pearson"),
    ("ROSO2+", "COS(=O)(=O)OC", 2, Electrophile, Hard, "Pearson"),
    ("ROPO2+", "COP(=O)(OC)OC", 2, Electrophile, Hard, "Pearson"),
    ("SO3", "O=S(=O)=O", 1, Electrophile, Hard, "Pearson"),
    ("R3C+", "C[C+](C)C", 1, Electrophile, Hard, "Pearson"),
    (
        "RCO+ of an acyl halide",
        "CC(=O)Cl",
        1,
        Electrophile,
        Hard,
        "Pearson",
    ),
    (
        "RCO+ of an ester",
        "CC(=O)OC",
        1,
        Electrophile,
        Hard,
        "Pearson",
    ),
    ("CO2", "O=C=O", 1, Electrophile, Hard, "Pearson"),
    ("NC+", "ClC#N", 1, Electrophile, Hard, "Pearson"),
    ("BH3", "B", 0, Electrophile, Soft, "Pearson"),
    ("RS+", "CSSC", 1, Electrophile, Soft, "Pearson"),
    ("I2", "II", 0, Electrophile, Soft, "Pearson"),
    ("Br2", "BrBr", 0, Electrophile, Soft, "Pearson"),
    ("ICN", "IC#N", 0, Electrophile, Soft, "Pearson"),
    ("HO+", "OO", 0, Electrophile, Soft, "Pearson"),
    (
        "trinitrobenzene",
        "[O-][N+](=O)c1cc(cc(c1)[N+](=O)[O-])[N+](=O)[O-]",
        4,
        Electrophile,
        Soft,
        "Pearson",
    ),
    (
        "quinone",
        "O=C1C=CC(=O)C=C1",
        2,
        Electrophile,
        Soft,
        "Pearson",
    ),
    (
        "tetracyanoethylene",
        "N#CC(C#N)=C(C#N)C#N",
        2,
        Electrophile,
        Soft,
        "Pearson",
    ),
    ("B(CH3)3", "CB(C)C", 1, Electrophile, Borderline, "Pearson"),
    ("SO2", "O=S=O", 1, Electrophile, Borderline, "Pearson"),
    ("NO+", "N#[O+]", 0, Electrophile, Borderline, "Pearson"),
];

/// The reason for a species that `reactive_sites` does not list.
const NO_SITE: &str = "reactive_sites has no site for the species, so it has no hardness";

/// The species where `hardness` differs from the source: the name, the
/// hardness that `reactive_sites` gives (`None` for no site), and the
/// reason.
const DIFFERENCES: &[(&str, Option<Hardness>, &str)] = &[
    ("H-", None, NO_SITE),
    (
        "C6H6",
        None,
        "the score of a carbon of benzene is below the lowest score that reactive_sites \
         lists",
    ),
    (
        "azide",
        Some(Hard),
        "a nitrogen with a negative charge is hard, as an amide ion is; the table has no \
         separate class for the delocalised charge of the azide ion",
    ),
    ("nitrate", None, NO_SITE),
    (
        "sulfate",
        Some(Hard),
        "every oxygen lone pair is hard; the table does not make an oxyanion with a \
         delocalised charge softer",
    ),
    ("Al(CH3)3", None, NO_SITE),
    (
        "ROSO2+",
        None,
        "the sites of a dialkyl sulfate are its methyl carbons, as leaving groups; the \
         sulfur is not a site",
    ),
    (
        "ROPO2+",
        None,
        "the sites of a trialkyl phosphate are its methyl carbons, as leaving groups; the \
         phosphorus is not a site",
    ),
    ("SO3", None, NO_SITE),
    (
        "R3C+",
        Some(Borderline),
        "Table I puts R3C+ with the hard acids, but the text of Pearson calls it a \
         borderline case from the data in solution, and class (a) from the data in the gas \
         phase. The code follows the text",
    ),
    ("NC+", None, NO_SITE),
    ("I2", None, NO_SITE),
    ("Br2", None, NO_SITE),
    ("ICN", None, NO_SITE),
    ("HO+", None, NO_SITE),
    (
        "trinitrobenzene",
        Some(Borderline),
        "an electron-poor aromatic carbon is borderline for an SNAr attack; Pearson lists \
         trinitrobenzene as a soft acid for its charge-transfer complexes",
    ),
    (
        "B(CH3)3",
        Some(Hard),
        "a boron with no hydrogen is hard; the table does not separate an alkyl borane from \
         BF3",
    ),
    ("SO2", None, NO_SITE),
    ("NO+", None, NO_SITE),
];

#[test]
fn the_hardness_agrees_with_pearson() {
    let differences: Vec<(&str, Option<Hardness>)> = SPECIES
        .iter()
        .filter_map(|&(name, input, atom, role, expected, _)| {
            let found = hardness(input, atom, role);
            (found != Some(expected)).then_some((name, found))
        })
        .collect();
    let expected: Vec<(&str, Option<Hardness>)> = DIFFERENCES
        .iter()
        .map(|&(name, found, _)| (name, found))
        .collect();
    assert_eq!(differences, expected);
}
