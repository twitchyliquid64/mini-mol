//! `substituents` against the Hammett constants of Hansch, Leo and Taft
//! (Chem. Rev. 1991, 91, 165). The data and its source are in
//! `data/hammett.tsv`.

use mm_parse::smiles;
use mm_react::{Directs, Reactant, RingEffect, substituents};

const TABLE: &str = include_str!("data/hammett.tsv");

/// One row of `data/hammett.tsv`.
struct Row {
    name: &'static str,
    smiles: &'static str,
    sigma_m: f64,
    sigma_p: f64,
    sigma_p_plus: Option<f64>,
    resonance: f64,
}

impl Row {
    /// The constant that orders the effects: σp+ if the source gives it,
    /// otherwise σp.
    fn sigma(&self) -> f64 {
        self.sigma_p_plus.unwrap_or(self.sigma_p)
    }
}

fn rows() -> Vec<Row> {
    let number = |field: &str| -> f64 {
        field
            .parse()
            .unwrap_or_else(|e| panic!("{field} is not a number: {e}"))
    };
    TABLE
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .map(|line| match line.split('\t').collect::<Vec<_>>()[..] {
            [name, smiles, sigma_m, sigma_p, sigma_p_plus, resonance] => Row {
                name,
                smiles,
                sigma_m: number(sigma_m),
                sigma_p: number(sigma_p),
                sigma_p_plus: (sigma_p_plus != "-").then(|| number(sigma_p_plus)),
                resonance: number(resonance),
            },
            _ => panic!("the line {line:?} does not have 6 fields"),
        })
        .collect()
}

/// The effect and the direction of the first substituent of the SMILES of
/// `row`, or `None` if the group is not in the table of `substituents`.
fn table(row: &Row) -> Option<(RingEffect, Directs)> {
    let mol = smiles::parse(row.smiles)
        .unwrap_or_else(|e| panic!("{}: {e}", row.smiles))
        .into_molecule();
    substituents(&Reactant::new(&mol).unwrap())
        .first()
        .map(|found| (found.effect, found.directs))
}

/// The rows that `substituents` does not find, because the group is not
/// in its table.
const NOT_IN_TABLE: &[&str] = &["SMe", "SH", "C#CH", "CH2Cl", "CO2-", "SO3-", "NO"];

#[test]
fn the_groups_not_in_the_table_are_known() {
    let missing: Vec<&str> = rows()
        .iter()
        .filter(|row| table(row).is_none())
        .map(|row| row.name)
        .collect();
    assert_eq!(missing, NOT_IN_TABLE);
}

/// The reason for an inversion between a moderately activating group with
/// no σp+ and the weakly activating groups.
const NO_SIGMA_P_PLUS: &str = "Table V gives no σp+ for NHCHO. Its σp (0.00) does not include the \
     extra resonance with a positive charge that σp+ of the other rows includes";

/// The reason for the inversions between an ester oxygen and the alkyl
/// groups.
const ESTER_OXYGEN: &str = "an ester oxygen is a weak donor: σp+ of OCOMe (−0.19) is between \
     those of the alkyl groups and those of the vinyl and phenyl groups. Textbooks put it with the amide \
     nitrogen as moderately activating";

/// The reason for the inversions between the strongly and the moderately
/// deactivating groups.
const NO_PI_ACCEPTOR: &str = "NMe3+, NH3+, CF3 and CCl3 have no π acceptor, so σp+ (or σp) has \
     only the field effect. A C=O, a nitrile and a sulfonyl group also take electrons by \
     resonance, which σp+ adds. Textbooks class the four groups as strongly deactivating from \
     their large σm";

/// The pairs of rows where the more activating group has the higher
/// constant, as `(lower constant, higher constant, reason)`.
const INVERSIONS: &[(&str, &str, &str)] = &[
    ("Me", "NHCHO", NO_SIGMA_P_PLUS),
    ("Et", "NHCHO", NO_SIGMA_P_PLUS),
    ("iPr", "NHCHO", NO_SIGMA_P_PLUS),
    ("tBu", "NHCHO", NO_SIGMA_P_PLUS),
    ("CH=CH2", "NHCHO", NO_SIGMA_P_PLUS),
    ("Ph", "NHCHO", NO_SIGMA_P_PLUS),
    ("F", "NHCHO", NO_SIGMA_P_PLUS),
    ("Me", "OCOMe", ESTER_OXYGEN),
    ("Et", "OCOMe", ESTER_OXYGEN),
    ("iPr", "OCOMe", ESTER_OXYGEN),
    ("tBu", "OCOMe", ESTER_OXYGEN),
    ("NMe3+", "CHO", NO_PI_ACCEPTOR),
    ("NMe3+", "COMe", NO_PI_ACCEPTOR),
    ("NMe3+", "COOH", NO_PI_ACCEPTOR),
    ("NMe3+", "COOMe", NO_PI_ACCEPTOR),
    ("NMe3+", "COOEt", NO_PI_ACCEPTOR),
    ("NMe3+", "COCl", NO_PI_ACCEPTOR),
    ("NMe3+", "CN", NO_PI_ACCEPTOR),
    ("NMe3+", "SO2Me", NO_PI_ACCEPTOR),
    ("NMe3+", "SO2NH2", NO_PI_ACCEPTOR),
    ("NH3+", "CHO", NO_PI_ACCEPTOR),
    ("NH3+", "COCl", NO_PI_ACCEPTOR),
    ("NH3+", "CN", NO_PI_ACCEPTOR),
    ("NH3+", "SO2Me", NO_PI_ACCEPTOR),
    ("CF3", "CHO", NO_PI_ACCEPTOR),
    ("CF3", "COCl", NO_PI_ACCEPTOR),
    ("CF3", "CN", NO_PI_ACCEPTOR),
    ("CF3", "SO2Me", NO_PI_ACCEPTOR),
    ("CCl3", "CHO", NO_PI_ACCEPTOR),
    ("CCl3", "COMe", NO_PI_ACCEPTOR),
    ("CCl3", "COOMe", NO_PI_ACCEPTOR),
    ("CCl3", "COOEt", NO_PI_ACCEPTOR),
    ("CCl3", "COCl", NO_PI_ACCEPTOR),
    ("CCl3", "CN", NO_PI_ACCEPTOR),
    ("CCl3", "SO2Me", NO_PI_ACCEPTOR),
    ("CCl3", "SO2NH2", NO_PI_ACCEPTOR),
];

#[test]
fn the_effect_increases_with_sigma() {
    // A pair is an inversion if the group with the lower constant is less
    // activating. Two equal constants are not an inversion.
    let rows = rows();
    let found: Vec<(&Row, RingEffect)> = rows
        .iter()
        .filter_map(|row| table(row).map(|(effect, _)| (row, effect)))
        .collect();
    let mut inversions: Vec<(&str, &str)> = found
        .iter()
        .flat_map(|&(low, low_effect)| {
            found
                .iter()
                .filter(move |&&(high, high_effect)| {
                    low.sigma() < high.sigma() && low_effect > high_effect
                })
                .map(move |&(high, _)| (low.name, high.name))
        })
        .collect();
    let mut expected: Vec<(&str, &str)> = INVERSIONS
        .iter()
        .map(|&(low, high, _)| (low, high))
        .collect();
    inversions.sort_unstable();
    expected.sort_unstable();
    assert_eq!(inversions, expected);
}

/// The rows where the direction of the table does not follow the sign of
/// the resonance parameter R, with the reason.
const DIRECTION_DIFFERENCES: &[(&str, &str)] = &[
    (
        "NMe3+",
        "the group directs meta by its field effect (F = 0.86); it has no π acceptor, and R \
         is −0.04",
    ),
    (
        "NH3+",
        "the group directs meta by its field effect (F = 0.92); it has no π acceptor, and R \
         is −0.32",
    ),
];

#[test]
fn a_meta_director_takes_electrons_by_resonance() {
    // The criterion: a group directs meta if the Swain–Lupton resonance
    // parameter R of Table I is greater than 0. Such a group takes π
    // electrons from the ring, which destabilises the cation of an ortho or
    // para attack most. A group with R < 0 gives π electrons and directs
    // ortho and para. R is used because every row of Table I has it, while
    // σp+ is missing for some rows.
    let differences: Vec<&str> = rows()
        .iter()
        .filter_map(|row| {
            let (_, directs) = table(row)?;
            let meta = row.resonance > 0.0;
            (meta != (directs == Directs::Meta)).then_some(row.name)
        })
        .collect();
    let expected: Vec<&str> = DIRECTION_DIFFERENCES
        .iter()
        .map(|&(name, _)| name)
        .collect();
    assert_eq!(differences, expected);
}

#[test]
fn sigma_p_plus_and_sigma_m_give_the_same_meta_directors() {
    // A second criterion, σp+ > σm (σp > σm if there is no σp+), finds
    // the same two differences as R > 0.
    let differences: Vec<&str> = rows()
        .iter()
        .filter_map(|row| {
            let (_, directs) = table(row)?;
            let meta = row.sigma() > row.sigma_m;
            (meta != (directs == Directs::Meta)).then_some(row.name)
        })
        .collect();
    let expected: Vec<&str> = DIRECTION_DIFFERENCES
        .iter()
        .map(|&(name, _)| name)
        .collect();
    assert_eq!(differences, expected);
}
