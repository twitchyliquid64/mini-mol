//! The `polarity` of `alkenes` against two independent references:
//!
//! - The energies of the C=C frontier orbitals from Hartree–Fock
//!   calculations, with a reference class from the textbook definition
//!   for each alkene (`data/polarity_pyscf.tsv`, made by
//!   `data/polarity_pyscf.py`).
//! - The nucleophilicity parameters N and the electrophilicity parameters E
//!   of Mayr's database of reactivity parameters
//!   (<https://www.cup.lmu.de/oc/mayr/reaktionsdatenbank/>). The database
//!   states no licence, so this file copies only a short list of values,
//!   each with the paper that it comes from.
//!
//! The polarity value is the lowest nucleophile cost minus the lowest
//! electrophile cost of the two carbons, in units of β (see `alkenes`).

use mm_algo::{Cost, PiSystems};
use mm_core::{AtomId, Molecule};
use mm_parse::smiles;
use mm_react::{Polarity, Reactant, alkenes};

const DATA: &str = include_str!("data/polarity_pyscf.tsv");

/// The limits of `Polarity` in `mm_react::alkenes`, in units of β.
const RICH: f64 = 0.5;
const POOR: f64 = -0.3;

/// One row of `data/polarity_pyscf.tsv`.
struct Row {
    name: &'static str,
    smiles: &'static str,
    /// The positions of the two carbons of the C=C in the SMILES.
    ends: (usize, usize),
    /// The class from the textbook definition, or `None` for a push-pull
    /// alkene, a vinyl ester or an enamide.
    class: Option<Polarity>,
    /// The energy of the C=C HOMO, in eV.
    homo: f64,
    /// The energy of the C=C LUMO, in eV.
    lumo: f64,
}

fn rows() -> Vec<Row> {
    let number = |field: &str| -> f64 {
        field
            .parse()
            .unwrap_or_else(|e| panic!("{field} is not a number: {e}"))
    };
    let position = |field: &str| -> usize {
        field
            .parse()
            .unwrap_or_else(|e| panic!("{field} is not a position: {e}"))
    };
    DATA.lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .map(|line| match line.split('\t').collect::<Vec<_>>()[..] {
            [name, smiles, ends, _group, class, homo, lumo, _, _] => Row {
                name,
                smiles,
                ends: ends
                    .split_once('-')
                    .map(|(a, b)| (position(a), position(b)))
                    .unwrap_or_else(|| panic!("{ends} is not a pair of positions")),
                class: match class {
                    "R" => Some(Polarity::ElectronRich),
                    "N" => Some(Polarity::Neutral),
                    "P" => Some(Polarity::ElectronPoor),
                    "-" => None,
                    other => panic!("{other} is not a class"),
                },
                homo: number(homo),
                lumo: number(lumo),
            },
            _ => panic!("the line {line:?} does not have 9 fields"),
        })
        .collect()
}

fn molecule(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

/// The polarity value and the class of one C=C.
#[derive(Debug, Clone, Copy)]
struct Found {
    value: f64,
    polarity: Polarity,
}

/// Returns the polarity value and the class of each alkene of `input`.
fn found_in(input: &str) -> Vec<((AtomId, AtomId), Found)> {
    let mol = molecule(input);
    let reactant = Reactant::new(&mol).unwrap();
    let pi = reactant.pi_systems();
    alkenes(&reactant)
        .into_iter()
        .map(|alkene| {
            let (a, b) = mol.bond(alkene.bond).ends();
            let lowest = |cost: fn(&PiSystems, AtomId) -> Cost| {
                [a.id(), b.id()]
                    .into_iter()
                    .filter_map(|atom| cost(pi, atom).energy())
                    .reduce(f64::min)
                    .unwrap_or_else(|| panic!("{input}: no cost"))
            };
            let value = lowest(PiSystems::nucleophile_cost) - lowest(PiSystems::electrophile_cost);
            let found = Found {
                value,
                polarity: alkene.polarity,
            };
            ((a.id(), b.id()), found)
        })
        .collect()
}

/// Returns the polarity value and the class of the C=C of `row`.
fn found(row: &Row) -> Found {
    let ids: Vec<AtomId> = molecule(row.smiles).atoms().map(|atom| atom.id()).collect();
    let (a, b) = (ids[row.ends.0], ids[row.ends.1]);
    found_in(row.smiles)
        .into_iter()
        .find(|&(ends, _)| ends == (a, b) || ends == (b, a))
        .map(|(_, found)| found)
        .unwrap_or_else(|| panic!("{}: the C=C is not an alkene", row.name))
}

/// Returns the ranks of `values`, from 1. Equal values get the mean of
/// their ranks.
fn ranks(values: &[f64]) -> Vec<f64> {
    values
        .iter()
        .map(|value| {
            let below = values.iter().filter(|other| *other < value).count();
            let equal = values.iter().filter(|other| *other == value).count();
            // The equal values take the ranks below + 1 to below + equal.
            below as f64 + (equal as f64 + 1.0) / 2.0
        })
        .collect()
}

/// Returns the Pearson correlation coefficient of `x` and `y`.
fn pearson(x: &[f64], y: &[f64]) -> f64 {
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let (mx, my) = (mean(x), mean(y));
    let (sxy, sxx, syy) = x
        .iter()
        .zip(y)
        .fold((0.0, 0.0, 0.0), |(sxy, sxx, syy), (a, b)| {
            let (dx, dy) = (a - mx, b - my);
            (sxy + dx * dy, sxx + dx * dx, syy + dy * dy)
        });
    sxy / (sxx * syy).sqrt()
}

/// Returns the Spearman rank correlation coefficient of the pairs.
fn spearman(pairs: &[(f64, f64)]) -> f64 {
    let (x, y): (Vec<f64>, Vec<f64>) = pairs.iter().copied().unzip();
    pearson(&ranks(&x), &ranks(&y))
}

#[test]
fn spearman_of_known_cases() {
    // The coefficient is 1 for any increasing relation and −1 for any
    // decreasing relation.
    let increasing: Vec<(f64, f64)> = (1..6).map(|x| (f64::from(x), f64::from(x).exp())).collect();
    assert!((spearman(&increasing) - 1.0).abs() < 1e-12);
    let decreasing: Vec<(f64, f64)> = (1..6).map(|x| (f64::from(x), -f64::from(x))).collect();
    assert!((spearman(&decreasing) + 1.0).abs() < 1e-12);
    // Equal values share the mean of their ranks.
    assert_eq!(ranks(&[3.0, 1.0, 3.0, 2.0]), [3.5, 1.0, 3.5, 2.0]);
}

#[test]
fn the_value_gives_the_class() {
    // The test calculates the value again from the public costs. This
    // checks that the value and the limits of this file are those of
    // `alkenes`.
    for row in rows() {
        let found = found(&row);
        let expected = match found.value {
            value if value > RICH => Polarity::ElectronRich,
            value if value < POOR => Polarity::ElectronPoor,
            _ => Polarity::Neutral,
        };
        assert_eq!(found.polarity, expected, "{}", row.name);
    }
}

/// The correlation of the polarity value with each orbital reference over
/// the rows of `data/polarity_pyscf.tsv`, as `(name, Spearman's
/// coefficient)`.
fn orbital_correlations() -> Vec<(&'static str, f64)> {
    let rows = rows();
    let values: Vec<f64> = rows.iter().map(|row| found(row).value).collect();
    let against = |reference: fn(&Row) -> f64| {
        let pairs: Vec<(f64, f64)> = values
            .iter()
            .zip(&rows)
            .map(|(&value, row)| (value, reference(row)))
            .collect();
        spearman(&pairs)
    };
    vec![
        ("mean", against(|row| (row.homo + row.lumo) / 2.0)),
        ("LUMO", against(|row| row.lumo)),
        ("HOMO", against(|row| row.homo)),
    ]
}

#[test]
fn the_value_follows_the_frontier_orbitals() {
    // An electron-rich C=C has a high HOMO and a high LUMO. The value is a
    // difference of two costs, and the reference that matches it best is
    // the mean of the two orbital energies (the negative of Mulliken's
    // electronegativity). The observed coefficients over 135 alkenes are
    // 0.92 for the mean, 0.90 for the LUMO and 0.76 for the HOMO. Each
    // limit is about 0.05 below the observed value.
    //
    // The HOMO alone gives the lowest coefficient. A conjugated hydrocarbon
    // (a diene, a styrene) has a high HOMO and also a low LUMO. Its value
    // is near 0, because the conjugation lowers both costs by the same
    // amount.
    let limits = [0.87, 0.85, 0.70];
    for ((name, found), limit) in orbital_correlations().into_iter().zip(limits) {
        assert!(found > limit, "{name}: {found:.3} is not above {limit}");
    }
}

/// The reason for the differences of the alkyl alkenes.
const GEMINAL_ALKYL: &str = "two alkyl groups on one carbon give a value of 0.72, above the \
     limit of 0.5. Alkyl groups are not π donors. Mayr's N of these alkenes (−1.0 to 2.8) is in \
     the range of the other hydrocarbons, far below the enol ethers (3.9 and above)";

/// Each alkene of `data/polarity_pyscf.tsv` whose class differs from the
/// reference class, with the class of `alkenes` and the reason.
const CLASS_DIFFERENCES: &[(&str, Polarity, &str)] = &[
    ("isobutylene", Polarity::ElectronRich, GEMINAL_ALKYL),
    ("2-methyl-1-butene", Polarity::ElectronRich, GEMINAL_ALKYL),
    ("2-methyl-2-butene", Polarity::ElectronRich, GEMINAL_ALKYL),
    (
        "tetramethylethylene",
        Polarity::ElectronRich,
        "the reason is that of the other alkyl alkenes. Its C=C HOMO (−8.50 eV) is higher than \
         that of methyl vinyl ether (−9.25 eV), so the orbitals support the class of the model. \
         But Mayr's N (−1.00) is lower than that of isobutylene (1.11), because of the steric \
         hindrance of the four methyl groups",
    ),
    (
        "1-methylcyclopentene",
        Polarity::ElectronRich,
        GEMINAL_ALKYL,
    ),
    ("1-methylcyclohexene", Polarity::ElectronRich, GEMINAL_ALKYL),
    (
        "methylenecyclopentane",
        Polarity::ElectronRich,
        GEMINAL_ALKYL,
    ),
    (
        "methylenecyclohexane",
        Polarity::ElectronRich,
        GEMINAL_ALKYL,
    ),
    ("alpha-pinene", Polarity::ElectronRich, GEMINAL_ALKYL),
    (
        "4-nitrostyrene",
        Polarity::ElectronPoor,
        "the nitro group is conjugated with the C=C through the ring, and the value is −0.43. \
         The reference class counts only a group bonded to the C=C",
    ),
    (
        "2-chloropropene",
        Polarity::ElectronRich,
        "the methyl group and the chlorine give 0.57. In the model, the π donation of the \
         chlorine is larger than its σ withdrawal. Mayr's N is −3.65, below that of propene \
         (−2.41)",
    ),
    (
        "tetrafluoroethylene",
        Polarity::ElectronPoor,
        "the σ charge of four fluorines lowers the nucleophile cost, and the value is −1.07. \
         Tetrafluoroethylene adds alkoxides and amines, so the class of the model is correct \
         in practice. The reference class puts all halogens with the neutral groups",
    ),
    (
        "methacrylonitrile",
        Polarity::Neutral,
        "the methyl group raises the value of acrylonitrile (−0.51) to −0.299, just above the \
         limit of −0.3",
    ),
];

#[test]
fn the_classes_agree_with_the_reference_classes() {
    let differences: Vec<(&str, Polarity)> = rows()
        .iter()
        .filter_map(|row| {
            let class = row.class?;
            let polarity = found(row).polarity;
            (polarity != class).then_some((row.name, polarity))
        })
        .collect();
    let expected: Vec<(&str, Polarity)> = CLASS_DIFFERENCES
        .iter()
        .map(|&(name, polarity, _)| (name, polarity))
        .collect();
    assert_eq!(differences, expected);
}

/// Mayr's nucleophilicity parameter N in dichloromethane of alkenes, enol
/// ethers, silyl enol ethers, enamines and allylsilanes, as `(name, SMILES,
/// N, source)`. The values are those of the database on 13 December 2026.
const MAYR_N: &[(&str, &str, f64, &str)] = &[
    ("propene", "C=CC", -2.41, ACR_2003),
    ("1-hexene", "C=CCCCC", -2.77, JACS_2012),
    ("cis-2-butene", "C/C=C\\C", -2.44, JACS_2001),
    ("trans-2-butene", "C/C=C/C", -2.45, ACR_2003),
    ("isobutylene", "C=C(C)C", 1.11, JACS_2001),
    ("2-methyl-1-butene", "C=C(C)CC", 1.00, ACR_2003),
    ("2-methyl-2-butene", "CC=C(C)C", 0.65, JACS_2001),
    ("tetramethylethylene", "CC(C)=C(C)C", -1.00, ACR_2003),
    ("cyclopentene", "C1=CCCC1", -1.55, ACR_2003),
    ("norbornene", "C1=CC2CCC1C2", -0.25, JACS_2012),
    ("1-methylcyclopentene", "CC1=CCCC1", 1.18, JACS_2012),
    ("1-methylcyclohexene", "CC1=CCCCC1", 0.08, JACS_2001),
    ("methylenecyclopentane", "C=C1CCCC1", 2.82, JACS_2001),
    ("methylenecyclohexane", "C=C1CCCCC1", 1.16, JACS_2012),
    ("2-chloropropene", "C=C(Cl)C", -3.65, JACS_2012),
    ("styrene", "C=Cc1ccccc1", 0.78, JACS_2001),
    ("alpha-methylstyrene", "C=C(C)c1ccccc1", 2.35, ACR_2003),
    (
        "trans-beta-methylstyrene",
        "C/C=C/c1ccccc1",
        -0.49,
        JACS_2012,
    ),
    ("butadiene", "C=CC=C", -0.87, ACR_2003),
    ("isoprene", "C=C(C)C=C", 1.10, JACS_2001),
    ("2,3-dimethylbutadiene", "C=C(C)C(C)=C", 1.17, ACR_2003),
    ("cyclopentadiene", "C1=CCC=C1", 2.30, ACR_2003),
    ("1,3-cyclohexadiene", "C1=CCCC=C1", 0.67, ACR_2003),
    ("allyltrimethylsilane", "C=CC[Si](C)(C)C", 1.68, JACS_2012),
    (
        "methallyltrimethylsilane",
        "C=C(C)C[Si](C)(C)C",
        4.41,
        JACS_2001,
    ),
    ("ethyl vinyl ether", "C=COCC", 3.92, ACR_2003),
    ("2,3-dihydrofuran", "C1=COCC1", 4.37, EJOC_2004B),
    ("1,1-diethoxyethene", "C=C(OCC)OCC", 9.81, EJOC_2004A),
    (
        "2-(trimethylsiloxy)propene",
        "C=C(C)O[Si](C)(C)C",
        5.41,
        JACS_2001,
    ),
    (
        "1-(trimethylsiloxy)cyclopentene",
        "C[Si](C)(C)OC1=CCCC1",
        6.57,
        JACS_2001,
    ),
    (
        "1-(trimethylsiloxy)cyclohexene",
        "C[Si](C)(C)OC1=CCCCC1",
        5.21,
        JACS_2001,
    ),
    (
        "1-methoxy-2-methyl-1-(trimethylsiloxy)propene",
        "CC(C)=C(OC)O[Si](C)(C)C",
        9.00,
        JACS_2001,
    ),
    (
        "N-vinylcarbazole",
        "C=Cn1c2ccccc2c2ccccc21",
        5.02,
        MACRO_2002,
    ),
    (
        "alpha-(N-morpholino)styrene",
        "C=C(N1CCOCC1)c1ccccc1",
        9.96,
        CHEM_2003,
    ),
    ("morpholinoisobutylene", "CC(C)=CN1CCOCC1", 10.04, CHEM_2003),
    (
        "1-(N-morpholino)cyclohexene",
        "C1CCC(=CC1)N1CCOCC1",
        11.40,
        JACS_2001,
    ),
    (
        "(E)-1-(N-morpholino)propene",
        "C/C=C/N1CCOCC1",
        12.06,
        CHEM_2003,
    ),
    (
        "1-(N-piperidino)cyclohexene",
        "C1CCC(=CC1)N1CCCCC1",
        13.36,
        JACS_2001,
    ),
    (
        "1-(N-pyrrolidino)cyclohexene",
        "C1CCC(=CC1)N1CCCC1",
        14.91,
        CHEM_2003,
    ),
    (
        "1-(N-pyrrolidino)cyclopentene",
        "C1CC(=CC1)N1CCCC1",
        15.91,
        CHEM_2003,
    ),
];

/// Mayr's electrophilicity parameter E of Michael acceptors, as `(name,
/// SMILES, E, source)`. The values were measured in DMSO.
const MAYR_E: &[(&str, &str, f64, &str)] = &[
    ("methyl vinyl ketone", "C=CC(C)=O", -16.76, JACS_2017),
    ("phenyl vinyl ketone", "C=CC(=O)c1ccccc1", -15.25, JACS_2017),
    ("benzalacetone", "CC(=O)/C=C/c1ccccc1", -23.01, JACS_2017),
    ("cyclopentenone", "O=C1CCC=C1", -20.60, SCI_2021),
    ("cyclohexenone", "O=C1CCCC=C1", -22.10, SCI_2021),
    ("cycloheptenone", "O=C1CCCCC=C1", -22.00, SCI_2021),
    ("2-methylcyclohexenone", "CC1=CCCCC1=O", -27.50, SCI_2021),
    ("3-methylcyclohexenone", "CC1=CC(=O)CCC1", -29.60, SCI_2021),
    ("furan-2(5H)-one", "O=C1OCC=C1", -20.70, SCI_2021),
    ("methyl acrylate", "C=CC(=O)OC", -18.84, JACS_2017),
    ("ethyl acrylate", "C=CC(=O)OCC", -19.07, JACS_2017),
    (
        "tert-butyl acrylate",
        "C=CC(=O)OC(C)(C)C",
        -20.22,
        JACS_2017,
    ),
    ("ethyl methacrylate", "C=C(C)C(=O)OCC", -22.77, JACS_2017),
    ("ethyl crotonate", "C/C=C/C(=O)OCC", -23.59, JACS_2017),
    (
        "ethyl cinnamate",
        "CCOC(=O)/C=C/c1ccccc1",
        -24.52,
        JACS_2017,
    ),
    ("N,N-dimethylacrylamide", "C=CC(=O)N(C)C", -23.54, JACS_2017),
    (
        "diethyl fumarate",
        "CCOC(=O)/C=C/C(=O)OCC",
        -17.79,
        EJOC_2013,
    ),
    (
        "diethyl maleate",
        "CCOC(=O)/C=C\\C(=O)OCC",
        -19.49,
        EJOC_2013,
    ),
    ("maleic anhydride", "O=C1OC(=O)C=C1", -11.31, EJOC_2013),
    ("N-methylmaleimide", "CN1C(=O)C=CC1=O", -14.07, EJOC_2013),
    ("acrylonitrile", "C=CC#N", -19.05, JACS_2017),
    ("cinnamonitrile", "N#C/C=C/c1ccccc1", -24.60, JACS_2017),
    ("fumaronitrile", "N#C/C=C/C#N", -15.71, EJOC_2013),
    (
        "phenyl vinyl sulfone",
        "C=CS(=O)(=O)c1ccccc1",
        -18.36,
        JACS_2017,
    ),
    (
        "ethenesulfonyl fluoride",
        "C=CS(=O)(=O)F",
        -12.09,
        ANIE_2016,
    ),
];

// The sources, as the database gives them.
const JACS_2001: &str = "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y";
const ACR_2003: &str = "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c";
const JACS_2012: &str = "J. Am. Chem. Soc. 2012, 134, 13902, doi:10.1021/ja306522b";
const CHEM_2003: &str = "Chem. Eur. J., doi:10.1002/chem.200204666";
const EJOC_2004A: &str = "Eur. J. Org. Chem., doi:10.1002/ejoc.200400134";
const EJOC_2004B: &str = "Eur. J. Org. Chem., doi:10.1002/ejoc.200400706";
const MACRO_2002: &str = "Macromolecules, doi:10.1021/ma020306l";
const JACS_2017: &str = "J. Am. Chem. Soc., doi:10.1021/jacs.7b05106";
const EJOC_2013: &str = "Eur. J. Org. Chem., doi:10.1002/ejoc.201301779";
const SCI_2021: &str = "Chem. Sci., doi:10.1039/D0SC06628A";
const ANIE_2016: &str = "Angew. Chem. Int. Ed., doi:10.1002/anie.201601875";

/// Returns the pairs of the polarity value and the Mayr parameter. The
/// value is that of the alkene with the highest value if `richest`, and
/// of the alkene with the lowest value otherwise.
fn mayr_pairs(table: &[(&str, &str, f64, &str)], richest: bool) -> Vec<(f64, f64)> {
    table
        .iter()
        .map(|&(name, input, parameter, _)| {
            let values = found_in(input).into_iter().map(|(_, found)| found.value);
            let value = if richest {
                values.reduce(f64::max)
            } else {
                values.reduce(f64::min)
            };
            (
                value.unwrap_or_else(|| panic!("{name}: no alkene")),
                parameter,
            )
        })
        .collect()
}

#[test]
fn the_value_follows_mayr_nucleophilicity() {
    // The value of a molecule is that of its richest C=C. The observed
    // coefficient over 40 nucleophiles is 0.72. Mayr's N also depends on
    // the steric hindrance of the attack and on the hyperconjugation in
    // the carbocation, which the value does not include: tetramethylethylene
    // (N = −1.00) is less reactive than isobutylene (N = 1.11), and
    // methallyltrimethylsilane (N = 4.41) is as reactive as an enol ether,
    // but the value is that of a monosubstituted alkene.
    let found = spearman(&mayr_pairs(MAYR_N, true));
    assert!(found > 0.65, "{found:.3} is not above 0.65");
}

#[test]
fn the_value_follows_mayr_electrophilicity() {
    // A higher E means a better electrophile, so the coefficient is
    // negative. The value of a molecule is that of its poorest C=C. The
    // observed coefficient over 25 Michael acceptors is −0.63. The value
    // does not include the steric hindrance of a group on the β carbon:
    // ethyl crotonate (E = −23.6) is much less reactive than ethyl acrylate
    // (E = −19.1), but its value is almost the same (−0.81 and −0.83). The
    // value also makes a nitrile a weaker acceptor than an ester, while E
    // of acrylonitrile and of ethyl acrylate are the same.
    let found = spearman(&mayr_pairs(MAYR_E, false));
    assert!(found < -0.55, "{found:.3} is not below −0.55");
}
