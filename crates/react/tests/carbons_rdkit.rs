//! Compares `carbons` with an independent classification made from the
//! RDKit graph, and the bridgeheads with those of RDKit
//! (`tests/data/carbons_rdkit.tsv`, made by `tests/data/carbons_rdkit.py`).

use std::collections::BTreeSet;

use mm_parse::smiles;
use mm_react::{Adjacent, Carbon, Reactant, carbons};

const DATA: &str = include_str!("data/carbons_rdkit.tsv");

/// Each molecule where the class of a carbon differs from the RDKit
/// classification: its name, the codes of mini-mol for the atoms that
/// differ, and the reason. Each difference comes from the aromaticity
/// model: a carbon of a ring that is aromatic in mini-mol and not in RDKit
/// is aryl and not vinylic, and a saturated carbon next to it is benzylic
/// and not allylic. The tests of mm-descriptors list the same rings.
const DIFFERENCES: &[(&str, &str, &str)] = &[
    (
        "piroxicam",
        "2:A 12:A",
        "Hückel's rule in mini-mol gives the sulfone sulfur of the \
         benzothiazine ring no π electrons, and the ring has six. RDKit does \
         not make a ring with a sulfone aromatic.",
    ),
    (
        "meloxicam",
        "2:A 12:A",
        "The reason is the same as for piroxicam.",
    ),
    (
        "heme b",
        "0:S1b 1:A 2:A 3:S2b 29:A 30:S1b 31:A",
        "The reason is the same as for porphine.",
    ),
    (
        "chlorophyll fragment porphine",
        "0:A 1:A 10:A 11:A",
        "The reason is the same as for porphine.",
    ),
    (
        "porphine",
        "0:A 1:A 10:A 11:A",
        "Hückel's rule in mini-mol makes each of the four pyrrole rings of a \
         porphyrin aromatic. RDKit makes the macrocycle and two of the pyrrole \
         rings aromatic. The β carbons of the other two pyrrole rings are not \
         aromatic in RDKit.",
    ),
    (
        "arsole",
        "2:A 3:A 4:A 5:A",
        "Hückel's rule in mini-mol counts the lone pair of the arsenic, as for \
         the nitrogen of pyrrole. RDKit does not make a ring with a trivalent \
         arsenic aromatic.",
    ),
];

/// Each molecule where the bridgeheads differ from those of RDKit: its
/// name, the bridgeheads of mini-mol, and the reason.
const BRIDGEHEAD_DIFFERENCES: &[(&str, &str, &str)] = &[];

/// One molecule of the data file.
struct Case {
    name: &'static str,
    smiles: &'static str,
    /// The code of each carbon, by position.
    codes: Vec<(usize, &'static str)>,
    /// The saturated carbons that RDKit finds as bridgeheads.
    bridgeheads: BTreeSet<usize>,
    /// The spiro atoms of RDKit.
    spiro: BTreeSet<usize>,
}

fn cases() -> impl Iterator<Item = Case> {
    DATA.lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let mut fields = line.split('\t');
            let mut next = || fields.next().expect("five fields on each line");
            let (name, smiles, codes, bridgeheads, spiro) =
                (next(), next(), next(), next(), next());
            Case {
                name,
                smiles,
                codes: codes
                    .split_whitespace()
                    .map(|item| {
                        let (at, code) = item.split_once(':').expect("an item is position:code");
                        (at.parse().expect("a position"), code)
                    })
                    .collect(),
                bridgeheads: positions(bridgeheads),
                spiro: positions(spiro),
            }
        })
}

/// Returns the positions in `field`, which are separated by spaces.
fn positions(field: &str) -> BTreeSet<usize> {
    field
        .split_whitespace()
        .map(|at| at.parse().expect("a position"))
        .collect()
}

/// Returns the code of `carbon` in the format of the data file.
fn code(carbon: Carbon) -> String {
    match carbon {
        Carbon::Alkynyl => "Y".to_string(),
        Carbon::Aryl => "A".to_string(),
        Carbon::Heteroatom => "H".to_string(),
        Carbon::Vinylic => "V".to_string(),
        Carbon::Saturated(saturated) => {
            let letters: String = [
                (Adjacent::ALLYLIC, 'a'),
                (Adjacent::BENZYLIC, 'b'),
                (Adjacent::PROPARGYLIC, 'p'),
                (Adjacent::CARBONYL, 'c'),
                (Adjacent::HETEROATOM, 'h'),
            ]
            .into_iter()
            .filter(|&(member, _)| saturated.adjacent.contains(member))
            .map(|(_, letter)| letter)
            .collect();
            format!("S{}{letters}", saturated.substitution as u8)
        }
    }
}

/// Returns the positions of `set`, separated by spaces.
fn text(set: &BTreeSet<usize>) -> String {
    set.iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(" ")
}

/// Returns the environment of each atom of `input`.
fn environments(input: &str) -> Vec<Option<Carbon>> {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    carbons(&Reactant::new(&mol).unwrap_or_else(|e| panic!("{input}: {e}"))).into_values()
}

/// Checks the differences in `found` against `listed`. Each item of `found`
/// is a name, a SMILES, the value of mini-mol and the value of RDKit. Fails
/// if a difference is not listed, or if a listed difference no longer
/// occurs.
fn check(listed: &[(&str, &str, &str)], found: &[(&str, &str, String, String)]) {
    let unexpected: Vec<String> = found
        .iter()
        .filter(|(name, _, mine, _)| {
            !listed
                .iter()
                .any(|&(n, m, _)| (n, m) == (*name, mine.as_str()))
        })
        .map(|(name, input, mine, rdkit)| {
            format!("{name}\t{input}\tmm-react [{mine}]\tRDKit [{rdkit}]")
        })
        .collect();
    let stale: Vec<_> = listed
        .iter()
        .filter(|&&(n, m, _)| {
            !found
                .iter()
                .any(|(name, _, mine, _)| (n, m) == (*name, mine.as_str()))
        })
        .collect();
    assert!(
        unexpected.is_empty() && stale.is_empty(),
        "{} unexpected differences:\n{}\nstale entries: {stale:?}",
        unexpected.len(),
        unexpected.join("\n")
    );
}

#[test]
fn carbon_classes_agree_with_rdkit() {
    let found: Vec<(&str, &str, String, String)> = cases()
        .filter_map(|case| {
            let mine = environments(case.smiles);
            let (ours, theirs): (Vec<String>, Vec<String>) = case
                .codes
                .iter()
                .filter_map(|&(at, rdkit)| {
                    let ours = mine[at].map_or_else(|| "none".to_string(), code);
                    (ours != rdkit).then(|| (format!("{at}:{ours}"), format!("{at}:{rdkit}")))
                })
                .unzip();
            (!ours.is_empty()).then(|| (case.name, case.smiles, ours.join(" "), theirs.join(" ")))
        })
        .collect();
    check(DIFFERENCES, &found);
}

#[test]
fn the_data_has_pure_spiro_atoms() {
    // The check of the spiro atoms needs molecules with a spiro atom that
    // is not also a bridgehead.
    let pure = cases()
        .filter(|case| case.spiro.iter().any(|at| !case.bridgeheads.contains(at)))
        .count();
    assert!(pure >= 10, "{pure} molecules with a pure spiro atom");
}

#[test]
fn bridgeheads_agree_with_rdkit() {
    let found: Vec<(&str, &str, String, String)> = cases()
        .filter_map(|case| {
            let mine: BTreeSet<usize> = environments(case.smiles)
                .iter()
                .enumerate()
                .filter(|(_, carbon)| {
                    carbon
                        .and_then(Carbon::saturated)
                        .is_some_and(|saturated| saturated.bridgehead)
                })
                .map(|(at, _)| at)
                .collect();
            // RDKit makes an atom a spiro atom if two of its rings share only
            // that atom. In a cage, such as that of morphine, an atom can also
            // be an end of a path that two other rings share. RDKit then
            // lists it as a bridgehead and as a spiro atom. Only a spiro atom
            // that is not also a bridgehead of RDKit must not be a bridgehead.
            let spiro = mine
                .iter()
                .any(|at| case.spiro.contains(at) && !case.bridgeheads.contains(at));
            (spiro || mine != case.bridgeheads)
                .then(|| (case.name, case.smiles, text(&mine), text(&case.bridgeheads)))
        })
        .collect();
    check(BRIDGEHEAD_DIFFERENCES, &found);
}
