//! Compares `anti_hydrogen` of the β carbons of `leaving_groups` with the
//! value that 3D conformers from RDKit and MMFF94 give
//! (`tests/data/anti_hydrogen_conformers.tsv`, made by
//! `tests/data/anti_hydrogen_conformers.py`).

use std::collections::BTreeSet;

use mm_parse::smiles;
use mm_react::{AntiHydrogen, Reactant, leaving_groups};

const DATA: &str = include_str!("data/anti_hydrogen_conformers.tsv");

/// Each molecule where `anti_hydrogen` differs from the conformers: its
/// name, the β carbons of mini-mol, and the reason. The energies are MMFF94
/// energies in kcal/mol, from the fourth field of the data file. The window
/// of the data file is 4 kcal/mol.
///
/// The differences have two causes.
///
/// - The rule of mini-mol gives `Present` for a β carbon with two
///   hydrogens, and for a hydrogen trans to the leaving group on a ring.
///   The rule is correct only if the ring can flip and put the leaving
///   group axial. A large
///   group (tert-butyl, the groups of menthol) or a trans ring fusion holds
///   the leaving group equatorial, and the conformer with an axial leaving
///   group or a twist form is above the window. This is the slow E2
///   reaction of trans-4-tert-butylcyclohexyl tosylate and of a
///   3-beta-cholestanyl group in textbooks.
/// - Norbornane cannot turn its bonds. Its exo hydrogens are syn-periplanar
///   to an exo group, and the others are near 120 degrees. No β hydrogen of
///   a 2-norbornyl group is anti-periplanar to the leaving group.
///
/// `tests/data/conformers_xtb.tsv` checks four of these energies with
/// GFN2-xTB: trans-4-tert-butylcyclohexyl bromide 5.3, menthyl chloride
/// 4.4, cis-decalin-1-yl bromide 4.2 and 3-beta-chloro-5-alpha-cholestane
/// 10.1. Each is above the window, as in MMFF94.
const DIFFERENCES: &[(&str, &str, &str)] = &[
    (
        "trans-4-tert-butylcyclohexyl bromide",
        "1-0-10:P 1-0-2:P",
        "The tert-butyl group holds the bromine equatorial. An \
         anti-periplanar structure is 6.0 above the lowest conformer.",
    ),
    (
        "trans-4-tert-butylcyclohexyl tosylate",
        "11-10-12:P 11-10-20:P",
        "The tert-butyl group holds the tosylate equatorial. An \
         anti-periplanar structure is 5.8 above the lowest conformer.",
    ),
    (
        "menthyl chloride",
        "9-10-3:A 9-10-8:P",
        "The chlorine, the isopropyl group and the methyl group are \
         equatorial in the lowest conformer. The CH2 (atom 8) has an \
         anti-periplanar hydrogen only when all three are axial, 5.0 above.",
    ),
    (
        "menthyl tosylate",
        "9-10-3:A 9-10-8:P",
        "The reason is the same as for menthyl chloride. The structure is 4.2 \
         above the lowest conformer.",
    ),
    (
        "cis-3-methylcyclohexyl bromide",
        "5-6-4:P 5-6-7:P",
        "The bromine and the methyl group are equatorial in the lowest \
         conformer. When the bromine is axial, the methyl group is axial on \
         the same face. For the CH2 between them (atom 7), the best \
         anti-periplanar structure is 7.8 above. For atom 4 it is 3.4.",
    ),
    (
        "trans-2-bromo-5-tert-butyl-1,1-dimethylcyclohexane",
        "11-12-10:P",
        "The tert-butyl group holds the bromine equatorial. An \
         anti-periplanar structure is 8.2 above the lowest conformer.",
    ),
    (
        "trans-decalin-2-yl bromide, Br trans to H-8a",
        "1-0-10:P 1-0-2:P",
        "A trans-decalin cannot change its chairs, and the bromine is \
         equatorial. An anti-periplanar structure is a twist form, 6.6 and \
         8.6 above the lowest conformer.",
    ),
    (
        "cis-decalin-2-yl bromide, Br trans to H-8a",
        "1-0-10:P 1-0-2:P",
        "The bromine is equatorial in the lowest conformer. In the other \
         chair form of the cis-decalin, the axial bromine is on the face of \
         the second ring. An anti-periplanar structure is 6.5 and 10.3 above.",
    ),
    (
        "cis-decalin-1-yl bromide, Br trans to H-8a",
        "1-0-10:P 1-0-2:P",
        "The bromine is equatorial in the lowest conformer. The other chair \
         form of the cis-decalin, with an axial bromine, is 5.0 above.",
    ),
    (
        "trans-decalin-1-yl bromide, Br cis to H-8a",
        "1-0-10:A 1-0-2:P",
        "A trans-decalin cannot change its chairs, and the bromine is \
         equatorial. For the CH2 (atom 2), an anti-periplanar structure is a \
         twist form, 5.0 above the lowest conformer.",
    ),
    (
        "3-beta-chloro-5-alpha-cholestane",
        "17-18-16:P 17-18-19:P",
        "The trans ring fusions of the steroid hold the 3-beta chlorine \
         equatorial. An anti-periplanar structure is 8.5 and 15.2 above the \
         lowest conformer.",
    ),
    (
        "5-alpha-cholestan-3-beta-yl tosylate",
        "17-18-16:P 17-18-29:P",
        "The reason is the same as for 3-beta-chloro-5-alpha-cholestane. An \
         anti-periplanar structure is 7.3 and 11.8 above.",
    ),
    (
        "exo-2-norbornyl bromide",
        "1-0-2:P 1-0-6:A",
        "Norbornane cannot turn its bonds. The CH2 (atom 2) has one hydrogen \
         syn-periplanar and one near 120 degrees. Its rule gives `Present`.",
    ),
    (
        "endo-2-norbornyl bromide",
        "1-0-2:P 1-0-6:P",
        "Norbornane cannot turn its bonds. The CH2 (atom 2) and the \
         bridgehead (atom 6) have no anti-periplanar hydrogen. The hydrogen \
         of the bridgehead is trans to the bromine on the ring of 5 atoms, \
         so the rule gives `Present`.",
    ),
    (
        "exo-2-norbornyl tosylate",
        "11-10-12:P 11-10-16:A",
        "The reason is the same as for exo-2-norbornyl bromide.",
    ),
    (
        "endo-2-norbornyl tosylate",
        "11-10-12:P 11-10-16:P",
        "The reason is the same as for endo-2-norbornyl bromide.",
    ),
    (
        "exo-3-methyl-endo-2-norbornyl bromide",
        "7-8-1:A 7-8-5:P",
        "The reason for the bridgehead (atom 5) is the same as for \
         endo-2-norbornyl bromide.",
    ),
    (
        "endo-3-methyl-endo-2-norbornyl bromide",
        "7-8-1:P 7-8-5:P",
        "The exo hydrogen on C3 (atom 1) is trans to the endo bromine, but \
         it is near 120 degrees from it. The reason for the bridgehead \
         (atom 5) is the same as for endo-2-norbornyl bromide.",
    ),
];

/// Returns the β carbons of `input` in the format of the data file. Only
/// the leaving groups in `groups` are kept: each item is "c-x-".
fn mine(input: &str, groups: &BTreeSet<&str>) -> String {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    let mut items: Vec<String> = leaving_groups(&Reactant::new(&mol).unwrap())
        .iter()
        .filter(|group| {
            let prefix = format!("{}-{}-", group.carbon.index(), group.atom.index());
            groups.contains(prefix.as_str())
        })
        .flat_map(|group| {
            let (carbon, atom) = (group.carbon.index(), group.atom.index());
            group.beta.iter().map(move |beta| {
                let code = match beta.anti_hydrogen {
                    AntiHydrogen::Present => 'P',
                    AntiHydrogen::Absent => 'A',
                    AntiHydrogen::Unknown => 'U',
                };
                format!("{carbon}-{atom}-{}:{code}", beta.atom.index())
            })
        })
        .collect();
    items.sort();
    items.join(" ")
}

#[test]
fn anti_hydrogen_agrees_with_conformers() {
    let found: Vec<(&str, &str, String, &str)> = DATA
        .lines()
        .filter(|line| !line.starts_with('#'))
        .filter_map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let (name, input, theirs) = (fields[0], fields[1], fields[2]);
            // The prefix "c-x-" of each item, with the length of "c-x-".
            let groups: BTreeSet<&str> = theirs
                .split_whitespace()
                .map(|item| {
                    let second = item
                        .match_indices('-')
                        .nth(1)
                        .map(|(at, _)| at)
                        .expect("an item has the form c-x-b:code");
                    &item[..=second]
                })
                .collect();
            let ours = mine(input, &groups);
            (ours != theirs).then_some((name, input, ours, theirs))
        })
        .collect();
    let unexpected: Vec<String> = found
        .iter()
        .filter(|(name, _, ours, _)| {
            !DIFFERENCES
                .iter()
                .any(|&(n, m, _)| (n, m) == (*name, ours.as_str()))
        })
        .map(|(name, input, ours, theirs)| {
            format!("{name}\t{input}\tmm-react [{ours}]\tconformers [{theirs}]")
        })
        .collect();
    let stale: Vec<&str> = DIFFERENCES
        .iter()
        .filter(|&&(n, m, _)| {
            !found
                .iter()
                .any(|(name, _, ours, _)| (n, m) == (*name, ours.as_str()))
        })
        .map(|&(n, _, _)| n)
        .collect();
    assert!(
        unexpected.is_empty() && stale.is_empty(),
        "{} unexpected differences:\n{}\nstale entries: {stale:?}",
        unexpected.len(),
        unexpected.join("\n")
    );
}
