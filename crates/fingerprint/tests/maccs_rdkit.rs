//! Compares the MACCS keys with those that RDKit gives, from
//! `data/maccs_rdkit.tsv`. `data/maccs_rdkit.py` makes the file.

use std::collections::{BTreeMap, BTreeSet};

use mm_fingerprint::{Prepared, maccs};

const TABLE: &str = include_str!("data/maccs_rdkit.tsv");

/// The cases where mm-fingerprint and RDKit give different keys because
/// their models are different: the name of the molecule, the keys that
/// differ, and the reason.
const DIFFERENCES: &[(&str, &[u32], &str)] = &[
    (
        "azulene",
        &[125],
        "Hückel's rule here makes the bond between the rings aromatic, so both rings \
         have only aromatic bonds. In RDKit that bond is not aromatic, so no ring has \
         only aromatic bonds.",
    ),
    (
        "azulene kekule",
        &[125],
        "The reason is the same as for azulene.",
    ),
    (
        "guaiazulene",
        &[125, 144],
        "The reason for key 125 is the same as for azulene. Key 144 (`*!:*:*!:*`) \
         needs a bond that is not aromatic in the ring system, which only RDKit has.",
    ),
    (
        "riboflavin",
        &[125],
        "Hückel's rule here makes one more bond of the isoalloxazine aromatic than \
         RDKit does, so one more ring has only aromatic bonds.",
    ),
    (
        "porphine",
        &[99],
        "Hückel's rule here makes the 16-atom macrocycle aromatic. RDKit keeps 2 \
         double bonds between carbons, which match key 99 (`[#6]=[#6]`).",
    ),
    (
        "chlorophyll fragment porphine",
        &[99],
        "The reason is the same as for porphine.",
    ),
    (
        "heme b",
        &[50, 76],
        "The reason is the same as for porphine. The double bonds that RDKit keeps \
         match keys 50 (`[#6]=[#6](~[#6])~[#6]`) and 76 (`[#6]=[#6](~*)~*`).",
    ),
    (
        "borazine",
        &[162],
        "Hückel's rule here makes the ring of borazine aromatic, so it matches key \
         162 (`a`). RDKit does not make it aromatic.",
    ),
    (
        "arsole",
        &[99, 162],
        "Hückel's rule here makes the ring of arsole aromatic, so it matches key 162 \
         (`a`). RDKit keeps the ring with double bonds, which match key 99 \
         (`[#6]=[#6]`).",
    ),
    (
        "perchlorate",
        &[136],
        "RDKit's sanitisation writes the perchlorate ion as [Cl+3]([O-])([O-])([O-])[O-]. \
         It then has no double bond to oxygen, and key 136 (two matches of `[#8]=*`) \
         is not set.",
    ),
    (
        "nitro pentavalent",
        &[24, 49, 136],
        "RDKit's sanitisation writes N(=O)=O as the charge-separated nitro group \
         [N+](=O)[O-]. It then has charges (key 49), a single bond from nitrogen to \
         oxygen (key 24), and only one double bond to oxygen (key 136).",
    ),
];

fn keys(text: &str) -> BTreeSet<u32> {
    text.split(',')
        .filter(|key| !key.is_empty())
        .map(|key| key.parse().unwrap())
        .collect()
}

#[test]
fn maccs_keys_agree_with_rdkit() {
    let mut listed: BTreeMap<&str, BTreeSet<u32>> = DIFFERENCES
        .iter()
        .map(|&(name, keys, _)| (name, keys.iter().copied().collect()))
        .collect();
    let mut unexpected = Vec::new();
    let mut rows = 0;
    for line in TABLE.lines().filter(|line| !line.starts_with('#')) {
        let [name, smiles, expected] = line.split('\t').collect::<Vec<_>>()[..] else {
            panic!("three fields: {line}");
        };
        let molecule = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
        let found = keys(&maccs(&Prepared::new(&molecule).unwrap()).to_bit_list());
        let expected = keys(expected);
        let differ: BTreeSet<u32> = found.symmetric_difference(&expected).copied().collect();
        let allowed = listed.remove(name).unwrap_or_default();
        if differ != allowed {
            let only_mm: Vec<_> = found.difference(&expected).collect();
            let only_rdkit: Vec<_> = expected.difference(&found).collect();
            unexpected.push(format!(
                "{name} ({smiles}): keys {differ:?} differ, listed {allowed:?}; \
                 only mini-mol {only_mm:?}, only RDKit {only_rdkit:?}"
            ));
        }
        rows += 1;
    }
    assert_eq!(rows, 726);
    assert!(listed.is_empty(), "listed but not in the table: {listed:?}");
    assert!(
        unexpected.is_empty(),
        "{} molecules:\n{}",
        unexpected.len(),
        unexpected.join("\n")
    );
}
