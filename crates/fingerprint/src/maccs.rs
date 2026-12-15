//! The MACCS keys, as RDKit's `MACCSkeys.GenMACCSKeys`.

use std::sync::LazyLock;

use mm_query::{MatchOptions, Query};
use mm_similarity::BitFingerprint;

use crate::{Prepared, data::maccs};

/// The number of bits of the MACCS keys. Key `k` is bit `k`, so bit 0 is
/// never set.
pub const MACCS_SIZE: u32 = 167;

/// The key that is set if two or more rings have only aromatic bonds.
const AROMATIC_RINGS: u32 = 125;

/// The key that is set if the molecule has more than one fragment.
const FRAGMENTS: u32 = 166;

/// A parsed pattern, and each key that it sets with the minimum number of
/// matches for that key.
type Pattern = (Query, &'static [(u32, u32)]);

/// The parsed patterns of [`maccs::PATTERNS`], made once.
static PATTERNS: LazyLock<Vec<Pattern>> = LazyLock::new(|| {
    maccs::PATTERNS
        .iter()
        .map(|&(smarts, keys)| {
            let query = mm_parse::smarts::parse(smarts)
                .unwrap_or_else(|e| panic!("a MACCS pattern of RDKit: {}", e.pointed(smarts)));
            (query, keys)
        })
        .collect()
});

/// Returns the 167 MACCS keys of the prepared molecule, as RDKit's
/// `GenMACCSKeys`.
///
/// Key 125 counts the rings of [`Molecule::rings`](mm_core::Molecule::rings)
/// (the relevant cycles). RDKit counts the rings of its symmetrized SSSR.
/// The two sets can differ in a polycyclic ring system.
///
/// ```
/// use mm_fingerprint::{Prepared, maccs};
///
/// let molecule = mm_parse::smiles::parse("CCO").unwrap().into_molecule();
/// let keys = maccs(&Prepared::new(&molecule).unwrap());
/// // RDKit gives the same keys.
/// assert_eq!(keys.to_bit_list(), "82,109,114,139,153,155,157,160,164");
/// ```
pub fn maccs(prepared: &Prepared) -> BitFingerprint {
    let molecule = prepared.molecule();
    let target = prepared.target();
    let elements = molecule.atoms().flat_map(|atom| {
        let number = atom.element.atomic_number();
        maccs::ELEMENTS
            .iter()
            .filter(move |(_, numbers)| numbers.contains(&number))
            .map(|&(key, _)| key)
    });
    let patterns = PATTERNS.iter().flat_map(|(query, keys)| {
        let most = keys.iter().map(|&(_, count)| count).max().unwrap_or(1);
        // Only the number of matches up to the largest count changes a key.
        let found = query
            .matches(&target, MatchOptions::default())
            .take(most as usize)
            .count() as u32;
        keys.iter()
            .filter(move |&&(_, count)| found >= count)
            .map(|&(key, _)| key)
    });
    let aromatic_rings = molecule
        .rings()
        .iter()
        .filter(|ring| {
            ring.bonds()
                .iter()
                .all(|&bond| prepared.is_aromatic_bond(bond))
        })
        .count();
    let codes = (aromatic_rings >= 2).then_some(AROMATIC_RINGS);
    let fragments = (mm_algo::components(molecule).len() > 1).then_some(FRAGMENTS);
    let keys = elements
        .chain(patterns)
        .chain(codes)
        .chain(fragments)
        .collect::<Vec<u32>>();
    BitFingerprint::from_bits(MACCS_SIZE, keys).expect("each MACCS key is less than 167")
}
