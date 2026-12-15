//! The feature invariants of FCFP, as RDKit's `getFeatureInvariants`.

use std::sync::{Arc, LazyLock};

use mm_query::{MatchOptions, Query};

use crate::{FingerprintError, Prepared, data};

/// The patterns of the feature invariants: bit `i` of the invariant of an
/// atom is set if the atom is in a match of pattern `i`.
///
/// The default is the six definitions of RDKit, in its order: donor,
/// acceptor, aromatic, halogen, basic and acidic.
#[derive(Debug, Clone)]
pub struct FeatureDefinitions {
    smarts: Vec<String>,
    queries: Arc<[Query]>,
}

/// The parsed patterns of RDKit, made once.
static DEFAULT: LazyLock<Arc<[Query]>> = LazyLock::new(|| {
    data::features::ALL
        .iter()
        .map(|smarts| {
            mm_parse::smarts::parse(smarts)
                .unwrap_or_else(|e| panic!("a SMARTS pattern of RDKit: {}", e.pointed(smarts)))
        })
        .collect()
});

impl FeatureDefinitions {
    /// Returns definitions from SMARTS patterns. Pattern `i` sets bit `i`.
    ///
    /// # Errors
    ///
    /// Returns [`FingerprintError::TooManyFeatures`] if there are more than
    /// 32 patterns, and [`FingerprintError::Pattern`] if a pattern does not
    /// parse.
    pub fn new<'a>(
        patterns: impl IntoIterator<Item = &'a str>,
    ) -> Result<FeatureDefinitions, FingerprintError> {
        let smarts: Vec<String> = patterns.into_iter().map(str::to_owned).collect();
        if smarts.len() > 32 {
            return Err(FingerprintError::TooManyFeatures(smarts.len()));
        }
        let queries = smarts
            .iter()
            .map(|pattern| {
                mm_parse::smarts::parse(pattern).map_err(|source| FingerprintError::Pattern {
                    smarts: pattern.clone(),
                    source,
                })
            })
            .collect::<Result<Arc<[Query]>, _>>()?;
        Ok(FeatureDefinitions { smarts, queries })
    }

    /// Returns the SMARTS of each pattern.
    pub fn smarts(&self) -> impl ExactSizeIterator<Item = &str> {
        self.smarts.iter().map(String::as_str)
    }

    /// Returns the feature invariant of each atom of the prepared molecule.
    pub(crate) fn invariants(&self, prepared: &Prepared) -> Vec<u32> {
        let target = prepared.target();
        let mut invariants = vec![0u32; prepared.molecule().len()];
        self.queries.iter().zip(0..).for_each(|(query, bit)| {
            query
                .matches(&target, MatchOptions::default())
                .flat_map(|found| found.atoms().to_vec())
                .for_each(|atom| invariants[atom.index()] |= 1 << bit);
        });
        invariants
    }
}

/// The six definitions of RDKit.
impl Default for FeatureDefinitions {
    fn default() -> FeatureDefinitions {
        FeatureDefinitions {
            smarts: data::features::ALL.iter().map(|&s| s.to_owned()).collect(),
            queries: Arc::clone(&DEFAULT),
        }
    }
}

/// Two definitions are equal if their patterns are the same text.
impl PartialEq for FeatureDefinitions {
    fn eq(&self, other: &FeatureDefinitions) -> bool {
        self.smarts == other.smarts
    }
}

impl Eq for FeatureDefinitions {}

#[cfg(test)]
mod tests {
    use super::*;

    fn invariants(definitions: &FeatureDefinitions, smiles: &str) -> Vec<u32> {
        let molecule = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
        definitions.invariants(&Prepared::new(&molecule).unwrap())
    }

    #[test]
    fn the_default_definitions_set_one_bit_for_each_feature() {
        // RDKit gives [1, 32, 2, 4, 4, 4, 4, 4, 4, 19] for this molecule.
        assert_eq!(
            invariants(&FeatureDefinitions::default(), "OC(=O)c1ccccc1N"),
            [1, 32, 2, 4, 4, 4, 4, 4, 4, 19]
        );
    }

    #[test]
    fn custom_patterns_set_the_bits_in_their_order() {
        let definitions = FeatureDefinitions::new(["[#8]", "[#6]"]).unwrap();
        assert_eq!(invariants(&definitions, "CCO"), [2, 2, 1]);
    }

    #[test]
    fn a_pattern_that_does_not_parse_is_an_error() {
        assert!(matches!(
            FeatureDefinitions::new(["[C;Q]"]),
            Err(FingerprintError::Pattern { .. })
        ));
        assert_eq!(
            FeatureDefinitions::new(["C"; 33]),
            Err(FingerprintError::TooManyFeatures(33))
        );
    }
}
