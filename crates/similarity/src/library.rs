//! Many bit fingerprints of one size, for searches of one query against
//! all.

use std::cmp::Ordering;

use crate::bits::common;
use crate::{BitFingerprint, CondensedMatrix, Measure, SimilarityError};

/// Many bit fingerprints of one size, in one allocation.
///
/// ```
/// use mm_similarity::{BitFingerprint, Library, Measure};
///
/// let fp = |bits: &[u32]| BitFingerprint::from_bits(64, bits.iter().copied()).unwrap();
/// let library = Library::from_fingerprints(64, [&fp(&[1, 2]), &fp(&[1, 2, 3]), &fp(&[9])]).unwrap();
/// let best = library.best(&fp(&[1, 2]), 2, Measure::Tanimoto).unwrap();
/// assert_eq!(best[0].index, 0);
/// assert_eq!(best[1].index, 1);
/// assert!((best[1].similarity - 2.0 / 3.0).abs() < 1e-12);
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Library {
    size: u32,
    /// The number of words of each fingerprint.
    stride: usize,
    /// The words of all fingerprints, one fingerprint after the other.
    words: Vec<u64>,
    /// The number of bits that are set in each fingerprint.
    counts: Vec<u32>,
}

/// An item of a library and its similarity to a query.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hit {
    /// The index of the item in the library.
    pub index: usize,
    /// The similarity of the item to the query.
    pub similarity: f64,
}

impl Library {
    /// Returns an empty library for fingerprints of `size` bits.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::ZeroSize`] if `size` is 0.
    pub fn new(size: u32) -> Result<Library, SimilarityError> {
        let stride = BitFingerprint::new(size)?.words().len();
        Ok(Library {
            size,
            stride,
            words: Vec::new(),
            counts: Vec::new(),
        })
    }

    /// Returns a library of `fingerprints`, which must all have `size`
    /// bits.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::ZeroSize`] if `size` is 0, and
    /// [`SimilarityError::SizeMismatch`] if a fingerprint has a different
    /// size.
    pub fn from_fingerprints<'a>(
        size: u32,
        fingerprints: impl IntoIterator<Item = &'a BitFingerprint>,
    ) -> Result<Library, SimilarityError> {
        fingerprints
            .into_iter()
            .try_fold(Library::new(size)?, |mut library, fingerprint| {
                library.push(fingerprint)?;
                Ok(library)
            })
    }

    /// Adds a fingerprint and returns its index.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::SizeMismatch`] if the size of the
    /// fingerprint is not the size of the library.
    pub fn push(&mut self, fingerprint: &BitFingerprint) -> Result<usize, SimilarityError> {
        self.check(fingerprint)?;
        self.words.extend_from_slice(fingerprint.words());
        self.counts.push(fingerprint.count());
        Ok(self.counts.len() - 1)
    }

    /// Returns the size of the fingerprints.
    pub fn size(&self) -> u32 {
        self.size
    }

    /// Returns the number of fingerprints.
    pub fn len(&self) -> usize {
        self.counts.len()
    }

    /// Returns whether the library has no fingerprints.
    pub fn is_empty(&self) -> bool {
        self.counts.is_empty()
    }

    /// Returns a copy of the fingerprint at `index`, or `None` if `index`
    /// is out of range.
    pub fn get(&self, index: usize) -> Option<BitFingerprint> {
        (index < self.len()).then(|| {
            let bits = self
                .item_words(index)
                .iter()
                .enumerate()
                .flat_map(|(word, &value)| {
                    (0..64)
                        .filter(move |bit| value & (1 << bit) != 0)
                        .map(move |bit| word as u32 * 64 + bit)
                });
            BitFingerprint::from_bits(self.size, bits).expect("the bits are less than the size")
        })
    }

    /// Returns the similarity of `query` to each fingerprint, in the order
    /// of the library. For [`Measure::Tversky`], the query is the first
    /// fingerprint, as in RDKit's `BulkTverskySimilarity`.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::SizeMismatch`] if the size of the query
    /// is not the size of the library.
    pub fn similarities(
        &self,
        query: &BitFingerprint,
        measure: Measure,
    ) -> Result<Vec<f64>, SimilarityError> {
        self.check(query)?;
        let count = query.count();
        Ok(self
            .words
            .chunks_exact(self.stride)
            .zip(&self.counts)
            .map(|(words, &other)| {
                measure.from_bit_counts(common(query.words(), words), count, other)
            })
            .collect())
    }

    /// Returns the `k` fingerprints that are most similar to `query`, the
    /// most similar first. Of two equal similarities, the smaller index is
    /// first.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::SizeMismatch`] if the size of the query
    /// is not the size of the library.
    pub fn best(
        &self,
        query: &BitFingerprint,
        k: usize,
        measure: Measure,
    ) -> Result<Vec<Hit>, SimilarityError> {
        let mut hits = self.hits(query, measure)?;
        if k == 0 {
            return Ok(Vec::new());
        }
        if k < hits.len() {
            hits.select_nth_unstable_by(k - 1, by_similarity);
            hits.truncate(k);
        }
        hits.sort_unstable_by(by_similarity);
        Ok(hits)
    }

    /// Returns the fingerprints with a similarity to `query` of at least
    /// `limit`, the most similar first. Of two equal similarities, the
    /// smaller index is first.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::SizeMismatch`] if the size of the query
    /// is not the size of the library.
    pub fn above(
        &self,
        query: &BitFingerprint,
        limit: f64,
        measure: Measure,
    ) -> Result<Vec<Hit>, SimilarityError> {
        let mut hits = self.hits(query, measure)?;
        hits.retain(|hit| hit.similarity >= limit);
        hits.sort_unstable_by(by_similarity);
        Ok(hits)
    }

    /// Returns the distances (1 minus the similarity) between all pairs of
    /// fingerprints, as the input of [`butina`](crate::butina).
    pub fn distances(&self, measure: Measure) -> CondensedMatrix {
        CondensedMatrix::from_fn(self.len(), |i, j| {
            1.0 - measure.from_bit_counts(
                common(self.item_words(i), self.item_words(j)),
                self.counts[i],
                self.counts[j],
            )
        })
    }

    /// Returns `pick` diverse fingerprints, as RDKit's
    /// `MaxMinPicker.LazyBitVectorPick`: see [`max_min`](crate::max_min).
    /// The distance is 1 minus the similarity.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`max_min`](crate::max_min).
    pub fn max_min(
        &self,
        pick: usize,
        first: &[usize],
        measure: Measure,
    ) -> Result<Vec<usize>, SimilarityError> {
        crate::max_min(self.len(), pick, first, |i, j| {
            1.0 - measure.from_bit_counts(
                common(self.item_words(i), self.item_words(j)),
                self.counts[i],
                self.counts[j],
            )
        })
    }

    /// Returns each fingerprint with its similarity to `query`.
    fn hits(&self, query: &BitFingerprint, measure: Measure) -> Result<Vec<Hit>, SimilarityError> {
        Ok(self
            .similarities(query, measure)?
            .into_iter()
            .enumerate()
            .map(|(index, similarity)| Hit { index, similarity })
            .collect())
    }

    /// Returns the words of the fingerprint at `index`.
    fn item_words(&self, index: usize) -> &[u64] {
        &self.words[index * self.stride..(index + 1) * self.stride]
    }

    /// Returns an error if `fingerprint` does not have the size of the
    /// library.
    fn check(&self, fingerprint: &BitFingerprint) -> Result<(), SimilarityError> {
        if fingerprint.size() == self.size {
            Ok(())
        } else {
            Err(SimilarityError::SizeMismatch {
                left: self.size,
                right: fingerprint.size(),
            })
        }
    }
}

/// Orders hits by decreasing similarity, then by increasing index.
fn by_similarity(a: &Hit, b: &Hit) -> Ordering {
    b.similarity
        .total_cmp(&a.similarity)
        .then(a.index.cmp(&b.index))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fp(bits: &[u32]) -> BitFingerprint {
        BitFingerprint::from_bits(128, bits.iter().copied()).unwrap()
    }

    fn library() -> Library {
        Library::from_fingerprints(
            128,
            [&fp(&[1, 2, 3]), &fp(&[1, 2]), &fp(&[100]), &fp(&[1, 2])],
        )
        .unwrap()
    }

    #[test]
    fn a_fingerprint_of_another_size_is_an_error() {
        let mut library = library();
        let small = BitFingerprint::new(64).unwrap();
        assert_eq!(
            library.push(&small),
            Err(SimilarityError::SizeMismatch {
                left: 128,
                right: 64
            })
        );
        assert!(library.similarities(&small, Measure::Tanimoto).is_err());
    }

    #[test]
    fn get_returns_the_fingerprint_that_was_added() {
        let library = library();
        assert_eq!(library.get(2), Some(fp(&[100])));
        assert_eq!(library.get(4), None);
    }

    #[test]
    fn best_orders_equal_similarities_by_index() {
        let best = library().best(&fp(&[1, 2]), 3, Measure::Tanimoto).unwrap();
        let indices: Vec<_> = best.iter().map(|hit| hit.index).collect();
        assert_eq!(indices, [1, 3, 0]);
        assert!(
            library()
                .best(&fp(&[1]), 0, Measure::Tanimoto)
                .unwrap()
                .is_empty()
        );
        assert_eq!(
            library()
                .best(&fp(&[1]), 10, Measure::Tanimoto)
                .unwrap()
                .len(),
            4
        );
    }

    #[test]
    fn above_keeps_the_hits_at_the_limit() {
        let hits = library()
            .above(&fp(&[1, 2]), 2.0 / 3.0, Measure::Tanimoto)
            .unwrap();
        let indices: Vec<_> = hits.iter().map(|hit| hit.index).collect();
        assert_eq!(indices, [1, 3, 0]);
    }

    #[test]
    fn the_distances_are_one_minus_the_similarity() {
        let distances = library().distances(Measure::Tanimoto);
        assert_eq!(distances.len(), 4);
        assert_eq!(distances.get(3, 1), Some(0.0));
        assert_eq!(distances.get(2, 0), Some(1.0));
        assert!((distances.get(0, 1).unwrap() - 1.0 / 3.0).abs() < 1e-12);
    }
}
