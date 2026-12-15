//! A fingerprint that holds a count for each code.

use crate::{BitFingerprint, SimilarityError};

/// A count for each code, as RDKit's `SparseIntVect`.
///
/// A folded fingerprint has a size, and each code is less than the size. A
/// sparse fingerprint is not folded: its codes are the full codes of the
/// environments, and it has no size. The entries are sorted by code, each
/// code occurs once, and no count is 0.
///
/// ```
/// use mm_similarity::CountFingerprint;
///
/// let fp = CountFingerprint::sparse([(7, 1), (3, 2), (7, 1)]);
/// assert_eq!(fp.get(7), 2);
/// assert_eq!(fp.iter().collect::<Vec<_>>(), [(3, 2), (7, 2)]);
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct CountFingerprint {
    entries: Vec<(u64, u32)>,
    size: Option<u32>,
}

impl CountFingerprint {
    /// Returns a sparse fingerprint from pairs of a code and a count. The
    /// counts of a code that occurs more than once are added. A count of 0
    /// adds no entry.
    pub fn sparse(entries: impl IntoIterator<Item = (u64, u32)>) -> CountFingerprint {
        CountFingerprint {
            entries: merge(entries),
            size: None,
        }
    }

    /// Returns a folded fingerprint of `size` codes from pairs of a code
    /// and a count. The counts of a code that occurs more than once are
    /// added.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::ZeroSize`] if `size` is 0, and
    /// [`SimilarityError::BitOutOfRange`] if a code is not less than `size`.
    pub fn folded(
        size: u32,
        entries: impl IntoIterator<Item = (u64, u32)>,
    ) -> Result<CountFingerprint, SimilarityError> {
        if size == 0 {
            return Err(SimilarityError::ZeroSize);
        }
        let entries = merge(entries);
        match entries.last() {
            Some(&(code, _)) if code >= u64::from(size) => Err(SimilarityError::BitOutOfRange {
                bit: u32::try_from(code).unwrap_or(u32::MAX),
                size,
            }),
            _ => Ok(CountFingerprint {
                entries,
                size: Some(size),
            }),
        }
    }

    /// Returns the size of a folded fingerprint, or `None` for a sparse
    /// fingerprint.
    pub fn size(&self) -> Option<u32> {
        self.size
    }

    /// Returns the count of `code`, or 0 if the code has no entry.
    pub fn get(&self, code: u64) -> u32 {
        self.entries
            .binary_search_by_key(&code, |&(c, _)| c)
            .map_or(0, |index| self.entries[index].1)
    }

    /// Returns each pair of a code and its count, in increasing order of
    /// code.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (u64, u32)> + '_ {
        self.entries.iter().copied()
    }

    /// Returns the number of codes with a count.
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Returns whether no code has a count.
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Returns the sum of the counts.
    pub fn total(&self) -> u64 {
        self.entries
            .iter()
            .map(|&(_, count)| u64::from(count))
            .sum()
    }

    /// Returns a bit fingerprint with the bit of each code set. The size is
    /// the size of this fingerprint.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::NotFolded`] for a sparse fingerprint.
    pub fn to_bits(&self) -> Result<BitFingerprint, SimilarityError> {
        let size = self.size.ok_or(SimilarityError::NotFolded)?;
        BitFingerprint::from_bits(
            size,
            self.entries.iter().map(|&(code, _)| {
                u32::try_from(code).expect("the code of a folded fingerprint is less than its size")
            }),
        )
    }

    /// Returns the sums of the counts of the two fingerprints and the sum
    /// of the smaller count of each code, as RDKit's `calcVectParams`.
    pub(crate) fn sums(
        &self,
        other: &CountFingerprint,
    ) -> Result<(f64, f64, f64), SimilarityError> {
        if self.size != other.size {
            return Err(SimilarityError::CountSizeMismatch {
                left: self.size,
                right: other.size,
            });
        }
        let common = intersect(&self.entries, &other.entries)
            .map(|(a, b)| f64::from(a.min(b)))
            .sum();
        let total = |entries: &[(u64, u32)]| entries.iter().map(|&(_, n)| f64::from(n)).sum();
        Ok((total(&self.entries), total(&other.entries), common))
    }
}

/// Returns the entries sorted by code, with the counts of each code added
/// and with no count of 0.
fn merge(entries: impl IntoIterator<Item = (u64, u32)>) -> Vec<(u64, u32)> {
    let mut sorted: Vec<_> = entries.into_iter().filter(|&(_, n)| n > 0).collect();
    sorted.sort_unstable_by_key(|&(code, _)| code);
    sorted
        .chunk_by(|a, b| a.0 == b.0)
        .map(|run| (run[0].0, run.iter().map(|&(_, n)| n).sum()))
        .collect()
}

/// Returns the two counts of each code that both sorted entry lists have.
fn intersect<'a>(
    a: &'a [(u64, u32)],
    b: &'a [(u64, u32)],
) -> impl Iterator<Item = (u32, u32)> + 'a {
    let mut rest = b;
    a.iter().filter_map(move |&(code, count)| {
        let skip = rest.partition_point(|&(c, _)| c < code);
        rest = &rest[skip..];
        match rest.first() {
            Some(&(c, other)) if c == code => Some((count, other)),
            _ => None,
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_folded_code_must_be_less_than_the_size() {
        assert!(CountFingerprint::folded(8, [(8, 1)]).is_err());
        assert!(CountFingerprint::folded(0, []).is_err());
        let fp = CountFingerprint::folded(8, [(7, 1), (2, 0)]).unwrap();
        assert_eq!(fp.len(), 1);
    }

    #[test]
    fn to_bits_sets_each_code() {
        let fp = CountFingerprint::folded(8, [(1, 4), (5, 1)]).unwrap();
        assert_eq!(fp.to_bits().unwrap().ones().collect::<Vec<_>>(), [1, 5]);
        assert_eq!(
            CountFingerprint::sparse([(1, 1)]).to_bits(),
            Err(SimilarityError::NotFolded)
        );
    }

    #[test]
    fn sums_add_the_smaller_count_of_each_common_code() {
        let a = CountFingerprint::sparse([(1, 3), (4, 1), (9, 2)]);
        let b = CountFingerprint::sparse([(1, 1), (5, 6), (9, 5)]);
        assert_eq!(a.sums(&b), Ok((6.0, 12.0, 3.0)));
    }
}
