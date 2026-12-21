//! Distance matrices, Butina clustering and MaxMin selection.

use crate::SimilarityError;

/// The distances between all pairs of `len` items: the lower triangle of
/// the distance matrix, row by row, as RDKit's Butina function takes it.
/// The values are d(1,0), d(2,0), d(2,1), d(3,0) and so on.
#[derive(Debug, Clone, PartialEq)]
pub struct CondensedMatrix {
    len: usize,
    values: Vec<f64>,
}

/// Returns the number of values of a condensed matrix of `len` items.
fn pairs(len: usize) -> usize {
    len * len.saturating_sub(1) / 2
}

impl CondensedMatrix {
    /// Returns the matrix of `len` items with the distance `distance(i, j)`
    /// for each pair with `i > j`.
    pub fn from_fn(len: usize, mut distance: impl FnMut(usize, usize) -> f64) -> CondensedMatrix {
        let values = (0..len)
            .flat_map(|i| (0..i).map(move |j| (i, j)))
            .map(|(i, j)| distance(i, j))
            .collect();
        CondensedMatrix { len, values }
    }

    /// Returns the matrix of `len` items with the values in condensed
    /// order.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::MatrixLength`] if there is not one value
    /// for each pair of items.
    pub fn from_values(len: usize, values: Vec<f64>) -> Result<CondensedMatrix, SimilarityError> {
        if values.len() == pairs(len) {
            Ok(CondensedMatrix { len, values })
        } else {
            Err(SimilarityError::MatrixLength {
                items: len,
                expected: pairs(len),
                found: values.len(),
            })
        }
    }

    /// Returns the number of items.
    pub fn len(&self) -> usize {
        self.len
    }

    /// Returns whether the matrix has no items.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Returns the values in condensed order.
    pub fn values(&self) -> &[f64] {
        &self.values
    }

    /// Returns the distance between items `i` and `j`, in either order. The
    /// distance of an item to itself is 0. Returns `None` if an index is
    /// out of range.
    pub fn get(&self, i: usize, j: usize) -> Option<f64> {
        let (high, low) = if i > j { (i, j) } else { (j, i) };
        if high >= self.len {
            None
        } else if high == low {
            Some(0.0)
        } else {
            Some(self.values[pairs(high) + low])
        }
    }
}

/// A cluster of Butina clustering: the centroid and the other items.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Cluster {
    /// The item with the most neighbours when the cluster was made.
    pub centroid: usize,
    /// The other items, in increasing order.
    pub members: Vec<usize>,
}

impl Cluster {
    /// Returns the centroid and then the other items.
    pub fn items(&self) -> impl Iterator<Item = usize> + '_ {
        std::iter::once(self.centroid).chain(self.members.iter().copied())
    }
}

/// When Butina clustering counts the neighbours of the items again.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Reordering {
    /// The neighbour counts do not change. This is the default of RDKit.
    #[default]
    Never,
    /// After each cluster, the neighbour count of each item counts only the
    /// neighbours that are in no cluster (RDKit's `reordering=True`).
    AfterEachCluster,
}

/// Returns the clusters of Butina's algorithm, as RDKit's
/// `Butina.ClusterData` with a distance matrix.
///
/// The neighbours of an item are the items at a distance of at most
/// `threshold`, the item included. The item with the most neighbours, and
/// of equal counts the item with the larger index, is the next centroid.
/// Its neighbours that are in no cluster join its cluster. Items with no
/// other neighbour become clusters of one item at the end. The order of the
/// clusters and of the ties is the order of RDKit.
///
/// ```
/// use mm_similarity::{CondensedMatrix, Reordering, butina};
///
/// // Items 0 and 1 are near. Item 2 is far from both.
/// let distances = CondensedMatrix::from_values(3, vec![0.1, 0.9, 0.8]).unwrap();
/// let clusters = butina(&distances, 0.2, Reordering::Never);
/// assert_eq!(clusters.len(), 2);
/// assert_eq!(clusters[0].items().collect::<Vec<_>>(), [1, 0]);
/// assert_eq!(clusters[1].items().collect::<Vec<_>>(), [2]);
/// ```
pub fn butina(matrix: &CondensedMatrix, threshold: f64, reordering: Reordering) -> Vec<Cluster> {
    let len = matrix.len();
    let distance = |i, j| matrix.get(i, j).expect("both items are in the matrix");
    let mut neighbours: Vec<Vec<usize>> = (0..len)
        .map(|i| (0..len).filter(|&j| distance(i, j) <= threshold).collect())
        .collect();
    // RDKit sorts the pairs (count, item) in decreasing order and takes
    // the first. This list is in increasing order and gives the last.
    let mut order: Vec<(usize, usize)> = neighbours
        .iter()
        .enumerate()
        .map(|(item, list)| (list.len(), item))
        .collect();
    order.sort_unstable();
    let mut seen = vec![false; len];
    let mut clusters = Vec::new();
    while order.last().is_some_and(|&(count, _)| count > 1) {
        let (_, centroid) = order.pop().expect("the list is not empty");
        if seen[centroid] {
            continue;
        }
        seen[centroid] = true;
        let members: Vec<usize> = neighbours[centroid]
            .iter()
            .copied()
            .filter(|&item| !std::mem::replace(&mut seen[item], true))
            .collect();
        if reordering == Reordering::AfterEachCluster {
            let mut affected = vec![false; len];
            std::iter::once(centroid)
                .chain(members.iter().copied())
                .flat_map(|item| neighbours[item].iter().copied())
                .filter(|&item| !seen[item])
                .for_each(|item| affected[item] = true);
            order.iter_mut().for_each(|entry| {
                let item = entry.1;
                if affected[item] {
                    neighbours[item].retain(|&other| !seen[other]);
                    entry.0 = neighbours[item].len();
                }
            });
            order.sort_unstable();
        }
        clusters.push(Cluster { centroid, members });
    }
    clusters.extend(
        order
            .iter()
            .rev()
            .filter(|&&(_, item)| !seen[item])
            .map(|&(_, item)| Cluster {
                centroid: item,
                members: Vec::new(),
            }),
    );
    clusters
}

/// Returns `pick` diverse items of `len` items, as RDKit's `MaxMinPicker`
/// with first picks.
///
/// The first picks are `first`, or item 0 if `first` is empty and `pick` is
/// not 0. (RDKit picks
/// a random first item if it has no first picks.) Each next pick is the
/// item whose smallest distance to the picks is the largest. Of equal
/// distances, the smaller index is picked. `distance(item, picked)` gives
/// the distance between two items. If `first` has `pick` items or more,
/// the result is `first`. The search stops early if a distance is not a
/// number.
///
/// ```
/// use mm_similarity::max_min;
///
/// // Items on a line at the positions 0, 1, 2, 10 and 11.
/// let positions = [0.0, 1.0, 2.0, 10.0, 11.0_f64];
/// let picks = max_min(5, 3, &[0], |i, j| (positions[i] - positions[j]).abs()).unwrap();
/// assert_eq!(picks, [0, 4, 2]);
/// ```
///
/// # Errors
///
/// Returns [`SimilarityError::TooManyPicks`] if `pick` is larger than
/// `len`, [`SimilarityError::ItemOutOfRange`] if a first pick is not less
/// than `len`, and [`SimilarityError::DuplicatePick`] if `first` has an
/// item twice.
pub fn max_min(
    len: usize,
    pick: usize,
    first: &[usize],
    mut distance: impl FnMut(usize, usize) -> f64,
) -> Result<Vec<usize>, SimilarityError> {
    if pick > len {
        return Err(SimilarityError::TooManyPicks { pick, len });
    }
    let mut picked = vec![false; len];
    first.iter().try_for_each(|&index| {
        if index >= len {
            Err(SimilarityError::ItemOutOfRange { index, len })
        } else if std::mem::replace(&mut picked[index], true) {
            Err(SimilarityError::DuplicatePick(index))
        } else {
            Ok(())
        }
    })?;
    let mut picks = if first.is_empty() && pick > 0 {
        picked[0] = true;
        vec![0]
    } else {
        first.to_vec()
    };
    if picks.len() >= pick {
        return Ok(picks);
    }
    // Each candidate has a bound of its smallest distance to the picks,
    // and the number of picks that the bound includes. As in RDKit, a
    // candidate is compared with a new pick only when it can still be the
    // next pick.
    let mut pool: Vec<Candidate> = (0..len)
        .filter(|&item| !picked[item])
        .map(|item| Candidate {
            item,
            bound: distance(item, picks[0]),
            checked: 1,
        })
        .collect();
    while picks.len() < pick {
        let mut largest = -1.0;
        let mut next = None;
        pool.iter_mut()
            .enumerate()
            .for_each(|(position, candidate)| {
                let mut smallest = candidate.bound;
                if smallest <= largest {
                    return;
                }
                while let Some(&other) = picks.get(candidate.checked) {
                    let d = distance(candidate.item, other);
                    candidate.checked += 1;
                    if d <= smallest {
                        smallest = d;
                        if smallest <= largest {
                            break;
                        }
                    }
                }
                candidate.bound = smallest;
                if smallest > largest {
                    largest = smallest;
                    next = Some(position);
                }
            });
        let Some(position) = next else {
            break;
        };
        picks.push(pool.remove(position).item);
    }
    Ok(picks)
}

/// An item that is not picked yet, in [`max_min`].
struct Candidate {
    item: usize,
    /// The smallest distance to the first `checked` picks.
    bound: f64,
    checked: usize,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn max_min_with_no_picks_returns_no_items() {
        let distance = |i: usize, j: usize| i.abs_diff(j) as f64;
        assert_eq!(max_min(5, 0, &[], distance).unwrap(), Vec::<usize>::new());
        assert_eq!(max_min(0, 0, &[], distance).unwrap(), Vec::<usize>::new());
        // With no first picks, item 0 is the first pick.
        assert_eq!(max_min(5, 1, &[], distance).unwrap(), [0]);
    }

    #[test]
    fn the_condensed_order_is_the_lower_triangle_by_rows() {
        let matrix = CondensedMatrix::from_fn(4, |i, j| (10 * i + j) as f64);
        assert_eq!(matrix.values(), [10.0, 20.0, 21.0, 30.0, 31.0, 32.0]);
        assert_eq!(matrix.get(1, 3), Some(31.0));
        assert_eq!(matrix.get(2, 2), Some(0.0));
        assert_eq!(matrix.get(4, 0), None);
        assert_eq!(
            CondensedMatrix::from_values(3, vec![0.0; 2]),
            Err(SimilarityError::MatrixLength {
                items: 3,
                expected: 3,
                found: 2
            })
        );
    }

    #[test]
    fn reordering_counts_only_the_free_neighbours() {
        // 7 items at the positions 0 to 6 on a line, with a threshold of 1.
        // RDKit's Butina.ClusterData gives the same clusters.
        let matrix = CondensedMatrix::from_fn(7, |i, j| (i as f64 - j as f64).abs());
        let items = |clusters: Vec<Cluster>| -> Vec<Vec<usize>> {
            clusters.iter().map(|c| c.items().collect()).collect()
        };
        assert_eq!(
            items(butina(&matrix, 1.0, Reordering::Never)),
            [vec![5, 4, 6], vec![3, 2], vec![1, 0]]
        );
        assert_eq!(
            items(butina(&matrix, 1.0, Reordering::AfterEachCluster)),
            [vec![5, 4, 6], vec![2, 1, 3], vec![0]]
        );
    }

    #[test]
    fn max_min_checks_its_input() {
        let distance = |_: usize, _: usize| 1.0;
        assert_eq!(
            max_min(3, 4, &[], distance),
            Err(SimilarityError::TooManyPicks { pick: 4, len: 3 })
        );
        assert_eq!(
            max_min(3, 2, &[3], distance),
            Err(SimilarityError::ItemOutOfRange { index: 3, len: 3 })
        );
        assert_eq!(
            max_min(3, 2, &[1, 1], distance),
            Err(SimilarityError::DuplicatePick(1))
        );
        assert_eq!(max_min(3, 1, &[0, 2], distance), Ok(vec![0, 2]));
        assert_eq!(max_min(3, 3, &[], distance), Ok(vec![0, 1, 2]));
    }
}
