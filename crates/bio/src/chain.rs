//! Putting units in order along their chains, given which follows which.
//! Nothing here knows what a unit is.

/// One chain of units, as indices, in order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Chain {
    pub units: Vec<usize>,
    /// Whether the last unit is followed by the first.
    pub cyclic: bool,
}

/// The chains that `follows` makes of units `0..follows.len()`, where
/// `follows[i]` is the unit after unit `i`.
///
/// Every unit is in exactly one chain, a unit joined to nothing in a chain
/// of its own. Chains come in order of their first unit; a ring starts at
/// its lowest unit. Where two units claim the same one to follow them, the
/// lower keeps it and the other's chain ends there.
pub(crate) fn chains(follows: &[Option<usize>]) -> Vec<Chain> {
    let n = follows.len();
    let mut follows = follows.to_vec();
    let mut led = vec![false; n];
    for next in &mut follows {
        match *next {
            Some(to) if to < n && !led[to] => led[to] = true,
            _ => *next = None,
        }
    }

    let mut placed = vec![false; n];
    let walk = |placed: &mut [bool], start: usize| {
        let mut units = vec![start];
        placed[start] = true;
        let mut at = start;
        while let Some(next) = follows[at] {
            if placed[next] {
                return Chain {
                    units,
                    cyclic: next == start,
                };
            }
            placed[next] = true;
            units.push(next);
            at = next;
        }
        Chain {
            units,
            cyclic: false,
        }
    };
    // Chains with a first unit, then what is left, which is rings.
    let mut found: Vec<Chain> = (0..n)
        .filter(|&i| !led[i])
        .map(|i| walk(&mut placed, i))
        .collect();
    for i in 0..n {
        if !placed[i] {
            found.push(walk(&mut placed, i));
        }
    }
    found.sort_by_key(|chain| chain.units[0]);
    found
}

#[cfg(test)]
mod tests {
    use super::*;

    fn units(follows: &[Option<usize>]) -> Vec<(Vec<usize>, bool)> {
        chains(follows)
            .into_iter()
            .map(|chain| (chain.units, chain.cyclic))
            .collect()
    }

    #[test]
    fn chains_rings_and_lone_units() {
        assert_eq!(units(&[]), []);
        assert_eq!(units(&[None]), [(vec![0], false)]);
        // 2 -> 0 -> 3, 1 alone.
        assert_eq!(
            units(&[Some(3), None, Some(0), None]),
            [(vec![1], false), (vec![2, 0, 3], false)]
        );
        // A ring of three and a chain of two.
        assert_eq!(
            units(&[Some(2), Some(0), Some(1), Some(4), None]),
            [(vec![0, 2, 1], true), (vec![3, 4], false)]
        );
        assert_eq!(units(&[Some(0)]), [(vec![0], true)]);
    }

    #[test]
    fn a_unit_follows_only_one() {
        // 0 and 1 both claim 2.
        assert_eq!(
            units(&[Some(2), Some(2), None]),
            [(vec![0, 2], false), (vec![1], false)]
        );
    }
}
