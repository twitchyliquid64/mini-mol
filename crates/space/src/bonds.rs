//! Bonds, bond orders and charges guessed from the positions of atoms:
//! [`guess_bonds`].
//!
//! A file such as XYZ gives only elements and positions. The bonds follow
//! from the distances, but the bond orders and the charges are a guess.
//! For this reason, the function name contains "guess". No other function
//! in this crate guesses bonds from distances.

use mm_core::{Atom, AtomId, BondOrder, Element, Hydrogens, Molecule, MoleculeBuilder};
use thiserror::Error;

use crate::{Conformer, Grid, NotFinite, Point3, Positions, perceive_stereo};

/// The tolerance in ångströms that [`guess_bonds`] adds to the sum of
/// the covalent radii of two atoms. Two atoms closer than the sum plus
/// this tolerance are bonded.
pub const BOND_TOLERANCE: f64 = 0.45;

/// The largest number of steps of the search for bond orders in one
/// connected group of atoms. The limit stops the search on an input for
/// which it would take too long.
const STEPS: usize = 200_000;

/// The largest number of atoms in one connected group that the search
/// leaves with an unfilled valence (and so a charge) before it tries a
/// higher valence on a neighbour.
const MOST_LEFT: usize = 3;

/// A molecule with bonds guessed from positions, and those positions.
#[derive(Debug, Clone, PartialEq)]
pub struct Guessed {
    molecule: Molecule,
    positions: Positions,
}

impl Guessed {
    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    pub fn positions(&self) -> &Positions {
        &self.positions
    }

    /// Returns the molecule and its positions as a conformer.
    pub fn conformer(&self) -> Conformer<'_> {
        Conformer::new(&self.molecule, &self.positions)
            .expect("the stereo of the molecule was read from these positions")
    }

    /// Returns the molecule and the positions.
    pub fn into_parts(self) -> (Molecule, Positions) {
        (self.molecule, self.positions)
    }
}

/// The reason that [`guess_bonds`] found no molecule.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum GuessError {
    #[error("{elements} elements and {points} points")]
    Length { elements: usize, points: usize },
    #[error(transparent)]
    NotFinite(#[from] NotFinite),
    /// No bond orders and charges fit the atoms and the total charge.
    /// `atoms` lists the atoms (indices from 0) whose valence is not
    /// filled, or the charged atoms if the charges do not add up to the
    /// total charge.
    #[error("no bond orders and charges fit atoms {atoms:?} with a total charge of {total_charge}")]
    NoFit {
        atoms: Vec<usize>,
        total_charge: i32,
    },
}

/// Guesses a molecule from the element and the position of each atom,
/// with `total_charge` as its total charge.
///
/// Every hydrogen must be an atom. The molecule has no implicit
/// hydrogens.
///
/// 1. **Bonds.** Two atoms are bonded if their distance is less than the
///    sum of their [covalent radii](Element::covalent_radius) plus
///    [`BOND_TOLERANCE`].
/// 2. **Valences.** Each atom gets the lowest of its normal valences that
///    is not less than its number of bonds. An atom of period 2 keeps an
///    octet: a neutral nitrogen has the valence 3 only. An atom with more
///    bonds than its normal valences permit gets a charge, if a charged
///    atom of that element has a valence that fits: a nitrogen with four
///    bonds is N⁺. A metal with no normal valences keeps the bonds that it
///    has.
/// 3. **Bond orders.** The unfilled valence of an atom is its valence
///    minus its number of bonds. Double and triple bonds go between
///    bonded atoms that both have unfilled valence, until no valence is
///    unfilled. This is a matching problem, as for a Kekulé form. Where
///    there is a choice, the shorter bond gets the higher order.
/// 4. **Charges.** If no matching fills every valence, a few atoms stay
///    unfilled, and each gets the charge that fits its bonds: an oxygen
///    with one bond is O⁻, a carbon with three bonds is C⁺ or C⁻. If the
///    charges then do not add up to `total_charge`, a neighbour of an
///    unfilled atom takes a higher valence, and steps 3 and 4 run again.
///    The neighbour takes a higher neutral valence if it has one (the
///    sulfur of a sulfone, the phosphorus of a phosphate), and otherwise a
///    charge of +1 (the nitrogen of a nitro group, N⁺ with O⁻).
/// 5. **Stereo.** The configuration of each possible stereocentre and
///    double bond comes from the positions
///    ([`CheckedMolecule::possible_stereo`](mm_core::CheckedMolecule::possible_stereo), [`perceive_stereo`]). Only the
///    configurations that give a stereoisomer are kept
///    ([`CheckedMolecule::effective_stereo`](mm_core::CheckedMolecule::effective_stereo)).
///
/// # Errors
///
/// Returns [`GuessError::Length`] if `elements` and `points` have
/// different lengths, [`GuessError::NotFinite`] for a point that is not
/// finite, and [`GuessError::NoFit`] if no bond orders and charges fit.
pub fn guess_bonds(
    elements: &[Element],
    points: &[Point3],
    total_charge: i32,
) -> Result<Guessed, GuessError> {
    if elements.len() != points.len() {
        return Err(GuessError::Length {
            elements: elements.len(),
            points: points.len(),
        });
    }
    let positions = Positions::from_points(points.iter().copied())?;
    let graph = Graph::new(elements, &positions);
    let (states, extra) = orders(&graph, total_charge)?;

    let mut builder = MoleculeBuilder::new();
    let ids: Vec<AtomId> = elements
        .iter()
        .zip(&states)
        .map(|(&element, state)| {
            builder.add_atom(Atom {
                kind: element.into(),
                charge: state.charge,
                isotope: None,
                hydrogens: Some(0),
            })
        })
        .collect();
    for (&(a, b, _), extra) in graph.bonds.iter().zip(&extra) {
        let order = match extra {
            0 => BondOrder::Single,
            1 => BondOrder::Double,
            _ => BondOrder::Triple,
        };
        builder
            .add_bond(ids[a], ids[b], order)
            .expect("each pair of atoms is bonded once");
    }
    let molecule = builder
        .build_checked(Hydrogens::AsStated)
        .expect("no aromatic bonds and no stereo, and every atom has a hydrogen count");

    let possible = molecule.possible_stereo();
    let read = |centres: &[AtomId], bonds: &[mm_core::BondId]| {
        perceive_stereo(
            &molecule,
            &positions,
            centres.iter().copied(),
            bonds.iter().copied(),
        )
        .expect("one position for each atom")
        .molecule
    };
    let stated = read(possible.centres(), possible.bonds());
    let kept = stated
        .as_checked()
        .expect("the perception of stereo keeps the hydrogen counts")
        .effective_stereo();
    let molecule = read(kept.centres(), kept.bonds());
    Ok(Guessed {
        molecule,
        positions,
    })
}

/// The bonds of the atoms, with their lengths.
struct Graph<'e> {
    elements: &'e [Element],
    /// Each bond: the two atoms (indices) and the distance between them.
    bonds: Vec<(usize, usize, f64)>,
    /// For each atom, its bonds (indices into `bonds`) and the atom at the
    /// other end.
    neighbours: Vec<Vec<(usize, usize)>>,
}

impl<'e> Graph<'e> {
    fn new(elements: &'e [Element], positions: &Positions) -> Graph<'e> {
        let largest = elements
            .iter()
            .map(|element| element.covalent_radius())
            .fold(0.0, f64::max);
        let grid = Grid::new(positions);
        let mut bonds: Vec<(usize, usize, f64)> = positions
            .iter()
            .flat_map(|(atom, point)| {
                let a = atom.index();
                let radius = elements[a].covalent_radius();
                grid.within(point, radius + largest + BOND_TOLERANCE)
                    .filter(move |near| near.atom.index() > a)
                    .filter(move |near| {
                        let limit =
                            radius + elements[near.atom.index()].covalent_radius() + BOND_TOLERANCE;
                        near.distance < limit
                    })
                    .map(move |near| (a, near.atom.index(), near.distance))
            })
            .collect();
        bonds.sort_by_key(|&(a, b, _)| (a, b));
        let mut neighbours = vec![Vec::new(); elements.len()];
        for (index, &(a, b, _)) in bonds.iter().enumerate() {
            neighbours[a].push((index, b));
            neighbours[b].push((index, a));
        }
        Graph {
            elements,
            bonds,
            neighbours,
        }
    }

    fn degree(&self, atom: usize) -> u8 {
        u8::try_from(self.neighbours[atom].len()).unwrap_or(u8::MAX)
    }
}

/// The charge and the valence that the guess gives an atom.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct State {
    charge: i8,
    valence: u8,
}

/// Returns the valences of a neutral atom of `element` that the guess
/// uses. An atom of period 2 keeps an octet, so it has only its lowest
/// normal valence.
fn neutral_valences(element: Element) -> &'static [u8] {
    let valences = element.normal_valences();
    match element.period().number() {
        1 | 2 => valences.get(..1).unwrap_or(valences),
        _ => valences,
    }
}

/// Returns the valences of an atom of `element` with `charge`.
fn valences(element: Element, charge: i8) -> &'static [u8] {
    match charge {
        0 => neutral_valences(element),
        _ => Atom {
            charge,
            ..Atom::new(element)
        }
        .valences(),
    }
}

/// Returns the first state of an atom of `element` with `degree` bonds,
/// as step 2 of [`guess_bonds`] describes.
fn first_state(element: Element, degree: u8) -> State {
    if element.normal_valences().is_empty() {
        return State {
            charge: 0,
            valence: degree,
        };
    }
    [0, 1, -1]
        .into_iter()
        .find_map(|charge| {
            valences(element, charge)
                .iter()
                .find(|&&valence| valence >= degree)
                .map(|&valence| State { charge, valence })
        })
        .unwrap_or(State {
            charge: 0,
            valence: degree,
        })
}

/// Returns a higher state for an atom in `state`, as step 4 of
/// [`guess_bonds`] describes, or `None`.
fn higher_state(element: Element, state: State) -> Option<State> {
    let neutral = (state.charge == 0)
        .then(|| {
            neutral_valences(element)
                .iter()
                .find(|&&valence| valence > state.valence)
        })
        .flatten()
        .map(|&valence| State { charge: 0, valence });
    let charged = || {
        (state.charge == 0)
            .then(|| {
                valences(element, 1)
                    .iter()
                    .find(|&&valence| valence > state.valence)
            })
            .flatten()
            .map(|&valence| State { charge: 1, valence })
    };
    neutral.or_else(charged)
}

/// Returns the charges that fit an atom of `element` with the bond order
/// sum `bond_sum`, in order of preference.
fn charges_for(element: Element, bond_sum: u8) -> Vec<i8> {
    let electronegative = element.electronegativity().unwrap_or(0.0)
        > Element::Carbon.electronegativity().unwrap_or(0.0);
    let order: [i8; 5] = if electronegative {
        [-1, 1, -2, 2, 3]
    } else {
        [1, -1, 2, -2, 3]
    };
    order
        .into_iter()
        .filter(|&charge| {
            valences(element, charge).contains(&bond_sum)
                || (bond_sum == 0
                    && element.is_metal()
                    && i16::from(charge) == i16::from(element.valence_electrons()))
        })
        .collect()
}

/// Returns the state of each atom and the extra order of each bond (0 for
/// single, 1 for double, 2 for triple), as steps 2 to 4 of
/// [`guess_bonds`] describe.
fn orders(graph: &Graph<'_>, total_charge: i32) -> Result<(Vec<State>, Vec<u8>), GuessError> {
    let atoms = graph.elements.len();
    let mut states: Vec<State> = (0..atoms)
        .map(|atom| first_state(graph.elements[atom], graph.degree(atom)))
        .collect();
    // Each round either succeeds, fails, or raises the valence of one atom.
    // A valence has at most a few higher values, so the loop ends.
    loop {
        let unfilled: Vec<u8> = (0..atoms)
            .map(|atom| states[atom].valence.saturating_sub(graph.degree(atom)))
            .collect();
        let (extra, left) = fill(graph, &unfilled);
        // The charge of each atom that stays unfilled, chosen so that the
        // total fits if it can.
        let fixed: i32 = (0..atoms)
            .filter(|atom| !left.contains(atom))
            .map(|atom| i32::from(states[atom].charge))
            .sum();
        let options: Vec<Vec<i8>> = left
            .iter()
            .map(|&atom| charges_for(graph.elements[atom], graph.degree(atom)))
            .collect();
        if let Some(position) = options.iter().position(Vec::is_empty) {
            return Err(GuessError::NoFit {
                atoms: vec![left[position]],
                total_charge,
            });
        }
        if let Some(charges) = choose(&options, total_charge - fixed) {
            // A positive carbon next to an atom that can carry the charge
            // is an iminium or oxonium form: the neighbour takes the charge
            // and a double bond to the carbon. Guanidinium is C=N⁺.
            let onium = left
                .iter()
                .zip(&charges)
                .filter(|&(&atom, &charge)| charge > 0 && graph.elements[atom] == Element::Carbon)
                .flat_map(|(&atom, _)| graph.neighbours[atom].iter())
                .filter(|&&(_, other)| !left.contains(&other))
                .filter_map(|&(bond, other)| {
                    higher_state(graph.elements[other], states[other])
                        .filter(|state| state.charge > 0)
                        .map(|state| (graph.bonds[bond].2, other, state))
                })
                // The shortest bond is the double bond.
                .min_by(|x, y| x.0.partial_cmp(&y.0).expect("finite distances"));
            if let Some((_, atom, state)) = onium {
                states[atom] = state;
                continue;
            }
            for (&atom, charge) in left.iter().zip(charges) {
                states[atom] = State {
                    charge,
                    valence: graph.degree(atom),
                };
            }
            return Ok((states, extra));
        }
        // The charges do not add up. Raise the valence of a neighbour of an
        // unfilled atom, the nearest first.
        let raise = left
            .iter()
            .flat_map(|&atom| {
                graph.neighbours[atom]
                    .iter()
                    .map(|&(bond, other)| (bond, other))
            })
            .filter(|&(_, other)| !left.contains(&other))
            .filter_map(|(bond, other)| {
                higher_state(graph.elements[other], states[other])
                    .map(|state| (state.charge, graph.bonds[bond].2, other, state))
            })
            .min_by(|x, y| {
                (x.0, x.1)
                    .partial_cmp(&(y.0, y.1))
                    .expect("finite distances")
            });
        match raise {
            Some((_, _, atom, state)) => states[atom] = state,
            None => {
                let atoms = if left.is_empty() {
                    (0..atoms)
                        .filter(|&atom| states[atom].charge != 0)
                        .collect()
                } else {
                    left
                };
                return Err(GuessError::NoFit {
                    atoms,
                    total_charge,
                });
            }
        }
    }
}

/// Chooses one charge from each list of `options` so that the charges
/// sum to `target`. Prefers the earlier options. Returns `None` if no
/// choice sums to `target`.
fn choose(options: &[Vec<i8>], target: i32) -> Option<Vec<i8>> {
    // For each reachable sum, the first choice found that reaches it. The
    // options are tried in order of preference.
    let mut reachable: Vec<(i32, Vec<i8>)> = vec![(0, Vec::new())];
    for choices in options {
        let mut next: Vec<(i32, Vec<i8>)> = Vec::new();
        for (sum, chosen) in &reachable {
            for &charge in choices {
                let sum = sum + i32::from(charge);
                if next.iter().all(|(reached, _)| *reached != sum) {
                    let mut chosen = chosen.clone();
                    chosen.push(charge);
                    next.push((sum, chosen));
                }
            }
        }
        reachable = next;
    }
    reachable
        .into_iter()
        .find(|(sum, _)| *sum == target)
        .map(|(_, chosen)| chosen)
}

/// Fills the unfilled valences with extra bond orders, as step 3 of
/// [`guess_bonds`] describes. Returns the extra order of each bond and the
/// atoms that stay unfilled, in order.
fn fill(graph: &Graph<'_>, unfilled: &[u8]) -> (Vec<u8>, Vec<usize>) {
    let mut extra = vec![0u8; graph.bonds.len()];
    let mut left = Vec::new();
    for group in groups(graph, unfilled) {
        let total: u32 = group.iter().map(|&atom| u32::from(unfilled[atom])).sum();
        // Atoms to leave unfilled, in order of preference: atoms with one
        // bond, then the most electronegative.
        let mut candidates = group.clone();
        candidates.sort_by(|&x, &y| {
            let key = |atom: usize| {
                (
                    graph.degree(atom) != 1,
                    -graph.elements[atom].electronegativity().unwrap_or(0.0),
                )
            };
            key(x)
                .partial_cmp(&key(y))
                .expect("finite electronegativities")
        });
        let found = (0..=MOST_LEFT.min(group.len())).find_map(|count| {
            subsets(&candidates, count).find_map(|out| {
                let rest: u32 = total
                    - out
                        .iter()
                        .map(|&atom| u32::from(unfilled[atom]))
                        .sum::<u32>();
                if !rest.is_multiple_of(2) {
                    return None;
                }
                let mut need = unfilled.to_vec();
                out.iter().for_each(|&atom| need[atom] = 0);
                let mut trial = extra.clone();
                let mut steps = 0;
                search(graph, &group, &mut need, &mut trial, &mut steps).then_some((trial, out))
            })
        });
        match found {
            Some((trial, out)) => {
                extra = trial;
                left.extend(out);
            }
            // No matching leaves at most `MOST_LEFT` atoms unfilled. Leave
            // the whole group unfilled, so that the error names it.
            None => left.extend(group),
        }
    }
    left.sort_unstable();
    (extra, left)
}

/// Returns the connected groups of atoms with unfilled valence, joined by
/// bonds between two such atoms.
fn groups(graph: &Graph<'_>, unfilled: &[u8]) -> Vec<Vec<usize>> {
    let mut seen = vec![false; unfilled.len()];
    let mut groups = Vec::new();
    for start in (0..unfilled.len()).filter(|&atom| unfilled[atom] > 0) {
        if std::mem::replace(&mut seen[start], true) {
            continue;
        }
        let mut group = vec![start];
        let mut stack = vec![start];
        while let Some(atom) = stack.pop() {
            for &(_, other) in &graph.neighbours[atom] {
                if unfilled[other] > 0 && !std::mem::replace(&mut seen[other], true) {
                    group.push(other);
                    stack.push(other);
                }
            }
        }
        group.sort_unstable();
        groups.push(group);
    }
    groups
}

/// Iterates over the subsets of `items` with `count` items, in
/// lexicographic order of their positions in `items`.
fn subsets(items: &[usize], count: usize) -> impl Iterator<Item = Vec<usize>> + '_ {
    let mut positions: Option<Vec<usize>> = (count <= items.len()).then(|| (0..count).collect());
    std::iter::from_fn(move || {
        let current = positions.clone()?;
        let subset = current.iter().map(|&p| items[p]).collect();
        // Advance to the next combination of positions.
        positions = (0..count)
            .rev()
            .find(|&i| current[i] < items.len() - count + i)
            .map(|i| {
                let mut next = current.clone();
                next[i] += 1;
                (i + 1..count).for_each(|j| next[j] = next[j - 1] + 1);
                next
            });
        Some(subset)
    })
}

/// Searches for extra bond orders that fill every valence in `need`
/// within `group`. On success, `extra` holds them and every `need` is 0.
fn search(
    graph: &Graph<'_>,
    group: &[usize],
    need: &mut [u8],
    extra: &mut [u8],
    steps: &mut usize,
) -> bool {
    *steps += 1;
    if *steps > STEPS {
        return false;
    }
    let options = |atom: usize, need: &[u8], extra: &[u8]| -> Vec<(usize, usize)> {
        let mut options: Vec<(usize, usize)> = graph.neighbours[atom]
            .iter()
            .copied()
            .filter(|&(bond, other)| need[other] > 0 && extra[bond] < 2)
            .collect();
        options.sort_by(|x, y| {
            graph.bonds[x.0]
                .2
                .partial_cmp(&graph.bonds[y.0].2)
                .expect("finite distances")
        });
        options
    };
    // The atom with the fewest ways to fill its valence goes first.
    let Some((atom, choices)) = group
        .iter()
        .filter(|&&atom| need[atom] > 0)
        .map(|&atom| (atom, options(atom, need, extra)))
        .min_by_key(|(_, choices)| choices.len())
    else {
        return true;
    };
    for (bond, other) in choices {
        extra[bond] += 1;
        need[atom] -= 1;
        need[other] -= 1;
        if search(graph, group, need, extra, steps) {
            return true;
        }
        extra[bond] -= 1;
        need[atom] += 1;
        need[other] += 1;
    }
    false
}
