//! The self-consistent field: orbitals that are the lowest in energy an
//! electron can have in the field of the nuclei and of the electrons in
//! those same orbitals.

use mm_core::{AtomId, AtomMap, Element};
use mm_space::{AllAtom, Point3, Vec3};
use thiserror::Error;

use crate::BOHR;
use crate::basis::{self, Function};
use crate::integrals::{Coulomb, Pair, kinetic};
use crate::matrix::{Matrix, solve};

/// When to stop looking for the self-consistent field.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Limits {
    /// Stop once a round changes the energy by less than this, in
    /// hartree,
    pub energy: f64,
    /// and the orbitals are this near to being their own field's: no
    /// element of the Fock and density matrices' commutator is greater.
    pub residual: f64,
    /// Stop after this many rounds, wherever that has got to.
    pub rounds: usize,
}

impl Default for Limits {
    /// An energy steady to 10⁻⁹ hartree and a residual of 10⁻⁶, or 100
    /// rounds.
    fn default() -> Limits {
        Limits {
            energy: 1e-9,
            residual: 1e-6,
            rounds: 100,
        }
    }
}

/// Why there is no Hartree–Fock energy for a molecule.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum NotComputed {
    /// Atoms of elements the basis does not cover: any after argon.
    #[error("there are no basis functions for {} of the atoms", atoms.len())]
    NoBasis {
        /// In order of atom.
        atoms: Vec<AtomId>,
    },
    /// An odd number of electrons cannot be paired, and this pairs them
    /// all.
    #[error("{electrons} electrons cannot all be paired")]
    OpenShell { electrons: u32 },
    /// The molecule's charge leaves fewer electrons than none, or more
    /// than its orbitals hold.
    #[error("{electrons} electrons do not go into {orbitals} orbitals")]
    Electrons { electrons: i64, orbitals: usize },
    /// Two nuclei in one place, whose repulsion has no end.
    #[error("atoms {a} and {b} are in the same place")]
    Coincident { a: AtomId, b: AtomId },
}

/// A nucleus: its charge, and where it is in bohr.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Nucleus {
    charge: f64,
    at: [f64; 3],
}

/// What [`hartree_fock`] found: a molecule's energy and orbitals with
/// its nuclei held where they are.
#[derive(Debug, Clone, PartialEq)]
pub struct HartreeFock {
    /// The energy, in hartree: of the electrons, and of the nuclei
    /// pushing each other apart. Zero is every nucleus and electron far
    /// from all the others and still.
    pub energy: f64,
    /// The part of [`energy`](Self::energy) that is the nuclei pushing
    /// each other apart, in hartree.
    pub nuclear_repulsion: f64,
    /// The energy of each orbital, lowest first, in hartree: as many as
    /// there are basis functions.
    pub orbital_energies: Vec<f64>,
    /// How many of the orbitals hold electrons, two each: the lowest.
    pub occupied: usize,
    /// How many rounds were taken.
    pub rounds: usize,
    /// Whether the field became self-consistent, as against the rounds
    /// running out.
    pub converged: bool,
    nuclei: Vec<Nucleus>,
    functions: Vec<Function>,
    /// Every two functions' product, the second no later than the first,
    /// by [`triangle`].
    pairs: Vec<Pair>,
    overlap: Matrix,
    /// How many electrons each product of two functions holds.
    density: Matrix,
}

/// Where the pair `(i, j)`, `j` no greater than `i`, is in a list of
/// such pairs.
fn triangle(i: usize, j: usize) -> usize {
    let (i, j) = if i >= j { (i, j) } else { (j, i) };
    i * (i + 1) / 2 + j
}

/// Finds the energy and orbitals of a molecule by the restricted
/// Hartree–Fock method in the STO-3G basis.
///
/// Each electron is taken to move in the field of the nuclei and the
/// average of the other electrons, two to an orbital, and the orbitals
/// are sums of a few fixed functions on each atom. So this wants
///
/// - every hydrogen as an atom with a place, which is what an
///   [`AllAtom`] says;
/// - elements no heavier than argon;
/// - an even number of electrons. The count is the nuclei's charges
///   less the molecule's own charge, the sum of its atoms' formal
///   charges. All are paired, so a molecule that is not a singlet, as
///   O₂ is not, is given the energy of the singlet it is not.
///
/// The bonds of the molecule are not looked at: only where the nuclei
/// are, and how many electrons there are.
///
/// The work grows as the fourth power of the number of basis functions,
/// and nothing is done to tame that but leaving out pairs of functions
/// too far apart to overlap. Built for release, water takes no time,
/// benzene or an amino acid a second, and a nucleotide a minute or two:
/// about where patience ends.
///
/// The field is found by rounds of making orbitals from the last
/// round's field, started from the nuclei's field alone and steered by
/// Pulay's DIIS. If the rounds run out, what there is is given, with
/// [`converged`](HartreeFock::converged) false.
pub fn hartree_fock(all_atom: AllAtom<'_>, limits: Limits) -> Result<HartreeFock, NotComputed> {
    let molecule = all_atom.molecule();
    let no_basis: Vec<AtomId> = molecule
        .atoms()
        .filter(|atom| !basis::covers(atom.element))
        .map(|atom| atom.id())
        .collect();
    if !no_basis.is_empty() {
        return Err(NotComputed::NoBasis { atoms: no_basis });
    }
    let ids: Vec<AtomId> = molecule.atoms().map(|atom| atom.id()).collect();
    let elements: Vec<Element> = molecule.atoms().map(|atom| atom.element).collect();
    let nuclei: Vec<Nucleus> = molecule
        .atoms()
        .map(|atom| {
            let at: [f64; 3] = all_atom.position(atom.id()).into();
            Nucleus {
                charge: f64::from(atom.element.atomic_number()),
                at: at.map(|x| x / BOHR),
            }
        })
        .collect();
    for (i, a) in nuclei.iter().enumerate() {
        for (j, b) in nuclei.iter().enumerate().skip(i + 1) {
            if distance(a.at, b.at) < 1e-3 {
                return Err(NotComputed::Coincident {
                    a: ids[i],
                    b: ids[j],
                });
            }
        }
    }

    let mut functions = Vec::new();
    for (index, (element, nucleus)) in elements.iter().zip(&nuclei).enumerate() {
        basis::add_functions(*element, index, nucleus.at, &mut functions);
    }
    let protons: i64 = elements
        .iter()
        .map(|element| i64::from(element.atomic_number()))
        .sum();
    let charge: i64 = molecule.atoms().map(|atom| i64::from(atom.charge)).sum();
    let electrons = protons - charge;
    let orbitals = functions.len();
    let fits = u32::try_from(electrons)
        .ok()
        .filter(|&electrons| electrons as usize <= 2 * orbitals);
    let Some(electrons) = fits else {
        return Err(NotComputed::Electrons {
            electrons,
            orbitals,
        });
    };
    if electrons % 2 == 1 {
        return Err(NotComputed::OpenShell { electrons });
    }
    Ok(solve_field(
        nuclei,
        functions,
        electrons as usize / 2,
        limits,
    ))
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt()
}

/// The repulsion of every two pairs of functions, the second pair no
/// later than the first: `(ij|kl)` at [`triangle`] of the two pairs'
/// own places.
fn repulsions(pairs: &[Pair]) -> Vec<f64> {
    let mut coulomb = Coulomb::new();
    // No repulsion is greater than the root of the product of each
    // pair's with itself, so most between far pairs need not be done.
    let bound: Vec<f64> = pairs
        .iter()
        .map(|pair| pair.repulsion(pair, &mut coulomb).abs().sqrt())
        .collect();
    let mut all = vec![0.0; triangle(pairs.len(), 0)];
    for (p, first) in pairs.iter().enumerate() {
        for (q, second) in pairs.iter().enumerate().take(p + 1) {
            if bound[p] * bound[q] > 1e-12 {
                all[triangle(p, q)] = first.repulsion(second, &mut coulomb);
            }
        }
    }
    all
}

/// The orbitals `fock` gives, with `to_orthogonal` to take the basis to
/// one whose functions do not overlap: their energies, lowest first,
/// and each as a column of how much of each basis function it holds.
fn orbitals(fock: &Matrix, to_orthogonal: &Matrix) -> (Vec<f64>, Matrix) {
    let (energies, vectors) = to_orthogonal
        .transposed()
        .times(fock)
        .times(to_orthogonal)
        .eigen();
    (energies, to_orthogonal.times(&vectors))
}

/// Two electrons in each of the first `occupied` orbitals, as how many
/// electrons each product of two basis functions holds.
fn density(orbitals: &Matrix, occupied: usize) -> Matrix {
    Matrix::from_fn(orbitals.side(), |i, j| {
        2.0 * (0..occupied)
            .map(|k| orbitals[(i, k)] * orbitals[(j, k)])
            .sum::<f64>()
    })
}

fn solve_field(
    nuclei: Vec<Nucleus>,
    functions: Vec<Function>,
    occupied: usize,
    limits: Limits,
) -> HartreeFock {
    let side = functions.len();
    let mut pairs = Vec::with_capacity(triangle(side, 0));
    for i in 0..side {
        for j in 0..=i {
            pairs.push(Pair::new(&functions[i], &functions[j]));
        }
    }
    let mut coulomb = Coulomb::new();
    let overlap = Matrix::from_fn(side, |i, j| pairs[triangle(i, j)].overlap());
    // An electron alone with the nuclei: its motion, and their pull.
    let core = Matrix::from_fn(side, |i, j| {
        let (i, j) = (i.max(j), i.min(j));
        let pull: f64 = nuclei
            .iter()
            .map(|nucleus| {
                nucleus.charge * pairs[triangle(i, j)].potential_at(nucleus.at, &mut coulomb)
            })
            .sum();
        kinetic(&functions[i], &functions[j]) - pull
    });
    let repulsions = repulsions(&pairs);
    let repulsion = |i, j, k, l| repulsions[triangle(triangle(i, j), triangle(k, l))];

    let mut nuclear_repulsion = 0.0;
    for (i, a) in nuclei.iter().enumerate() {
        for b in &nuclei[i + 1..] {
            nuclear_repulsion += a.charge * b.charge / distance(a.at, b.at);
        }
    }

    // The overlap matrix to the power of minus a half.
    let (values, vectors) = overlap.eigen();
    let to_orthogonal = Matrix::from_fn(side, |i, j| {
        (0..side)
            .map(|k| vectors[(i, k)] * vectors[(j, k)] / values[k].sqrt())
            .sum()
    });

    let fock_of = |density: &Matrix| {
        Matrix::from_fn(side, |i, j| {
            let mut sum = core[(i, j)];
            for k in 0..side {
                for l in 0..side {
                    sum += density[(k, l)] * (repulsion(i, j, k, l) - 0.5 * repulsion(i, k, j, l));
                }
            }
            sum
        })
    };

    let mut density_now = density(&orbitals(&core, &to_orthogonal).1, occupied);
    // The last few Fock matrices and how far each was from its own
    // field: what DIIS mixes the next from.
    let mut history: Vec<(Matrix, Matrix)> = Vec::new();
    let mut last_energy = f64::INFINITY;
    let mut rounds = 0;
    let (fock, energy, converged) = loop {
        let fock = fock_of(&density_now);
        let energy = 0.5 * (density_now.dot(&core) + density_now.dot(&fock));
        let fds = fock.times(&density_now).times(&overlap);
        let error = to_orthogonal
            .transposed()
            .times(&Matrix::from_fn(side, |i, j| fds[(i, j)] - fds[(j, i)]))
            .times(&to_orthogonal);
        let residual = error.values().iter().fold(0.0_f64, |m, e| m.max(e.abs()));
        let settled = (energy - last_energy).abs() < limits.energy && residual < limits.residual;
        if settled || rounds >= limits.rounds || !energy.is_finite() {
            break (fock, energy, settled);
        }
        rounds += 1;
        last_energy = energy;

        history.push((fock.clone(), error));
        if history.len() > 8 {
            history.remove(0);
        }
        let mixed = mix(&history).unwrap_or(fock);
        density_now = density(&orbitals(&mixed, &to_orthogonal).1, occupied);
    };
    let (orbital_energies, _) = orbitals(&fock, &to_orthogonal);

    HartreeFock {
        energy: energy + nuclear_repulsion,
        nuclear_repulsion,
        orbital_energies,
        occupied,
        rounds,
        converged,
        nuclei,
        functions,
        pairs,
        overlap,
        density: density_now,
    }
}

/// The mixture of the Fock matrices of `history` whose error, were the
/// errors mixed the same way, is least: Pulay's direct inversion in the
/// iterative subspace. `None` if the errors are too alike to tell apart.
fn mix(history: &[(Matrix, Matrix)]) -> Option<Matrix> {
    let n = history.len();
    let mut a = vec![vec![0.0; n + 1]; n + 1];
    let mut b = vec![0.0; n + 1];
    for i in 0..n {
        for j in 0..n {
            a[i][j] = history[i].1.dot(&history[j].1);
        }
        a[i][n] = -1.0;
        a[n][i] = -1.0;
    }
    b[n] = -1.0;
    let weights = solve(a, b)?;
    let side = history[0].0.side();
    Some(Matrix::from_fn(side, |i, j| {
        history
            .iter()
            .zip(&weights)
            .map(|((fock, _), weight)| weight * fock[(i, j)])
            .sum()
    }))
}

impl HartreeFock {
    /// The energy of the highest orbital that holds electrons, in
    /// hartree, or `None` if there are no electrons. Less its sign, it
    /// is roughly what taking an electron away costs.
    pub fn homo(&self) -> Option<f64> {
        let highest = self.occupied.checked_sub(1)?;
        self.orbital_energies.get(highest).copied()
    }

    /// The energy of the lowest orbital that holds none, in hartree, or
    /// `None` if every orbital is full.
    pub fn lumo(&self) -> Option<f64> {
        self.orbital_energies.get(self.occupied).copied()
    }

    /// The charge on each atom, in units of the elementary charge, as
    /// Mulliken shared the electrons out: those of a product of two
    /// functions on one atom to that atom, and those of a product
    /// across two atoms half to each.
    ///
    /// They sum to the molecule's charge. They are a way of reading the
    /// density and no more: another basis gives other charges for the
    /// same molecule.
    pub fn mulliken_charges(&self) -> AtomMap<f64> {
        let held = self.density.times(&self.overlap);
        let mut charges: Vec<f64> = self.nuclei.iter().map(|nucleus| nucleus.charge).collect();
        for (i, function) in self.functions.iter().enumerate() {
            charges[function.atom] -= held[(i, i)];
        }
        charges.into_iter().collect()
    }

    /// The dipole moment, in elementary charges times ångströms, from
    /// the negative end to the positive. Times [`DEBYE`](crate::DEBYE)
    /// it is in debye.
    ///
    /// Where it is measured from makes no difference for a molecule
    /// with no charge. For an ion it does, and this measures from the
    /// middle of the nuclei, each counted the same, which moves and
    /// turns with the ion. For another place, see
    /// [`dipole_about`](Self::dipole_about).
    pub fn dipole(&self) -> Vec3 {
        let mut middle = [0.0; 3];
        for nucleus in &self.nuclei {
            for (middle, at) in middle.iter_mut().zip(nucleus.at) {
                *middle += at * BOHR / self.nuclei.len() as f64;
            }
        }
        self.dipole_about(Point3::from(middle))
    }

    /// The [dipole moment](Self::dipole) measured from `centre`, a
    /// point in ångströms.
    pub fn dipole_about(&self, centre: Point3) -> Vec3 {
        let from_origin = self.dipole_about_origin();
        // Moving the point it is measured from changes it by the
        // charge of the whole times the move.
        let electrons: f64 = 2.0 * self.occupied as f64;
        let charge = self.nuclei.iter().map(|n| n.charge).sum::<f64>() - electrons;
        from_origin - (centre - Point3::ORIGIN) * charge
    }

    fn dipole_about_origin(&self) -> Vec3 {
        let mut dipole = [0.0; 3];
        for nucleus in &self.nuclei {
            for (dipole, at) in dipole.iter_mut().zip(nucleus.at) {
                *dipole += nucleus.charge * at;
            }
        }
        for i in 0..self.functions.len() {
            for j in 0..self.functions.len() {
                let moment = self.pairs[triangle(i, j)].moment();
                for (dipole, moment) in dipole.iter_mut().zip(moment) {
                    *dipole -= self.density[(i, j)] * moment;
                }
            }
        }
        Vec3::from(dipole.map(|x| x * BOHR))
    }

    /// The electrostatic potential at `point`: the energy, in hartree,
    /// that a unit of positive charge would have there, from the nuclei
    /// and from the electrons where the orbitals have them. Positive
    /// where a proton would be pushed away.
    ///
    /// At a nucleus it is not finite.
    pub fn potential_at(&self, point: Point3) -> f64 {
        let point: [f64; 3] = point.into();
        let point = point.map(|x| x / BOHR);
        let nuclei: f64 = self
            .nuclei
            .iter()
            .map(|nucleus| nucleus.charge / distance(nucleus.at, point))
            .sum();
        let mut coulomb = Coulomb::new();
        let mut electrons = 0.0;
        for i in 0..self.functions.len() {
            for j in 0..=i {
                // Each pair of two different functions stands for both
                // ways round.
                let twice = if i == j { 1.0 } else { 2.0 };
                electrons += twice
                    * self.density[(i, j)]
                    * self.pairs[triangle(i, j)].potential_at(point, &mut coulomb);
            }
        }
        nuclei - electrons
    }
}
