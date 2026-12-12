//! Point charges on atoms: the electric field of the charges around a
//! molecule, and the electrostatic energy between them.

use mm_algo::partial_charges;
use mm_core::{AtomId, AtomMap};
use mm_space::{AllAtom, Point3, Vec3};

use crate::Potential;
use crate::contacts::{self, Contacts};
use crate::potential::UNDEFINED;

/// The Coulomb constant: the electrostatic energy of two elementary
/// charges 1 Å apart, in kcal/mol.
pub const COULOMB: f64 = 332.063_713_3;

/// A point charge at the position of each atom of a molecule, and the
/// electric field of the charges.
///
/// The charges are in units of the elementary charge. They are usually
/// partial charges: fractions of a charge that describe the polarisation
/// of the bonding electrons towards or away from each atom.
/// [`gasteiger`](Self::gasteiger) calculates them from the bonds of the
/// molecule, and [`new`](Self::new) accepts charges from any source.
///
/// [`potential_at`](Self::potential_at) returns the electrostatic
/// potential at a point: the energy of a unit positive test charge
/// at that point. [`field_at`](Self::field_at) returns the electric
/// field: the force on that test charge. Use them to find the
/// regions of a molecule that attract cations or anions.
///
/// [`Coulomb`], which is made from a `PointCharges`, is the
/// electrostatic energy between the charges as a function of the atom
/// positions.
///
/// # Examples
///
/// ```
/// use mm_sim::PointCharges;
/// use mm_space::{Conformer, Point3, Positions, Vec3, add_hydrogens};
///
/// let water = mm_parse::smiles::parse("O").unwrap().into_molecule();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
///
/// let charges = PointCharges::gasteiger(water.all_atom());
/// let oxygen = water.molecule().atoms().next().unwrap().id();
/// assert!(charges.charge(oxygen) < -0.4);
/// assert!(charges.total().abs() < 1e-9);
///
/// // On the oxygen side, opposite the hydrogens, a positive charge is
/// // attracted. On the hydrogen side it is repelled.
/// let away = charges.dipole().direction().unwrap();
/// let behind = Point3::ORIGIN - Vec3::from(away) * 3.0;
/// let ahead = Point3::ORIGIN + Vec3::from(away) * 3.0;
/// assert!(charges.potential_at(behind) < 0.0 && charges.potential_at(ahead) > 0.0);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct PointCharges<'a> {
    all_atom: AllAtom<'a>,
    charges: AtomMap<f64>,
}

impl<'a> PointCharges<'a> {
    /// Calculates the Gasteiger–Marsili partial charges
    /// ([`mm_algo::partial_charges`]) and puts each at the position of
    /// its atom.
    ///
    /// Takes an [`AllAtom`] because an implicit hydrogen has a partial
    /// charge but no position. When every hydrogen is explicit, the
    /// partial charges sum to the formal charge of the molecule.
    pub fn gasteiger(all_atom: AllAtom<'a>) -> PointCharges<'a> {
        PointCharges::new(all_atom, partial_charges(all_atom.molecule()))
    }

    /// Puts each of `charges` at the position of its atom. The charges
    /// can be from any source, such as a quantum-chemical calculation.
    ///
    /// # Panics
    ///
    /// Panics if the length of `charges` is not equal to the number of
    /// atoms in the molecule.
    pub fn new(all_atom: AllAtom<'a>, charges: AtomMap<f64>) -> PointCharges<'a> {
        assert_eq!(charges.len(), all_atom.len(), "charges for other atoms");
        PointCharges { all_atom, charges }
    }

    /// Returns the all-atom conformer that the charges are on.
    pub fn all_atom(&self) -> AllAtom<'a> {
        self.all_atom
    }

    /// Iterates over the position and charge of each atom.
    fn each(&self) -> impl Iterator<Item = (Point3, f64)> + '_ {
        let at = self.all_atom.as_slice().iter();
        at.copied().zip(self.charges.values().iter().copied())
    }

    /// Returns the charge on atom `id`, in elementary charges.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range. This occurs when the id is from
    /// a different molecule.
    pub fn charge(&self, id: AtomId) -> f64 {
        self.charges[id]
    }

    /// Returns the charge on every atom.
    pub fn charges(&self) -> &AtomMap<f64> {
        &self.charges
    }

    /// Returns the sum of the charges. This is the net charge of the
    /// molecule when no part of it is on implicit hydrogens, which an
    /// [`AllAtom`] guarantees.
    pub fn total(&self) -> f64 {
        self.charges.values().iter().sum()
    }

    /// Calculates the dipole moment about the centroid of the atoms, in
    /// elementary charges times ångströms (1 e·Å = 4.803 debye).
    ///
    /// The dipole moment is the sum of each charge multiplied by its
    /// displacement from the centroid. It points from the negative end
    /// of the molecule to the positive end.
    ///
    /// If the charges sum to zero, the result does not depend on the
    /// reference point. For an ion it does. The centroid
    /// ([`Positions::centroid`](mm_space::Positions::centroid)) is a
    /// reference point that translates and rotates with the ion. To use
    /// a different reference point, see
    /// [`dipole_about`](Self::dipole_about).
    pub fn dipole(&self) -> Vec3 {
        self.dipole_about(self.all_atom.centroid().unwrap_or(Point3::ORIGIN))
    }

    /// Calculates the [dipole moment](Self::dipole) about `centre`: the
    /// sum of each charge multiplied by its displacement from `centre`.
    pub fn dipole_about(&self, centre: Point3) -> Vec3 {
        self.each()
            .fold(Vec3::ZERO, |sum, (at, charge)| sum + (at - centre) * charge)
    }

    /// Calculates the electrostatic potential at `point`: the energy, in
    /// kcal/mol, of a unit positive test charge at that point.
    ///
    /// The potential is positive where a positive charge is repelled and
    /// negative where it is attracted.
    ///
    /// The model uses point charges, so the result is not accurate close
    /// to an atom, where the real electron density has a finite extent.
    /// At the position of an atom the result is not finite. Use this
    /// method for points outside the atoms.
    pub fn potential_at(&self, point: Point3) -> f64 {
        COULOMB
            * self
                .each()
                .map(|(at, charge)| charge / point.distance(at))
                .sum::<f64>()
    }

    /// Calculates the electric field at `point`: the force, in
    /// kcal/mol/Å, on a unit positive test charge at that point.
    ///
    /// The field is the negative gradient of the
    /// [potential](Self::potential_at).
    pub fn field_at(&self, point: Point3) -> Vec3 {
        self.each().fold(Vec3::ZERO, |sum, (at, charge)| {
            let step = point - at;
            sum + step * (COULOMB * charge / step.length().powi(3))
        })
    }
}

/// The electrostatic energy between the charges on the atoms of a
/// molecule, as a [`Potential`].
///
/// The energy is the sum of Coulomb's law over the pairs of atoms that
/// [`Contacts`] selects. No pair has atoms that are bonded to each other
/// or to a common atom. Two charged atoms of a pair at the same position
/// have an infinite energy and an undefined (NaN) force.
///
/// [`Uff`](crate::Uff) has no electrostatic term. To add this one, use
/// the tuple `(&uff, &coulomb)`: a pair of potentials is a potential
/// that is the sum of the two.
///
/// The charges are fixed: they do not change when the atoms move. The
/// medium between the atoms is vacuum unless you call
/// [`in_dielectric`](Self::in_dielectric) or
/// [`in_distance_dielectric`](Self::in_distance_dielectric). The UFF
/// parameters were not
/// fitted together with charges, so the sum of the two potentials is
/// approximate. Use it to see the qualitative effect of the charges on
/// a conformation, not for quantitative energies.
///
/// In vacuum, two groups with opposite formal charges attract each other
/// much more strongly than they do in a solvent, and a flexible molecule
/// folds until they touch. To minimise a molecule without solvent, use
/// [`in_distance_dielectric`](Self::in_distance_dielectric).
///
/// # Examples
///
/// ```
/// use mm_sim::{Contacts, Coulomb, Limits, PointCharges, Potential, Uff, minimise};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// // Glycine as the zwitterion, the form it has in water.
/// let glycine = mm_parse::smiles::parse("[NH3+]CC(=O)[O-]").unwrap().into_molecule();
/// let points = [[-1.9, 0.3, 0.0], [-0.6, -0.5, 0.0], [0.6, 0.4, 0.0], [0.5, 1.6, 0.0], [1.7, -0.2, 0.0]];
/// let positions = Positions::from_points(points.map(Point3::from)).unwrap();
/// let glycine = add_hydrogens(Conformer::new(&glycine, &positions).unwrap()).unwrap();
///
/// let mut uff = Uff::assign(glycine.all_atom()).unwrap();
/// let charges = PointCharges::gasteiger(glycine.all_atom());
/// let mut coulomb = Coulomb::new(&charges, Contacts::All);
/// // The two charged groups attract each other.
/// assert!(coulomb.energy(glycine.positions().as_slice()) < 0.0);
///
/// let mut both = (&mut uff, &mut coulomb);
/// let settled = minimise(&mut both, glycine.positions(), Limits::default()).unwrap();
/// assert!(settled.energy < both.energy(glycine.positions().as_slice()));
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Coulomb {
    atoms: usize,
    /// Each pair of atoms as two indices, and the energy of the pair at
    /// a distance of 1 Å, in kcal/mol.
    pairs: Vec<(usize, usize, f64)>,
    screening: Screening,
}

/// How the relative permittivity of the medium depends on the distance
/// between two charges.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Screening {
    /// The permittivity is the same at every distance. The energy of a
    /// pair is proportional to `1/r`.
    Constant,
    /// The permittivity is proportional to the distance. The energy of a
    /// pair is proportional to `1/r²`.
    Distance,
}

impl Coulomb {
    /// Makes the electrostatic potential of `charges` for the pairs of
    /// atoms that `contacts` selects.
    ///
    /// The function takes a [`PointCharges`], which holds the molecule
    /// of the charges. The field around a molecule and the energy inside
    /// it can therefore use the same charges, calculated once. The
    /// result keeps the charge of each atom but not the positions of the
    /// atoms.
    pub fn new(charges: &PointCharges<'_>, contacts: Contacts) -> Coulomb {
        let all_atom = charges.all_atom();
        let charges = charges.charges().values();
        let pairs = contacts::pairs(all_atom, contacts)
            .into_iter()
            .map(|(a, b)| (a, b, COULOMB * charges[a] * charges[b]))
            .filter(|&(_, _, energy)| energy != 0.0)
            .collect();
        Coulomb {
            atoms: all_atom.len(),
            pairs,
            screening: Screening::Constant,
        }
    }

    /// Returns the same potential in a medium of relative permittivity
    /// `permittivity`, which divides every pair energy. The value is 1
    /// for vacuum and about 80 for water.
    pub fn in_dielectric(mut self, permittivity: f64) -> Coulomb {
        for pair in &mut self.pairs {
            pair.2 /= permittivity;
        }
        self
    }

    /// Returns the same potential in a medium whose relative permittivity
    /// increases with distance: `slope` multiplied by the distance
    /// between the two charges in ångströms. The energy of a pair is then
    /// proportional to `1/r²`, not to `1/r`.
    ///
    /// This is a simple model of a solvent that is not there. Two charges
    /// that are close interact almost as in vacuum, and two charges that
    /// are far apart interact weakly, as if solvent were between them. A
    /// common value of `slope` is 4.
    ///
    /// ```
    /// use mm_sim::{Contacts, Coulomb, PointCharges, Potential};
    /// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
    ///
    /// // A sodium ion and a chloride ion, 5 Å apart.
    /// let salt = mm_parse::smiles::parse("[Na+].[Cl-]").unwrap().into_molecule();
    /// let points = [[0.0, 0.0, 0.0], [5.0, 0.0, 0.0]];
    /// let positions = Positions::from_points(points.map(Point3::from)).unwrap();
    /// let salt = add_hydrogens(Conformer::new(&salt, &positions).unwrap()).unwrap();
    ///
    /// let charges = PointCharges::gasteiger(salt.all_atom());
    /// let mut vacuum = Coulomb::new(&charges, Contacts::All);
    /// let mut screened = vacuum.clone().in_distance_dielectric(4.0);
    /// // At 5 Å the relative permittivity is 20.
    /// let at = salt.positions().as_slice();
    /// assert!((screened.energy(at) - vacuum.energy(at) / 20.0).abs() < 1e-9);
    /// ```
    pub fn in_distance_dielectric(mut self, slope: f64) -> Coulomb {
        for pair in &mut self.pairs {
            pair.2 /= slope;
        }
        self.screening = Screening::Distance;
        self
    }
}

impl Potential for Coulomb {
    fn atoms(&self) -> usize {
        self.atoms
    }

    fn add_forces(&mut self, positions: &[Point3], forces: &mut [Vec3]) -> f64 {
        assert_eq!(positions.len(), self.atoms, "positions for other atoms");
        assert_eq!(forces.len(), self.atoms, "forces for other atoms");
        let mut energy = 0.0;
        for &(a, b, strength) in &self.pairs {
            let step = positions[a] - positions[b];
            let length = step.length();
            if length == 0.0 {
                // The energy is infinite and the force has no direction.
                energy += strength.signum() * f64::INFINITY;
                forces[a] += UNDEFINED;
                forces[b] += UNDEFINED;
                continue;
            }
            // `push` is the negative gradient of the pair energy with
            // respect to the position of atom `a`.
            let push = match self.screening {
                Screening::Constant => {
                    energy += strength / length;
                    step * (strength / length.powi(3))
                }
                Screening::Distance => {
                    energy += strength / length.powi(2);
                    step * (2.0 * strength / length.powi(4))
                }
            };
            forces[a] += push;
            forces[b] -= push;
        }
        energy
    }
}
