//! Charges on atoms: the field they make around a molecule, and the
//! energy they have from each other.

use mm_algo::partial_charges;
use mm_core::{AtomId, AtomMap};
use mm_space::{AllAtom, Point3, Vec3};

use crate::Potential;
use crate::contacts::{self, Contacts};

/// The energy of two elementary charges one ångström apart, in kcal/mol.
pub const COULOMB: f64 = 332.063_713_3;

/// A charge at the place of each atom of a molecule, and the field they
/// make together.
///
/// The charges are in units of the elementary charge. They are usually
/// parts of one: how far each atom has drawn the electrons of its bonds
/// towards it or let them go. [`gasteiger`](Self::gasteiger) works them
/// out from the molecule's bonds, and [`new`](Self::new) takes them from
/// anywhere.
///
/// What the charges do at a point is the same whatever is there: the
/// [potential](Self::potential_at) is the energy a unit of positive
/// charge would have, and the [field](Self::field_at) the force on it.
/// This is what shows where a molecule would draw a positive ion and
/// where a negative one.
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
/// let oxygen = water.molecule.atoms().next().unwrap().id();
/// assert!(charges.charge(oxygen) < -0.4);
/// assert!(charges.total().abs() < 1e-9);
///
/// // Beyond the oxygen, away from the hydrogens, a positive charge is
/// // drawn in; beyond the hydrogens it is pushed away.
/// let away = charges.dipole().direction().unwrap();
/// let behind = Point3::ORIGIN - Vec3::from(away) * 3.0;
/// let ahead = Point3::ORIGIN + Vec3::from(away) * 3.0;
/// assert!(charges.potential_at(behind) < 0.0 && charges.potential_at(ahead) > 0.0);
/// ```
///
/// The energy the charges have from each other, as the atoms move, is
/// [`Coulomb`], which is made from these.
#[derive(Debug, Clone, PartialEq)]
pub struct PointCharges<'a> {
    all_atom: AllAtom<'a>,
    charges: AtomMap<f64>,
}

impl<'a> PointCharges<'a> {
    /// The partial charges of Gasteiger and Marsili
    /// ([`mm_algo::partial_charges`]), each at its atom's place.
    ///
    /// It takes an [`AllAtom`] because a hydrogen that is only counted
    /// has a charge and no place to put it: with every hydrogen an
    /// atom, the charges sum to the molecule's own.
    pub fn gasteiger(all_atom: AllAtom<'a>) -> PointCharges<'a> {
        PointCharges::new(all_atom, partial_charges(all_atom.molecule()))
    }

    /// `charges`, each at its atom's place: charges from anywhere, as
    /// those a quantum calculation gives.
    ///
    /// # Panics
    ///
    /// If `charges` is not for as many atoms as the molecule has.
    pub fn new(all_atom: AllAtom<'a>, charges: AtomMap<f64>) -> PointCharges<'a> {
        assert_eq!(charges.len(), all_atom.len(), "charges for other atoms");
        PointCharges { all_atom, charges }
    }

    /// The molecule the charges are on, in its shape.
    pub fn all_atom(&self) -> AllAtom<'a> {
        self.all_atom
    }

    /// Each atom's place and the charge there.
    fn each(&self) -> impl Iterator<Item = (Point3, f64)> + '_ {
        let at = self.all_atom.as_slice().iter();
        at.copied().zip(self.charges.values().iter().copied())
    }

    /// The charge on atom `id`.
    ///
    /// # Panics
    ///
    /// If `id` is out of range, which means it came from a different
    /// molecule.
    pub fn charge(&self, id: AtomId) -> f64 {
        self.charges[id]
    }

    /// The charge on every atom.
    pub fn charges(&self) -> &AtomMap<f64> {
        &self.charges
    }

    /// The charges added up: the charge of the molecule, if none of it
    /// is on hydrogens that are not atoms.
    pub fn total(&self) -> f64 {
        self.charges.values().iter().sum()
    }

    /// The dipole moment, in elementary charges times ångströms, from
    /// the negative end to the positive: each charge times how far it
    /// is from the middle of the atoms. One elementary charge times one
    /// ångström is 4.803 debye.
    ///
    /// Where it is measured from makes no difference when the charges
    /// sum to nothing. For an ion it does, and the middle of the atoms
    /// ([`Positions::centroid`](mm_space::Positions::centroid)) is the
    /// choice that moves and turns with the ion. For another, see
    /// [`dipole_about`](Self::dipole_about).
    pub fn dipole(&self) -> Vec3 {
        self.dipole_about(self.all_atom.centroid().unwrap_or(Point3::ORIGIN))
    }

    /// The [dipole moment](Self::dipole) measured from `centre`: each
    /// charge times how far it is from there.
    pub fn dipole_about(&self, centre: Point3) -> Vec3 {
        self.each()
            .fold(Vec3::ZERO, |sum, (at, charge)| sum + (at - centre) * charge)
    }

    /// The electrostatic potential at `point`: the energy, in kcal/mol,
    /// that a unit of positive charge would have there. Positive where a
    /// positive charge is pushed away, and negative where it is drawn
    /// in.
    ///
    /// The charges are points, so close to an atom this is not what the
    /// molecule's electrons would do, and at an atom's own place it is
    /// not finite. It is for points outside the atoms.
    pub fn potential_at(&self, point: Point3) -> f64 {
        COULOMB
            * self
                .each()
                .map(|(at, charge)| charge / point.distance(at))
                .sum::<f64>()
    }

    /// The electric field at `point`: the force, in kcal/mol/Å, on a
    /// unit of positive charge there. It points the way the
    /// [potential](Self::potential_at) falls fastest.
    pub fn field_at(&self, point: Point3) -> Vec3 {
        self.each().fold(Vec3::ZERO, |sum, (at, charge)| {
            let step = point - at;
            sum + step * (COULOMB * charge / step.length().powi(3))
        })
    }
}

/// The energy the charges on a molecule's atoms have from each other:
/// Coulomb's law between every two atoms not bonded to each other or to
/// a common atom.
///
/// [`Uff`](crate::Uff) has no such term, and this is one to add to it:
/// two potentials together are a potential.
///
/// ```
/// use mm_sim::{Contacts, Coulomb, Limits, PointCharges, Potential, Uff, minimise};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// // Glycine as it is in water, with a charge at each end.
/// let glycine = mm_parse::smiles::parse("[NH3+]CC(=O)[O-]").unwrap().into_molecule();
/// let points = [[-1.9, 0.3, 0.0], [-0.6, -0.5, 0.0], [0.6, 0.4, 0.0], [0.5, 1.6, 0.0], [1.7, -0.2, 0.0]];
/// let positions = Positions::from_points(points.map(Point3::from)).unwrap();
/// let glycine = add_hydrogens(Conformer::new(&glycine, &positions).unwrap()).unwrap();
///
/// let uff = Uff::assign(glycine.all_atom()).unwrap();
/// let charges = PointCharges::gasteiger(glycine.all_atom());
/// let coulomb = Coulomb::new(&charges, Contacts::All);
/// // The two ends draw each other.
/// assert!(coulomb.energy(glycine.positions.as_slice()) < 0.0);
///
/// let both = (&uff, &coulomb);
/// let settled = minimise(&both, &glycine.positions, Limits::default()).unwrap();
/// assert!(settled.energy < both.energy(glycine.positions.as_slice()));
/// ```
///
/// The charges do not change as the atoms move, and there is nothing
/// between the atoms but empty space unless
/// [`in_dielectric`](Self::in_dielectric) says otherwise. UFF's
/// parameters were not fitted with charges beside them, so the sum is a
/// rough thing: use it to see what charges do to a shape, not to
/// measure it.
#[derive(Debug, Clone, PartialEq)]
pub struct Coulomb {
    atoms: usize,
    /// Each pair of atoms, and the energy they have one ångström apart.
    pairs: Vec<(usize, usize, f64)>,
}

impl Coulomb {
    /// The energy `charges` have from each other, between the pairs of
    /// atoms `contacts` says.
    ///
    /// The charges are those of [`PointCharges`], which knows the
    /// molecule they are on: so the field around a molecule and the
    /// energy within it come from the same charges, worked out once.
    /// Only which atom has which charge is kept, not where the atoms
    /// were.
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
        }
    }

    /// The same charges in a medium that weakens what they do to each
    /// other by `permittivity`: 1 for empty space, about 80 for water.
    pub fn in_dielectric(mut self, permittivity: f64) -> Coulomb {
        for pair in &mut self.pairs {
            pair.2 /= permittivity;
        }
        self
    }
}

impl Potential for Coulomb {
    fn atoms(&self) -> usize {
        self.atoms
    }

    fn add_forces(&self, positions: &[Point3], forces: &mut [Vec3]) -> f64 {
        assert_eq!(positions.len(), self.atoms, "positions for other atoms");
        assert_eq!(forces.len(), self.atoms, "forces for other atoms");
        let mut energy = 0.0;
        for &(a, b, strength) in &self.pairs {
            let step = positions[a] - positions[b];
            let length = step.length();
            if length == 0.0 {
                continue;
            }
            energy += strength / length;
            let push = step * (strength / length.powi(3));
            forces[a] += push;
            forces[b] -= push;
        }
        energy
    }
}
