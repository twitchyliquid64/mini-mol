//! Steric clashes: pairs of atoms that are too close together.

use mm_core::{AtomId, AtomMap, AtomRef, Element, Molecule};

use crate::conformer::Conformer;
use crate::grid::Grid;

/// The usual tolerance to pass to [`clashes`], in ångströms: two atoms
/// clash if they overlap by more than this. The value, 0.4 Å, is the
/// cutoff of the MolProbity clash score.
pub const CLASH_TOLERANCE: f64 = 0.4;

/// The reduction of the allowed distance between the two atoms of a
/// possible hydrogen bond, in ångströms. For example, in an O–H···O
/// hydrogen bond the hydrogen is 1.8 to 2.0 Å from the acceptor oxygen,
/// but the sum of their van der Waals radii is 2.6 Å.
const HYDROGEN_BOND: f64 = 0.6;

/// The largest number of bonds between two atoms for which the pair is
/// never a clash. The bonds between such atoms constrain their distance.
const BONDS_APART: usize = 3;

/// A pair of atoms that are closer together than their radii allow.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Clash {
    /// The two atoms, with the lower id first.
    pub atoms: (AtomId, AtomId),
    /// The distance between the atoms, in ångströms.
    pub distance: f64,
    /// The overlap, in ångströms: the allowed distance minus the actual
    /// distance. The allowed distance is the sum of the van der Waals
    /// radii, minus 0.6 Å if the atoms could form a hydrogen bond.
    pub overlap: f64,
}

/// Returns every pair of atoms of `conformer` that overlap by more than
/// `tolerance` ångströms, sorted by decreasing overlap.
///
/// [`CLASH_TOLERANCE`] is the usual tolerance. A tolerance of zero
/// returns every pair that is closer than the radii allow. A negative
/// tolerance also returns pairs that are separated by a gap smaller
/// than its magnitude. Pairs with equal overlap are in order of atom id.
///
/// Two atoms overlap if their distance is less than the sum of their
/// van der Waals radii ([`Element::van_der_waals_radius`]). There are
/// three exceptions:
///
/// - Atoms separated by three bonds or fewer are never a clash, because
///   the bonds between them hold them closer than the sum of their
///   radii.
/// - Two atoms that could form a hydrogen bond are allowed to be 0.6 Å
///   closer. Such a pair is an explicit hydrogen bonded to a nitrogen,
///   oxygen, sulfur or fluorine, together with a nitrogen, oxygen,
///   sulfur, fluorine or chlorine. It is also two nitrogen, oxygen,
///   sulfur or fluorine atoms (or one of these and a chlorine) where
///   one has implicit hydrogens or an unknown hydrogen count.
/// - A pair that includes a metal is never a clash. The atoms around a
///   metal ion are coordinated to it at distances much less than the
///   sum of the van der Waals radii, whether or not the molecule
///   records the coordination as bonds.
///
/// Only atoms with positions can clash, so the function ignores
/// implicit hydrogens. To find only the clashes between two parts, such
/// as a ligand and its environment, keep the pairs that have one atom
/// in each part.
///
/// # Examples
///
/// ```
/// use mm_space::{CLASH_TOLERANCE, Conformer, Point3, Positions, clashes};
///
/// // Two argon atoms 2 Å apart, where their radii sum to 3.76.
/// let argons = mm_parse::smiles::molecule("[Ar].[Ar]").unwrap();
/// let positions = Positions::from_points([Point3::ORIGIN, Point3::new(2.0, 0.0, 0.0)]).unwrap();
/// let found = clashes(Conformer::new(&argons, &positions).unwrap(), CLASH_TOLERANCE);
/// assert_eq!(found.len(), 1);
/// assert_eq!(found[0].distance, 2.0);
/// assert!((found[0].overlap - 1.76).abs() < 1e-12);
/// ```
pub fn clashes(conformer: Conformer<'_>, tolerance: f64) -> Vec<Clash> {
    let molecule = conformer.molecule();
    let element = |atom: AtomRef<'_>| atom.element().expect("a conformer has no wildcard atom");
    let radius = |atom: AtomRef<'_>| element(atom).van_der_waals_radius();
    let Some(largest) = molecule.atoms().map(radius).reduce(f64::max) else {
        return Vec::new();
    };
    let bonded = bonded_within(molecule, BONDS_APART);
    let hydrogen_bonding: AtomMap<Option<Part>> = molecule.atoms().map(part).collect();

    let mut found: Vec<Clash> = Grid::new(conformer.positions())
        // The largest distance at which two atoms overlap by more than the
        // tolerance. A negative tolerance makes it larger than the radii.
        .pairs_within(2.0 * largest - tolerance)
        .into_iter()
        .filter_map(|(a, b, distance)| {
            let (first, second) = (molecule.atom(a), molecule.atom(b));
            if element(first).is_metal() || element(second).is_metal() {
                return None;
            }
            let mut allowed = radius(first) + radius(second);
            if let (Some(x), Some(y)) = (hydrogen_bonding[a], hydrogen_bonding[b])
                && x.bonds_to(y)
            {
                allowed -= HYDROGEN_BOND;
            }
            let overlap = allowed - distance;
            (overlap > tolerance && bonded[a].binary_search(&b).is_err()).then_some(Clash {
                atoms: (a, b),
                distance,
                overlap,
            })
        })
        .collect();
    found.sort_by(|x, y| y.overlap.total_cmp(&x.overlap).then(x.atoms.cmp(&y.atoms)));
    found
}

/// The role that an atom can have in a hydrogen bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Part {
    /// An explicit hydrogen bonded to a hydrogen-bond donor (nitrogen,
    /// oxygen, sulfur or fluorine).
    Hydrogen,
    /// A hydrogen-bond acceptor that is not also a donor: a nitrogen,
    /// oxygen, sulfur or fluorine with no implicit hydrogens, or a
    /// chlorine.
    Acceptor,
    /// An acceptor that can also be a donor: it has implicit hydrogens,
    /// or its hydrogen count is unknown.
    Either,
}

impl Part {
    fn bonds_to(self, other: Part) -> bool {
        match (self, other) {
            (Part::Hydrogen, Part::Hydrogen) | (Part::Acceptor, Part::Acceptor) => false,
            (Part::Hydrogen, _) | (_, Part::Hydrogen) => true,
            (Part::Either, _) | (_, Part::Either) => true,
        }
    }
}

fn part(atom: AtomRef<'_>) -> Option<Part> {
    use Element::{Chlorine, Fluorine, Hydrogen, Nitrogen, Oxygen, Sulfur};
    match atom.element() {
        Some(Hydrogen) => atom
            .neighbours()
            .any(|to| matches!(to.element(), Some(Nitrogen | Oxygen | Sulfur | Fluorine)))
            .then_some(Part::Hydrogen),
        Some(Nitrogen | Oxygen | Sulfur | Fluorine) if atom.hydrogens != Some(0) => {
            Some(Part::Either)
        }
        Some(Nitrogen | Oxygen | Sulfur | Fluorine | Chlorine) => Some(Part::Acceptor),
        _ => None,
    }
}

/// Returns, for each atom, the sorted ids of the atoms that are at most
/// `bonds` bonds from it. The list includes the atom itself.
fn bonded_within(molecule: &Molecule, bonds: usize) -> AtomMap<Vec<AtomId>> {
    molecule
        .atoms()
        .map(|atom| {
            let mut reached = vec![atom.id()];
            let mut edge = vec![atom.id()];
            for _ in 0..bonds {
                edge = edge
                    .iter()
                    .flat_map(|&id| molecule.atom(id).neighbours().map(|to| to.id()))
                    .filter(|id| !reached.contains(id))
                    .collect();
                edge.sort();
                edge.dedup();
                reached.extend(&edge);
            }
            reached.sort();
            reached
        })
        .collect()
}
