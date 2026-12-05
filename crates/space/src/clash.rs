//! Atoms in each other's way.

use mm_core::{AtomId, AtomMap, AtomRef, Element, Molecule};

use crate::conformer::Conformer;
use crate::grid::Grid;

/// How far two atoms may overlap before [`clashes`] is usually asked to
/// call it a clash, in ångströms: the 0.4 Å of MolProbity's clash score.
pub const CLASH_TOLERANCE: f64 = 0.4;

/// How much nearer than their radii allow a hydrogen bond's two atoms may
/// come, in ångströms: a hydrogen on an oxygen sits 1.8 to 2.0 Å from the
/// oxygen it is given to, where their radii sum to 2.6.
const HYDROGEN_BOND: f64 = 0.6;

/// Atoms this many bonds apart or fewer are held where they are by the
/// bonds between them, and are never a clash.
const BONDS_APART: usize = 3;

/// Two atoms nearer than they should be.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Clash {
    /// The two atoms, the lower first.
    pub atoms: (AtomId, AtomId),
    /// How far apart they are, in ångströms.
    pub distance: f64,
    /// How much nearer that is than they may come: the sum of their van
    /// der Waals radii, less the allowance of a hydrogen bond if they
    /// could make one, less the distance.
    pub overlap: f64,
}

/// Every two atoms of `conformer` that overlap by more than `tolerance`
/// ångströms, the worst first. [`CLASH_TOLERANCE`] is the usual
/// tolerance; zero finds every pair nearer than their radii allow, and a
/// negative one near misses too.
///
/// Two atoms overlap when they are nearer than the sum of their van der
/// Waals radii ([`Element::van_der_waals_radius`]). Three kinds of pair
/// are judged otherwise:
///
/// - Atoms three bonds apart or fewer are never a clash: the bonds
///   between them hold them nearer than that.
/// - Two atoms that could be the ends of a hydrogen bond may come 0.6 Å
///   nearer: a hydrogen on a nitrogen, oxygen, sulfur or fluorine with a
///   nitrogen, oxygen, sulfur, fluorine or chlorine, or two of those
///   where one has a hydrogen held as a count, or of a count not known.
/// - A metal is never in a clash. What is around a metal ion is
///   coordinated to it, much nearer than van der Waals radii would have
///   it, whether or not the molecule holds that as bonds.
///
/// Only atoms with positions can clash, so hydrogens held as counts are
/// not seen. To ask only about clashes between two parts, a ligand and
/// what is around it, keep those with one atom in each.
///
/// ```
/// use mm_space::{CLASH_TOLERANCE, Conformer, Point3, Positions, clashes};
///
/// // Two argon atoms 2 Å apart, where their radii sum to 3.76.
/// let argons = mm_parse::smiles::parse("[Ar].[Ar]").unwrap().into_molecule();
/// let positions = Positions::from_points([Point3::ORIGIN, Point3::new(2.0, 0.0, 0.0)]).unwrap();
/// let found = clashes(Conformer::new(&argons, &positions).unwrap(), CLASH_TOLERANCE);
/// assert_eq!(found.len(), 1);
/// assert_eq!(found[0].distance, 2.0);
/// assert!((found[0].overlap - 1.76).abs() < 1e-12);
/// ```
pub fn clashes(conformer: Conformer<'_>, tolerance: f64) -> Vec<Clash> {
    let molecule = conformer.molecule();
    let radius = |atom: AtomRef<'_>| atom.element.van_der_waals_radius();
    let Some(largest) = molecule.atoms().map(radius).reduce(f64::max) else {
        return Vec::new();
    };
    let bonded = bonded_within(molecule, BONDS_APART);
    let hydrogen_bonding: AtomMap<Option<Part>> = molecule.atoms().map(part).collect();

    let mut found: Vec<Clash> = Grid::new(conformer.positions())
        // The furthest apart two atoms can be and overlap by that much:
        // further than their radii, for a tolerance below zero.
        .pairs_within(2.0 * largest - tolerance)
        .into_iter()
        .filter_map(|(a, b, distance)| {
            let (first, second) = (molecule.atom(a), molecule.atom(b));
            if first.element.is_metal() || second.element.is_metal() {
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

/// What an atom could be in a hydrogen bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Part {
    /// A hydrogen atom on an atom that gives hydrogen bonds.
    Hydrogen,
    /// An atom that takes hydrogen bonds, with no hydrogen to give that
    /// is not an atom of its own.
    Acceptor,
    /// One that takes them and may give one too: it has hydrogens held as
    /// a count, or of a count not known.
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
    match atom.element {
        Hydrogen => atom
            .neighbours()
            .any(|to| matches!(to.element, Nitrogen | Oxygen | Sulfur | Fluorine))
            .then_some(Part::Hydrogen),
        Nitrogen | Oxygen | Sulfur | Fluorine if atom.hydrogens != Some(0) => Some(Part::Either),
        Nitrogen | Oxygen | Sulfur | Fluorine | Chlorine => Some(Part::Acceptor),
        _ => None,
    }
}

/// For each atom, the atoms `bonds` bonds from it or fewer, itself
/// among them, sorted.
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
