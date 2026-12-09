//! The normalised form of a molecule that molecule comparison
//! ([`matching`](crate::matching)) and the canonical order
//! ([`canon`](crate::canon)) both use.
//!
//! The two must use the same normalisation. Otherwise two molecules that
//! [`Molecule::is_same_molecule`] calls the same could get different
//! canonical forms. The [`matching`](crate::matching) module docs describe
//! the normalisation.

use crate::molecule::{AtomRef, BondRef};
use crate::{AtomId, AtomMap, BondOrder, Element, Geometry, Molecule, Neighbour, StereoMatching};
use crate::{Winding, stereo::Tetrahedral};

/// The properties of an atom that are compared, without its bonds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct Label {
    pub(crate) element: Element,
    pub(crate) charge: i8,
    pub(crate) isotope: Option<u16>,
    /// The implicit hydrogen count of the atom plus the number of its
    /// explicit hydrogens that are treated as implicit. `None` if the
    /// implicit count is unknown.
    pub(crate) hydrogens: Option<u8>,
    /// The number of those explicit hydrogens, if the implicit count is
    /// unknown. Otherwise 0.
    pub(crate) hydrogen_atoms: u8,
    /// Whether the chirality of the atom is specified. Always `false`
    /// unless the comparison is [`StereoMatching::Exact`].
    pub(crate) centre: bool,
}

/// The properties of a bond that are compared.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct Link {
    pub(crate) kind: Kind,
    /// Whether the cis/trans configuration of the bond is specified. Always
    /// `false` unless the comparison is [`StereoMatching::Exact`].
    pub(crate) stereo: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) enum Kind {
    Single,
    Double,
    Triple,
    /// A single or double bond between two atoms of movable double bonds
    /// (see the [`matching`](crate::matching) module docs).
    Alternating,
}

/// The configuration of a double bond, relative to neighbours that are not
/// hydrogens treated as implicit.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Across {
    pub(crate) ends: (usize, usize),
    /// A neighbour of each end.
    pub(crate) beside: (usize, usize),
    pub(crate) geometry: Geometry,
}

/// A tetrahedral centre in a [`View`]: its four neighbours, and the
/// winding of the last three viewed from the first. A neighbour that is a
/// hydrogen treated as implicit is [`Neighbour::Hydrogen`].
pub(crate) type Centre = ([Neighbour; 4], Winding);

/// The normalised form of a molecule. Atoms are identified by index.
/// Explicit hydrogens that are treated as implicit are removed.
pub(crate) struct View {
    /// `None` for an explicit hydrogen that is treated as implicit.
    pub(crate) labels: Vec<Option<Label>>,
    /// For each atom, its neighbours that are not hydrogens treated as
    /// implicit: the neighbour, the index of the bond, and the [`Link`] of
    /// the bond.
    pub(crate) neighbours: Vec<Vec<(usize, usize, Link)>>,
    /// For each atom, its chirality if specified.
    pub(crate) centres: Vec<Option<Centre>>,
    /// For each bond, its configuration if specified.
    pub(crate) geometries: Vec<Option<Across>>,
}

impl View {
    pub(crate) fn new(mol: &Molecule, stereo: StereoMatching) -> View {
        let counted: AtomMap<bool> = mol.atoms().map(AtomRef::is_plain_hydrogen).collect();
        let is_counted = |id: AtomId| counted[id];

        // Mark the two atoms of each double bond whose atoms each have
        // exactly one double bond.
        let doubles: AtomMap<usize> = mol
            .atoms()
            .map(|atom| {
                atom.bonds()
                    .filter(|(bond, _)| bond.order() == BondOrder::Double)
                    .count()
            })
            .collect();
        let mut paired = AtomMap::new(mol, false);
        for bond in mol.bonds() {
            let (x, y) = bond.atoms();
            if bond.order() == BondOrder::Double && doubles[x] == 1 && doubles[y] == 1 {
                paired[x] = true;
                paired[y] = true;
            }
        }

        let geometries: Vec<Option<Across>> = mol
            .bonds()
            .map(|bond| match stereo {
                StereoMatching::Ignored => None,
                _ => across(mol, bond, &counted),
            })
            .collect();
        // True if the comparison is exact. A stated configuration then puts
        // an atom or bond in a different class.
        let stated_differs = stereo == StereoMatching::Exact;

        let centres: Vec<Option<Centre>> = mol
            .atoms()
            .map(|atom| {
                let stated = atom
                    .stereo()
                    .filter(|_| stereo != StereoMatching::Ignored)?;
                let neighbours = stated.neighbours().map(|n| match n {
                    Neighbour::Atom(id) if is_counted(id) => Neighbour::Hydrogen,
                    other => other,
                });
                let hydrogens = neighbours
                    .iter()
                    .filter(|&&n| n == Neighbour::Hydrogen)
                    .count();
                // A centre with two hydrogens is not chiral.
                (hydrogens <= 1).then_some((neighbours, stated.winding()))
            })
            .collect();

        let labels = mol
            .atoms()
            .map(|atom| {
                if is_counted(atom.id()) {
                    return None;
                }
                let hydrogen_atoms = atom
                    .neighbours()
                    .filter(|to| is_counted(to.id()))
                    .count()
                    .min(usize::from(u8::MAX)) as u8;
                Some(Label {
                    element: atom.element,
                    charge: atom.charge,
                    isotope: atom.isotope,
                    hydrogens: atom.hydrogens.map(|h| h.saturating_add(hydrogen_atoms)),
                    hydrogen_atoms: if atom.hydrogens.is_some() {
                        0
                    } else {
                        hydrogen_atoms
                    },
                    centre: stated_differs && centres[atom.id().index()].is_some(),
                })
            })
            .collect();

        let mut neighbours = vec![Vec::new(); mol.len()];
        for (i, bond) in mol.bonds().enumerate() {
            let (x, y) = bond.atoms();
            if is_counted(x) || is_counted(y) {
                continue;
            }
            let kind = match bond.order() {
                BondOrder::Triple => Kind::Triple,
                _ if paired[x] && paired[y] => Kind::Alternating,
                BondOrder::Single => Kind::Single,
                BondOrder::Double => Kind::Double,
            };
            let (x, y) = (x.index(), y.index());
            let link = Link {
                kind,
                stereo: stated_differs && geometries[i].is_some(),
            };
            neighbours[x].push((y, i, link));
            neighbours[y].push((x, i, link));
        }

        View {
            labels,
            neighbours,
            centres,
            geometries,
        }
    }

    pub(crate) fn len(&self) -> usize {
        self.labels.len()
    }

    /// Removes the chirality of atom `atom`, as if it were not specified.
    pub(crate) fn forget_centre(&mut self, atom: usize) {
        self.centres[atom] = None;
        if let Some(label) = &mut self.labels[atom] {
            label.centre = false;
        }
    }

    /// Removes the configuration of bond `bond`, as if it were not
    /// specified.
    pub(crate) fn forget_geometry(&mut self, bond: usize) {
        self.geometries[bond] = None;
        for neighbours in &mut self.neighbours {
            for (_, at, link) in neighbours.iter_mut() {
                if *at == bond {
                    link.stereo = false;
                }
            }
        }
    }

    /// Returns the index of the bond between `x` and `y`.
    pub(crate) fn bond_between(&self, x: usize, y: usize) -> Option<usize> {
        self.neighbours[x]
            .iter()
            .find(|&&(to, _, _)| to == y)
            .map(|&(_, bond, _)| bond)
    }
}

/// Returns whether the chirality `(neighbours, winding)` is the same as
/// `(other_neighbours, other_winding)`. The neighbours must be the same set.
pub(crate) fn same_chirality(centre: AtomId, a: Centre, b: Centre) -> bool {
    // `Tetrahedral::new` sorts the neighbours. Equal values have the same
    // chirality.
    Tetrahedral::new(centre, a.0, a.1) == Tetrahedral::new(centre, b.0, b.1)
}

/// Returns the specified configuration of `bond`, relative to neighbours
/// that are not hydrogens treated as implicit.
///
/// Returns `None` if the configuration is not specified, or if an end has
/// no such neighbour, in which case there are no cis and trans forms to
/// distinguish.
fn across(mol: &Molecule, bond: BondRef<'_>, counted: &AtomMap<bool>) -> Option<Across> {
    let stereo = bond.stereo()?;
    let (a, b) = bond.atoms();
    let (beside_a, beside_b) = stereo.references();
    let mut geometry = stereo.geometry();
    // Replace a hydrogen that is treated as implicit with the other
    // neighbour of the end.
    // That neighbour is on the opposite side, so reverse the geometry.
    let mut kept = |end: AtomId, other: AtomId, beside: AtomId| {
        if !counted[beside] {
            return Some(beside);
        }
        geometry = geometry.reversed();
        mol.atom(end)
            .neighbours()
            .map(|to| to.id())
            .find(|&to| to != other && !counted[to])
    };
    let beside_a = kept(a, b, beside_a)?;
    let beside_b = kept(b, a, beside_b)?;
    Some(Across {
        ends: (a.index(), b.index()),
        beside: (beside_a.index(), beside_b.index()),
        geometry,
    })
}
