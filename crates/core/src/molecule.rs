//! A molecule as a graph: atoms joined by bonds.
//!
//! A [`MoleculeBuilder`] assembles a molecule and then builds a [`Molecule`],
//! which is immutable. An [`AtomId`] from a molecule therefore stays valid
//! for the lifetime of that molecule, because no operation can delete the
//! atom. To change a molecule, build a new one.
//!
//! To traverse a molecule, use the [`AtomRef`] and [`BondRef`] handles. A
//! handle borrows the molecule it came from, so it cannot be used with a
//! different molecule. Use an [`AtomId`] or [`BondId`] only to *store* a
//! reference to an atom or bond, in a field or in an [`AtomMap`].
//!
//! An [`AtomId`] does not record which molecule it came from. An id used
//! with the wrong molecule is detected only if it is out of range for that
//! molecule. Borrowing handles can be inconvenient, for example when atoms
//! are held across an API boundary or stored next to an owned molecule. A
//! possible alternative is an owned id that contains a process-unique
//! molecule id, taken from a global counter when the molecule is built and
//! checked on every lookup. This is not implemented, because no code needs
//! it yet.
//!
//! [`MoleculeBuilder::build`] also finds the rings of the molecule
//! ([`Molecule::rings`]) and assigns single or double orders to aromatic
//! bonds that were added with an open order.
//!
//! If the source specifies them, a molecule also stores its tetrahedral
//! centres and double-bond configurations. See the
//! [`stereo`](crate::stereo) module.

use std::ops::Deref;

use thiserror::Error;

use crate::kekule::{self, KekuleError};
use crate::rings::{Aromaticity, Ring, RingId, RingSystem, RingSystemId, Rings, is_metal};
use crate::stereo::{BondStereo, Geometry, Neighbour, StereoError, Tetrahedral, Winding};
use crate::{
    AromaticOrder, Atom, AtomMap, Bond, BondEdit, BondId, BondOrder, CheckedMolecule, Element,
    Formula,
};

/// The identifier of one atom of a [`Molecule`].
///
/// Only the builder or molecule that contains the atom creates an `AtomId`.
/// It cannot be constructed from an integer. An id is valid only for the
/// molecule it came from; see the [module docs](self).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct AtomId(pub(crate) u32);

impl AtomId {
    /// Returns the index of the atom in the molecule. Indices start at 0 and
    /// follow the order in which the atoms were added.
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// Writes the id as its [`index`](AtomId::index), for example `3`.
impl std::fmt::Display for AtomId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.index().fmt(f)
    }
}

/// The reason a bond could not be added.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum BondError {
    #[error("atom {0} is not in this molecule")]
    UnknownAtom(AtomId),
    #[error("atom {0} cannot be bonded to itself")]
    SelfBond(AtomId),
    #[error("atoms {0} and {1} are already bonded")]
    AlreadyBonded(AtomId, AtomId),
}

/// The reason [`MoleculeBuilder::build`] could not build a molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum BuildError {
    /// No assignment of single and double orders to the aromatic bonds with
    /// an open order is valid.
    #[error(transparent)]
    Kekule(#[from] KekuleError),
    /// A stereo configuration that was set is no longer consistent with the
    /// bonds. A bond was added to a centre, or to an end of a double bond,
    /// after its configuration was set.
    #[error(transparent)]
    Stereo(#[from] StereoError),
}

/// The reason [`MoleculeBuilder::build_checked`] could not build a checked
/// molecule.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum BuildCheckedError {
    /// The builder could not build a molecule.
    #[error(transparent)]
    Build(#[from] BuildError),
    /// The implicit hydrogen count of an atom is not known after the
    /// build.
    #[error(transparent)]
    UnknownHydrogens(#[from] UnknownHydrogens),
}

/// Returns the implicit hydrogen count of a charged atom with the bond
/// order sum `bond_sum`, or `None` if it cannot be inferred.
///
/// The count fills the bond order sum up to the smallest of the valences
/// of the atom ([`Atom::valences`]) that is not less than it. It is zero if
/// the sum is larger than every valence.
fn charged_hydrogens(atom: &Atom, bond_sum: u8) -> Option<u8> {
    let valences = atom.valences();
    if valences.is_empty() {
        // A main-group cation with no valence electrons left cannot bond
        // to a hydrogen. Any other atom here has no known valences.
        let Some(element) = atom.element() else {
            return Some(0);
        };
        let bare = element.group().is_main_group()
            && i16::from(atom.charge) >= i16::from(element.valence_electrons());
        return bare.then_some(0);
    }
    let fill = valences.iter().find(|&&valence| valence >= bond_sum);
    Some(fill.map_or(0, |&valence| valence - bond_sum))
}

/// The error from [`Molecule::check_hydrogens`]: the implicit hydrogen
/// counts of some atoms are unknown ([`Atom::hydrogens`] is `None`).
///
/// The requested result depends on those counts. For example, they decide
/// between a lone pair and a C–H, or between an alcohol and an ether.
///
/// A molecule built with [`Hydrogens::Infer`] has every count known, except
/// those of the transition metals of groups 3 through 11, which have no
/// normal valences to infer from. A molecule read from
/// SMILES or the CCD has every count known.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("{} not known", Self::list(&self.atoms))]
pub struct UnknownHydrogens {
    atoms: Vec<AtomId>,
}

impl UnknownHydrogens {
    /// Returns the atoms whose count is unknown, in order of id. The slice
    /// is never empty.
    pub fn atoms(&self) -> &[AtomId] {
        &self.atoms
    }

    fn list(atoms: &[AtomId]) -> String {
        let ids: Vec<String> = atoms.iter().map(AtomId::to_string).collect();
        match ids.as_slice() {
            [one] => format!("the hydrogen count of atom {one} is"),
            _ => format!("the hydrogen counts of atoms {} are", ids.join(", ")),
        }
    }
}

/// How [`MoleculeBuilder::build`] treats atoms with an unknown implicit
/// hydrogen count ([`Atom::hydrogens`] is `None`).
///
/// Every call to `build` must select one option. The two options give
/// different molecules, and neither is a safe default. For example, a carbon
/// added as an [`Element`] with one bond becomes a methyl group if its
/// hydrogens are inferred. If they are not inferred, its count stays
/// unknown. The formula counts an unknown count as zero.
/// [`Molecule::is_same_molecule`] matches an unknown count only with another
/// unknown count. The functions that need the counts, such as
/// [`CheckedMolecule::canonical_ranking`], [`CheckedMolecule::possible_stereo`] and the
/// substructure search, return an [`UnknownHydrogens`] error.
///
/// ```
/// use mm_core::{BondOrder, Element, Hydrogens, MoleculeBuilder};
///
/// let mut b = MoleculeBuilder::new();
/// let carbon = b.add_atom(Element::Carbon);
/// let oxygen = b.add_atom(Element::Oxygen);
/// b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
///
/// let methanol = b.clone().build(Hydrogens::Infer).unwrap();
/// assert_eq!(methanol.atom(carbon).hydrogens, Some(3));
/// assert_eq!(methanol.formula().to_string(), "CH4O");
///
/// let skeleton = b.build(Hydrogens::AsStated).unwrap();
/// assert_eq!(skeleton.atom(carbon).hydrogens, None);
/// assert_eq!(skeleton.formula().to_string(), "CO");
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Hydrogens {
    /// Infers each unknown count from the bonds of the atom and the normal
    /// valences of its element, as SMILES does for `C` and `O`.
    ///
    /// This calls [`Molecule::infer_hydrogens`], which documents the counts
    /// it cannot infer. Known counts, including zero, do not change.
    ///
    /// This is usually the correct option for a molecule built in code from
    /// elements and bonds.
    Infer,
    /// Keeps each count as the atoms have it. An unknown count stays `None`.
    ///
    /// Use this for a source that specifies every count, such as the CCD,
    /// which lists each hydrogen as an atom. Also use it for a skeleton
    /// whose hydrogens are not necessary or not yet known.
    AsStated,
}

/// A builder that assembles a [`Molecule`] one atom and one bond at a time.
#[derive(Debug, Clone, Default)]
pub struct MoleculeBuilder {
    atoms: Vec<Atom>,
    bonds: Vec<Bond>,
    /// For each atom, the indices into `bonds` of the bonds of that atom.
    adjacency: Vec<Vec<usize>>,
    /// The aromatic bonds whose order [`MoleculeBuilder::build`] assigns.
    open: Vec<usize>,
    stereocentres: Vec<Tetrahedral>,
}

impl MoleculeBuilder {
    pub fn new() -> MoleculeBuilder {
        MoleculeBuilder::default()
    }

    /// Adds an atom and returns its id.
    ///
    /// # Panics
    ///
    /// Panics if the builder already has more than `u32::MAX` atoms.
    pub fn add_atom(&mut self, atom: impl Into<Atom>) -> AtomId {
        let id = AtomId(u32::try_from(self.atoms.len()).expect("more than u32::MAX atoms"));
        self.atoms.push(atom.into());
        self.adjacency.push(Vec::new());
        id
    }

    /// Adds a bond between two atoms that are already in the builder.
    ///
    /// A pair of atoms has at most one bond. For a double bond, add one bond
    /// with [`BondOrder::Double`].
    ///
    /// # Errors
    ///
    /// Returns a [`BondError`] if an atom is not in this builder, if `a` and
    /// `b` are the same atom, or if the two atoms are already bonded.
    pub fn add_bond(&mut self, a: AtomId, b: AtomId, order: BondOrder) -> Result<(), BondError> {
        self.push_bond(a, b, order, false).map(drop)
    }

    /// Adds a bond that the source marks as aromatic
    /// ([`Bond::is_stated_aromatic`]).
    ///
    /// If the source gives a Kekulé form, as the CCD does, `order` is the
    /// order of the bond in that form. Otherwise, as for the SMILES
    /// `c1ccccc1`, pass [`AromaticOrder::Open`], and [`build`](Self::build)
    /// assigns single or double.
    ///
    /// # Errors
    ///
    /// Returns a [`BondError`] in the same cases as
    /// [`add_bond`](Self::add_bond).
    pub fn add_aromatic_bond(
        &mut self,
        a: AtomId,
        b: AtomId,
        order: AromaticOrder,
    ) -> Result<(), BondError> {
        let kekule = match order {
            AromaticOrder::Single | AromaticOrder::Open => BondOrder::Single,
            AromaticOrder::Double => BondOrder::Double,
        };
        let bond = self.push_bond(a, b, kekule, true)?;
        if order == AromaticOrder::Open {
            self.open.push(bond);
        }
        Ok(())
    }

    fn push_bond(
        &mut self,
        a: AtomId,
        b: AtomId,
        order: BondOrder,
        aromatic: bool,
    ) -> Result<usize, BondError> {
        for id in [a, b] {
            if id.index() >= self.atoms.len() {
                return Err(BondError::UnknownAtom(id));
            }
        }
        if a == b {
            return Err(BondError::SelfBond(a));
        }
        if self.adjacency[a.index()]
            .iter()
            .any(|&bond| self.bonds[bond].joins(a, b))
        {
            return Err(BondError::AlreadyBonded(a, b));
        }

        let bond = self.bonds.len();
        self.bonds.push(Bond {
            a,
            b,
            order,
            aromatic,
            stereo: None,
        });
        self.adjacency[a.index()].push(bond);
        self.adjacency[b.index()].push(bond);
        Ok(bond)
    }

    /// Sets the chirality of a tetrahedral centre.
    ///
    /// Viewed from the first of `neighbours` towards `centre`, the other
    /// three neighbours, in the given order, run in the direction of
    /// `winding`.
    ///
    /// `neighbours` must contain every atom bonded to `centre`, so call this
    /// after the bonds of the centre are added. If the centre has fewer than
    /// four bonded atoms, complete the four with [`Neighbour::Hydrogen`] (if
    /// the centre has exactly one implicit hydrogen) or
    /// [`Neighbour::LonePair`]. The neighbours can be in any order, because
    /// the molecule stores the centre in a canonical form ([`Tetrahedral`]).
    /// A second call for the same centre replaces the first.
    ///
    /// This call also fixes the implicit hydrogen count of the centre. If
    /// the [`Atom::hydrogens`] of `centre` is unknown, it becomes 1 if
    /// `neighbours` contains [`Neighbour::Hydrogen`], and 0 if not.
    /// [`Hydrogens::Infer`] therefore cannot later give the centre a count
    /// that disagrees with its neighbours.
    ///
    /// [`build`](Self::build) checks the centre again. It returns an error
    /// if a bond added after this call gave the centre a neighbour that is
    /// not in `neighbours`.
    ///
    /// # Errors
    ///
    /// Returns [`StereoError::UnknownAtom`] if `centre` is not in this
    /// builder. Returns [`StereoError::NotTheNeighbours`] if:
    ///
    /// - the neighbours are not distinct;
    /// - the atoms in `neighbours` are not exactly the atoms bonded to
    ///   `centre`;
    /// - the implicit hydrogen count of `centre` is known and disagrees with
    ///   `neighbours` (the count must be 1 with [`Neighbour::Hydrogen`] and
    ///   0 without it).
    pub fn set_tetrahedral(
        &mut self,
        centre: AtomId,
        neighbours: [Neighbour; 4],
        winding: Winding,
    ) -> Result<(), StereoError> {
        let Some(atom) = self.atoms.get(centre.index()) else {
            return Err(StereoError::UnknownAtom(centre));
        };
        let has_hydrogen = neighbours.contains(&Neighbour::Hydrogen);
        let hydrogens_agree = match atom.hydrogens {
            Some(n) => n == u8::from(has_hydrogen),
            None => true,
        };
        if !hydrogens_agree {
            return Err(StereoError::NotTheNeighbours(centre));
        }
        self.check_tetrahedral(centre, neighbours)?;
        self.atoms[centre.index()].hydrogens = Some(u8::from(has_hydrogen));
        self.stereocentres.retain(|t| t.centre != centre);
        self.stereocentres
            .push(Tetrahedral::new(centre, neighbours, winding));
        Ok(())
    }

    /// Checks that the four `neighbours` are distinct and that their atoms
    /// are exactly the atoms bonded to `centre` at this time. A hydrogen or
    /// lone pair can complete the four.
    fn check_tetrahedral(
        &self,
        centre: AtomId,
        neighbours: [Neighbour; 4],
    ) -> Result<(), StereoError> {
        let bonded = &self.adjacency[centre.index()];
        let mut sorted = neighbours;
        sorted.sort();
        let distinct = sorted.windows(2).all(|pair| pair[0] != pair[1]);
        let mut atoms = 0;
        let all_bonded = neighbours.iter().all(|n| match *n {
            Neighbour::Atom(id) => {
                atoms += 1;
                bonded
                    .iter()
                    .any(|&bond| self.bonds[bond].joins(centre, id))
            }
            _ => true,
        });
        if distinct && all_bonded && atoms == bonded.len() {
            Ok(())
        } else {
            Err(StereoError::NotTheNeighbours(centre))
        }
    }

    /// Sets the cis/trans configuration of the double bond between `a` and
    /// `b`.
    ///
    /// `beside_a` is a neighbour of `a`, and `beside_b` is a neighbour of
    /// `b`. The two neighbours have the relative position `geometry` across
    /// the bond.
    ///
    /// Either neighbour of an end is acceptable, because the molecule stores
    /// the configuration in a canonical form ([`BondStereo`]). For this
    /// reason, call this after the bonds at both ends are added. The bond
    /// must be a [`BondOrder::Double`] bond. An aromatic bond with an open
    /// order is not accepted.
    ///
    /// [`build`](Self::build) checks the configuration again. It returns an
    /// error if a bond added after this call gave an end a third neighbour
    /// in addition to the double bond.
    ///
    /// # Errors
    ///
    /// - [`StereoError::UnknownAtom`] if one of the four atoms is not in
    ///   this builder.
    /// - [`StereoError::NotADoubleBond`] if `a` and `b` are not joined by a
    ///   double bond, or the bond is aromatic with an open order.
    /// - [`StereoError::NotASubstituent`] if `beside_a` is not a neighbour
    ///   of `a` other than `b`, or `beside_b` is not a neighbour of `b`
    ///   other than `a`.
    /// - [`StereoError::NotPlanar`] if an end has more than two neighbours
    ///   in addition to the double bond.
    pub fn set_bond_stereo(
        &mut self,
        (a, beside_a): (AtomId, AtomId),
        (b, beside_b): (AtomId, AtomId),
        geometry: Geometry,
    ) -> Result<(), StereoError> {
        for id in [a, beside_a, b, beside_b] {
            if id.index() >= self.atoms.len() {
                return Err(StereoError::UnknownAtom(id));
            }
        }
        let bond = self.adjacency[a.index()]
            .iter()
            .copied()
            .find(|&bond| self.bonds[bond].joins(a, b))
            .filter(|bond| {
                self.bonds[*bond].order == BondOrder::Double && !self.open.contains(bond)
            })
            .ok_or(StereoError::NotADoubleBond { a, b })?;
        self.bonds[bond].stereo =
            Some(self.bond_stereo(bond, (a, beside_a), (b, beside_b), geometry)?);
        Ok(())
    }

    /// Returns the configuration of double bond `bond` in its canonical
    /// form, calculated from the bonds at this time. The other arguments are
    /// those of [`set_bond_stereo`](Self::set_bond_stereo).
    fn bond_stereo(
        &self,
        bond: usize,
        (a, beside_a): (AtomId, AtomId),
        (b, beside_b): (AtomId, AtomId),
        geometry: Geometry,
    ) -> Result<BondStereo, StereoError> {
        // Find the lowest neighbour of `end` that is not on the double bond,
        // and whether `beside` is that neighbour.
        let reference = |end: AtomId, other: AtomId, beside: AtomId| {
            let off: Vec<AtomId> = self.adjacency[end.index()]
                .iter()
                .filter_map(|&i| self.bonds[i].other(end))
                .filter(|&n| n != other)
                .collect();
            if !off.contains(&beside) {
                return Err(StereoError::NotASubstituent { atom: beside, end });
            }
            if off.len() > 2 {
                return Err(StereoError::NotPlanar(end));
            }
            let lowest = off.into_iter().min().expect("holds `beside`");
            Ok((lowest, lowest == beside))
        };
        let (reference_a, a_is_lowest) = reference(a, b, beside_a)?;
        let (reference_b, b_is_lowest) = reference(b, a, beside_b)?;
        let geometry = if a_is_lowest == b_is_lowest {
            geometry
        } else {
            geometry.reversed()
        };
        let references = if self.bonds[bond].a == a {
            (reference_a, reference_b)
        } else {
            (reference_b, reference_a)
        };
        Ok(BondStereo {
            references,
            geometry,
        })
    }

    /// Checks every tetrahedral centre and double-bond configuration that
    /// was set against the final bonds. Also recalculates the canonical form
    /// of each double-bond configuration, because a bond added later can
    /// give an end a neighbour with a lower id.
    fn check_stereo(&mut self) -> Result<(), StereoError> {
        for centre in &self.stereocentres {
            self.check_tetrahedral(centre.centre, centre.neighbours)?;
        }
        for i in 0..self.bonds.len() {
            let Some(stereo) = self.bonds[i].stereo else {
                continue;
            };
            let Bond { a, b, .. } = self.bonds[i];
            let (reference_a, reference_b) = stereo.references;
            self.bonds[i].stereo =
                Some(self.bond_stereo(i, (a, reference_a), (b, reference_b), stereo.geometry)?);
        }
        Ok(())
    }

    /// Adds a copy of all or part of `molecule` to the builder.
    ///
    /// The closure `atom` is called for each atom of `molecule`, in order.
    /// If it returns `Some`, the returned atom is added, so the closure can
    /// also change the atom. If it returns `None`, the atom is omitted.
    /// Every bond between two copied atoms is copied.
    ///
    /// Returns a map from each atom of `molecule` to the id of its copy, or
    /// to `None` if the atom was omitted.
    ///
    /// Use this method to change a molecule, by building it again, and to
    /// join several molecules into one: append each molecule, then add the
    /// bonds between them.
    ///
    /// ```
    /// use mm_core::{Atom, BondOrder, Element, Hydrogens, MoleculeBuilder};
    ///
    /// let mut b = MoleculeBuilder::new();
    /// let carbon = b.add_atom(Element::Carbon);
    /// let oxygen = b.add_atom(Element::Oxygen);
    /// b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    /// let methanol = b.build(Hydrogens::Infer).unwrap();
    ///
    /// // Two methanol molecules minus one water give dimethyl ether.
    /// let mut b = MoleculeBuilder::new();
    /// let first = b.append(&methanol, |atom| match atom.id() == oxygen {
    ///     true => Some(Atom { hydrogens: Some(0), ..*atom }),
    ///     false => Some(*atom),
    /// });
    /// let second = b.append(&methanol, |atom| (atom.id() != oxygen).then_some(*atom));
    /// b.add_bond(first[oxygen].unwrap(), second[carbon].unwrap(), BondOrder::Single).unwrap();
    /// let ether = b.build(Hydrogens::AsStated).unwrap();
    /// assert_eq!(ether.formula().to_string(), "C2H6O");
    /// assert_eq!(second[oxygen], None);
    /// ```
    ///
    /// A stereo configuration is copied if every atom that defines it is
    /// copied. A double-bond configuration needs both ends and both
    /// reference neighbours. For a tetrahedral centre:
    ///
    /// - If the implicit hydrogen count of the centre changes from 1 to 0,
    ///   a lone pair replaces the hydrogen neighbour. If the count changes
    ///   to 1 for a centre with a lone pair, a hydrogen replaces the lone
    ///   pair.
    /// - If a neighbour was an explicit hydrogen atom that is omitted, and
    ///   the copied centre has one implicit hydrogen, the implicit hydrogen
    ///   replaces that atom.
    /// - If the neighbours are otherwise not consistent with the copied
    ///   atom, the centre is copied without its configuration.
    ///
    /// As for a configuration set directly, [`build`](Self::build) checks a
    /// copied centre or double bond again. If a copied centre gets one more
    /// bond, or an end of a copied double bond gets a third neighbour, the
    /// build returns an error.
    pub fn append(
        &mut self,
        molecule: &Molecule,
        atom: impl FnMut(AtomRef<'_>) -> Option<Atom>,
    ) -> AtomMap<Option<AtomId>> {
        self.append_with(molecule, atom, |_| BondEdit::Keep)
    }

    /// Adds a copy of all or part of `molecule` to the builder, with atoms
    /// and bonds changed or removed.
    ///
    /// The closure `atom` selects and changes the atoms, as for
    /// [`append`](Self::append). The closure `bond` is called for each bond
    /// of `molecule` between two copied atoms, in order. It returns the
    /// [`BondEdit`] for the copy of that bond. `append` is this method with
    /// [`BondEdit::Keep`] for every bond.
    ///
    /// Returns a map from each atom of `molecule` to the id of its copy, or
    /// to `None` if the atom was omitted.
    ///
    /// ```
    /// use mm_core::{Atom, BondEdit, BondOrder, Element, Hydrogens, MoleculeBuilder};
    ///
    /// // Vinyl alcohol, C=C-O.
    /// let mut b = MoleculeBuilder::new();
    /// let [c1, c2, o] = [Element::Carbon, Element::Carbon, Element::Oxygen].map(|e| b.add_atom(e));
    /// b.add_bond(c1, c2, BondOrder::Double).unwrap();
    /// b.add_bond(c2, o, BondOrder::Single).unwrap();
    /// let enol = b.build(Hydrogens::Infer).unwrap();
    ///
    /// // Move a hydrogen from the oxygen to C1 and exchange the bond orders.
    /// let mut b = MoleculeBuilder::new();
    /// b.append_with(
    ///     &enol,
    ///     |atom| {
    ///         let hydrogens = match atom.id() {
    ///             id if id == c1 => Some(3),
    ///             id if id == o => Some(0),
    ///             _ => atom.hydrogens,
    ///         };
    ///         Some(Atom { hydrogens, ..*atom })
    ///     },
    ///     |bond| match bond.order() {
    ///         BondOrder::Double => BondEdit::Order(BondOrder::Single),
    ///         _ => BondEdit::Order(BondOrder::Double),
    ///     },
    /// );
    /// let acetaldehyde = b.build(Hydrogens::AsStated).unwrap();
    /// assert_eq!(acetaldehyde.bond_between(c2, o).unwrap().order(), BondOrder::Double);
    /// ```
    ///
    /// A stereo configuration is copied as [`append`](Self::append) copies
    /// it, with these additional rules:
    ///
    /// - A double-bond configuration is not copied if the copy of the bond
    ///   is not a double bond with a known order, if the bond from an end
    ///   to a reference neighbour is removed, or if an end gets a second
    ///   double bond or a triple bond.
    /// - A tetrahedral centre is copied without its configuration if the
    ///   order of one of its bonds becomes larger, or if a bond to a
    ///   neighbour is removed. The exception for a removed hydrogen atom
    ///   also applies to a hydrogen atom whose bond is removed.
    /// - A bond with the order [`AromaticOrder::Open`] can become a double
    ///   bond in [`build`](Self::build). It counts as a bond with a larger
    ///   order if its atom has valence to spare for a double bond.
    pub fn append_with(
        &mut self,
        molecule: &Molecule,
        mut atom: impl FnMut(AtomRef<'_>) -> Option<Atom>,
        mut bond: impl FnMut(BondRef<'_>) -> BondEdit,
    ) -> AtomMap<Option<AtomId>> {
        let new: AtomMap<Option<(AtomId, Atom)>> = molecule
            .atoms()
            .map(|old| atom(old).map(|atom| (self.add_atom(atom), atom)))
            .collect();
        let id = |old: AtomId| new[old].map(|(id, _)| id);

        // For each atom of `molecule`: whether the order of one of its
        // bonds is larger in the copy, and whether one of its bonds is open
        // in the copy.
        let mut raised = AtomMap::new(molecule, false);
        let mut on_open = AtomMap::new(molecule, false);
        for old in molecule.bonds() {
            let (Some(x), Some(y)) = (id(old.a), id(old.b)) else {
                continue;
            };
            let (order, aromatic, open) = match bond(old) {
                BondEdit::Remove => continue,
                BondEdit::Keep => (old.order, old.aromatic, false),
                BondEdit::Order(order) => (order, false, false),
                BondEdit::Aromatic(AromaticOrder::Single) => (BondOrder::Single, true, false),
                BondEdit::Aromatic(AromaticOrder::Double) => (BondOrder::Double, true, false),
                BondEdit::Aromatic(AromaticOrder::Open) => (BondOrder::Single, true, true),
            };
            let at = self
                .push_bond(x, y, order, aromatic)
                .expect("the bond was in the molecule, so its atoms are distinct and joined once");
            if open {
                self.open.push(at);
            }
            for end in [old.a, old.b] {
                raised[end] |= order > old.order;
                on_open[end] |= open;
            }
        }
        // Returns whether the copy of atom `old` has, or can get in
        // `build`, a bond with a larger order than in `molecule`.
        let rises = |b: &MoleculeBuilder, old: AtomId, at: AtomId| {
            let bonds = b.adjacency[at.index()].iter().map(|&i| &b.bonds[i]);
            raised[old] || (on_open[old] && kekule::spare_valence(&b.atoms[at.index()], bonds) > 0)
        };
        let joined = |b: &MoleculeBuilder, x: AtomId, y: AtomId| {
            b.adjacency[x.index()]
                .iter()
                .any(|&i| b.bonds[i].joins(x, y))
        };

        for centre in &molecule.stereocentres {
            let Some((at, atom)) = new[centre.centre] else {
                continue;
            };
            if rises(self, centre.centre, at) {
                continue;
            }
            let old = centre.neighbours();
            let has = |n: Neighbour| old.contains(&n);
            let swap = match atom.hydrogens {
                Some(0) if has(Neighbour::Hydrogen) && !has(Neighbour::LonePair) => {
                    Some((Neighbour::Hydrogen, Neighbour::LonePair))
                }
                Some(1) if has(Neighbour::LonePair) && !has(Neighbour::Hydrogen) => {
                    Some((Neighbour::LonePair, Neighbour::Hydrogen))
                }
                _ => None,
            };
            let mut kept = true;
            // True if the copied centre has one implicit hydrogen that the
            // source centre does not have as a neighbour. The first removed
            // hydrogen atom becomes this hydrogen.
            let mut counted = atom.hydrogens == Some(1) && !has(Neighbour::Hydrogen);
            let neighbours = old.map(|n| match n {
                Neighbour::Atom(old) => match id(old).filter(|&to| joined(self, at, to)) {
                    Some(to) => Neighbour::Atom(to),
                    None if counted && molecule.atoms[old.index()].is(Element::Hydrogen) => {
                        counted = false;
                        Neighbour::Hydrogen
                    }
                    None => {
                        kept = false;
                        n
                    }
                },
                other => match swap {
                    Some((from, to)) if other == from => to,
                    _ => other,
                },
            });
            if kept {
                // This fails if the neighbours no longer agree with the atom.
                let _ = self.set_tetrahedral(at, neighbours, centre.winding());
            }
        }

        for bond in &molecule.bonds {
            let Some(stereo) = bond.stereo else {
                continue;
            };
            let (beside_x, beside_y) = stereo.references();
            if let (Some(x), Some(y), Some(beside_x), Some(beside_y)) =
                (id(bond.a), id(bond.b), id(beside_x), id(beside_y))
                && !rises(self, bond.a, x)
                && !rises(self, bond.b, y)
            {
                // This fails if the copy is not a double bond, or if a
                // reference neighbour is no longer bonded to its end.
                let _ = self.set_bond_stereo((x, beside_x), (y, beside_y), stereo.geometry());
            }
        }

        new.iter().map(|(_, new)| new.map(|(id, _)| id)).collect()
    }

    /// Builds the immutable [`Molecule`]. Every id that this builder
    /// returned identifies the same atom in the molecule.
    ///
    /// `hydrogens` selects the treatment of atoms with an unknown implicit
    /// hydrogen count: [`Hydrogens::Infer`] infers the counts, and
    /// [`Hydrogens::AsStated`] leaves them unknown.
    ///
    /// Aromatic bonds added with an open order get a single or double order,
    /// as the [`crate::kekule`] module describes. Then the rings of the
    /// molecule are found.
    ///
    /// # Errors
    ///
    /// Returns [`BuildError::Stereo`] if a bond added after a stereo
    /// configuration was set made the configuration invalid: a centre got a
    /// fifth neighbour, or an end of a double bond got a third.
    ///
    /// Returns [`BuildError::Kekule`] if no assignment of single and double
    /// orders to the open aromatic bonds is valid.
    pub fn build(mut self, hydrogens: Hydrogens) -> Result<Molecule, BuildError> {
        self.check_stereo()?;
        let mut bonds = self.bonds;
        kekule::assign(&self.atoms, &mut bonds, &self.adjacency, &self.open)?;
        let mut stereocentres = self.stereocentres;
        stereocentres.sort_by_key(|t| t.centre);
        let mut molecule = Molecule {
            atoms: self.atoms,
            bonds,
            adjacency: self.adjacency,
            rings: Rings::default(),
            stereocentres,
        };
        molecule.rings = Rings::find(&molecule);
        Ok(match hydrogens {
            Hydrogens::Infer => molecule.infer_hydrogens(),
            Hydrogens::AsStated => molecule,
        })
    }

    /// Builds the molecule as [`build`](Self::build) does, and checks that
    /// the implicit hydrogen count of each atom is known.
    ///
    /// # Errors
    ///
    /// Returns [`BuildCheckedError::Build`] for the errors of
    /// [`build`](Self::build). Returns
    /// [`BuildCheckedError::UnknownHydrogens`] if the hydrogen count of an
    /// atom is not known after the build.
    pub fn build_checked(self, hydrogens: Hydrogens) -> Result<CheckedMolecule, BuildCheckedError> {
        Ok(self.build(hydrogens)?.checked()?)
    }
}

/// A molecule: atoms joined by bonds. A [`MoleculeBuilder`] builds it, and
/// it is immutable after it is built.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Molecule {
    pub(crate) atoms: Vec<Atom>,
    pub(crate) bonds: Vec<Bond>,
    pub(crate) adjacency: Vec<Vec<usize>>,
    /// Calculated from the bonds when the molecule is built.
    rings: Rings,
    /// Sorted by centre. Each centre occurs at most once.
    stereocentres: Vec<Tetrahedral>,
}

impl Molecule {
    /// Infers each unknown implicit hydrogen count ([`Atom::hydrogens`] is
    /// `None`) from the bonds of the atom and
    /// [`Element::implicit_hydrogens`](crate::Element::implicit_hydrogens).
    ///
    /// A known count, including zero, does not change.
    ///
    /// A charged atom is inferred from its valences adjusted for the
    /// charge ([`Atom::valences`]): N⁺ forms four bonds and O⁻ one. So an
    /// N⁺ with no bonds becomes ammonium, and the O⁻ of an acetate gets no
    /// hydrogens. A main-group atom whose charge removes all its valence
    /// electrons, such as Na⁺ or H⁺, gets no hydrogens.
    ///
    /// A count that cannot be inferred stays `None`. This applies to the
    /// transition metals of groups 3 through 11, neutral or charged, which
    /// have no normal valences.
    ///
    /// There is one difference from
    /// [`Element::implicit_hydrogens`](crate::Element::implicit_hydrogens),
    /// and therefore from OpenSMILES. If an atom is bonded to a metal and
    /// its bond order sum is larger than its lowest normal valence, it gets
    /// no hydrogens. Its bonds to the metal are dative bonds from its lone
    /// pairs and do not use its valence. Examples are the nitrogen of a
    /// pyridine or amine bound to copper (`C1=CC=N([Cu])C=C1` or
    /// `CN(C)(C)[Cu]`), the phosphorus of a phosphine bound to palladium,
    /// and the sulfur of a thioether bound to iron. If these bonds were
    /// counted, the atom would be completed to a higher valence with an
    /// incorrect hydrogen, such as an N–H on a nitrogen with five bonds. An
    /// atom whose bond order sum is not larger than its lowest valence is
    /// inferred as usual, so `N[Cu]` is still an NH₂ bound to copper.
    ///
    /// Only hydrogen counts change. Atoms and bonds do not change, so every
    /// [`AtomId`] still identifies the same atom and the rings are the same.
    /// The [`Ring::huckel`] of each ring is calculated again, because it can
    /// depend on the hydrogen counts.
    pub fn infer_hydrogens(mut self) -> Molecule {
        for i in 0..self.atoms.len() {
            let atom = self.atoms[i];
            if atom.hydrogens.is_some() {
                continue;
            }
            let this = self.atom(AtomId(i as u32));
            let bond_sum = this.bond_sum();
            // A wildcard has no valences, so it gets no hydrogens.
            let Some(element) = atom.element() else {
                self.atoms[i].hydrogens = Some(0);
                continue;
            };
            if atom.charge != 0 {
                self.atoms[i].hydrogens = charged_hydrogens(&atom, bond_sum);
                continue;
            }
            let lowest = element.normal_valences().first().copied();
            let lent_to_metal = lowest.is_some_and(|lowest| bond_sum > lowest)
                && this.neighbours().any(|other| is_metal(&other));
            self.atoms[i].hydrogens = if lent_to_metal {
                Some(0)
            } else {
                element.implicit_hydrogens(bond_sum)
            };
        }
        let mut rings = std::mem::take(&mut self.rings);
        rings.assess(&self);
        self.rings = rings;
        self
    }

    /// Checks that the implicit hydrogen count of every atom is known.
    ///
    /// Functions that classify a molecule need the counts and call this
    /// method first. These include the functions that find functional
    /// groups, π systems and reactive sites, and the recognition functions
    /// of mm-bio.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`], which lists the atoms with an unknown
    /// count, if there is at least one such atom.
    ///
    /// # Examples
    ///
    /// ```
    /// use mm_core::{BondOrder, Element, Hydrogens, MoleculeBuilder};
    ///
    /// let mut b = MoleculeBuilder::new();
    /// let carbon = b.add_atom(Element::Carbon);
    /// let oxygen = b.add_atom(Element::Oxygen);
    /// b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    ///
    /// let skeleton = b.clone().build(Hydrogens::AsStated).unwrap();
    /// let unknown = skeleton.check_hydrogens().unwrap_err();
    /// assert_eq!(unknown.atoms(), [carbon, oxygen]);
    ///
    /// let methanol = b.build(Hydrogens::Infer).unwrap();
    /// assert!(methanol.check_hydrogens().is_ok());
    /// ```
    pub fn check_hydrogens(&self) -> Result<(), UnknownHydrogens> {
        let atoms: Vec<AtomId> = self
            .atoms()
            .filter(|atom| atom.hydrogens.is_none())
            .map(AtomRef::id)
            .collect();
        if atoms.is_empty() {
            Ok(())
        } else {
            Err(UnknownHydrogens { atoms })
        }
    }

    /// Returns the number of atoms. Implicit hydrogens
    /// ([`Atom::hydrogens`]) are not included.
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    /// Returns the atom with id `id`.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range. An out-of-range id comes from a
    /// different molecule.
    pub fn atom(&self, id: AtomId) -> AtomRef<'_> {
        assert!(
            id.index() < self.atoms.len(),
            "{id:?} is not in this molecule"
        );
        AtomRef { molecule: self, id }
    }

    /// Iterates over every atom, in the order in which the atoms were added.
    pub fn atoms(&self) -> impl ExactSizeIterator<Item = AtomRef<'_>> {
        (0..self.atoms.len()).map(|i| AtomRef {
            molecule: self,
            id: AtomId(i as u32),
        })
    }

    /// Iterates over every bond, in the order in which the bonds were added.
    /// [`BondId::index`] is the position of a bond in this sequence.
    pub fn bonds(&self) -> impl ExactSizeIterator<Item = BondRef<'_>> + Clone {
        (0..self.bonds.len()).map(|i| BondRef {
            molecule: self,
            id: BondId(i as u32),
        })
    }

    /// Returns the bond with id `id`.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range. An out-of-range id comes from a
    /// different molecule.
    pub fn bond(&self, id: BondId) -> BondRef<'_> {
        assert!(
            id.index() < self.bonds.len(),
            "{id:?} is not in this molecule"
        );
        BondRef { molecule: self, id }
    }

    /// Returns the bond between `a` and `b`, or `None` if they are not
    /// bonded.
    pub fn bond_between(&self, a: AtomId, b: AtomId) -> Option<BondRef<'_>> {
        self.adjacency
            .get(a.index())?
            .iter()
            .find(|&&bond| self.bonds[bond].joins(a, b))
            .map(|&bond| BondRef {
                molecule: self,
                id: BondId(bond as u32),
            })
    }

    /// Returns every tetrahedral centre with a specified chirality, in
    /// order of the id of the centre.
    pub fn stereocentres(&self) -> &[Tetrahedral] {
        &self.stereocentres
    }

    /// Returns a copy of the molecule with some of its atoms changed or
    /// removed.
    ///
    /// The closure `atom` is called for each atom, in order. If it returns
    /// `Some`, the returned atom replaces the atom in the copy. If it
    /// returns `None`, the copy does not have the atom or its bonds. The
    /// kept atoms stay in the same order, so if no atom is removed, every
    /// [`AtomId`] and [`BondId`] identifies the same atom or bond in the
    /// copy.
    ///
    /// The bonds between two kept atoms do not change. Stereo is kept as
    /// [`MoleculeBuilder::append`] keeps it. Unknown hydrogen counts stay
    /// unknown.
    ///
    /// To change bonds, to add atoms, or to get the map from the atoms of
    /// the molecule to the atoms of the copy, use
    /// [`MoleculeBuilder::append_with`].
    ///
    /// ```
    /// use mm_core::{Atom, BondOrder, Element, Hydrogens, MoleculeBuilder};
    ///
    /// let mut b = MoleculeBuilder::new();
    /// let carbon = b.add_atom(Element::Carbon);
    /// let oxygen = b.add_atom(Element::Oxygen);
    /// b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    /// let methanol = b.build(Hydrogens::Infer).unwrap();
    ///
    /// let methoxide = methanol.with_atoms(|atom| match atom.id() == oxygen {
    ///     true => Some(Atom { charge: -1, hydrogens: Some(0), ..*atom }),
    ///     false => Some(*atom),
    /// });
    /// assert_eq!(methoxide.formula().to_string(), "CH3O");
    /// assert_eq!(methoxide.formula().charge(), -1);
    ///
    /// let methane = methanol.with_atoms(|atom| (atom.id() != oxygen).then_some(*atom));
    /// assert_eq!(methane.len(), 1);
    /// ```
    pub fn with_atoms(&self, atom: impl FnMut(AtomRef<'_>) -> Option<Atom>) -> Molecule {
        self.copy_atoms(atom).0
    }

    /// Returns the molecule made of `atoms` and the bonds of this molecule
    /// between them.
    ///
    /// The atoms are in the order they have in this molecule, regardless of
    /// their order in `atoms`. Each atom is copied unchanged, including its
    /// hydrogen count. An atom that had a bond to a removed atom therefore
    /// has one bond fewer: the cut is not capped with a hydrogen. As a
    /// result, two fragments cut in the same way can be compared with
    /// [`is_same_molecule`](Self::is_same_molecule).
    ///
    /// A tetrahedral centre or a double-bond configuration is kept only if
    /// every atom that defines it is in `atoms`.
    ///
    /// ```
    /// use mm_core::{BondOrder, Element, Hydrogens, MoleculeBuilder};
    ///
    /// let mut b = MoleculeBuilder::new();
    /// let carbon = b.add_atom(Element::Carbon);
    /// let oxygen = b.add_atom(Element::Oxygen);
    /// b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    /// let methanol = b.build(Hydrogens::Infer).unwrap();
    ///
    /// let hydroxyl = methanol.fragment(&[oxygen]);
    /// assert_eq!(hydroxyl.formula().to_string(), "HO");
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if an id is out of range. This occurs when the id comes from
    /// a different molecule.
    pub fn fragment(&self, atoms: &[AtomId]) -> Molecule {
        let keep = atoms
            .iter()
            .fold(AtomMap::new(self, false), |mut keep, &id| {
                keep[id] = true;
                keep
            });
        self.with_atoms(|atom| keep[atom.id()].then_some(*atom))
    }

    /// Returns the copy that [`with_atoms`](Self::with_atoms) describes,
    /// and the map from each atom to its copy.
    pub(crate) fn copy_atoms(
        &self,
        atom: impl FnMut(AtomRef<'_>) -> Option<Atom>,
    ) -> (Molecule, AtomMap<Option<AtomId>>) {
        let mut builder = MoleculeBuilder::new();
        let map = builder.append(self, atom);
        let copy = builder
            .build(Hydrogens::AsStated)
            .expect("a copy has no open aromatic bond, and no bond is added after its stereo");
        (copy, map)
    }

    /// Returns a copy of the molecule without some of its stereo
    /// configurations. A tetrahedral centre loses its chirality if
    /// `centre` returns `true` for its atom. A double bond loses its
    /// geometry if `bond` returns `true` for it.
    ///
    /// The atoms and the bonds do not change, so every [`AtomId`] and
    /// [`BondId`] identifies the same atom or bond in the copy.
    pub fn without_stereo(
        &self,
        centre: impl Fn(AtomId) -> bool,
        bond: impl Fn(BondId) -> bool,
    ) -> Molecule {
        let mut copy = self.clone();
        copy.stereocentres.retain(|stereo| !centre(stereo.centre));
        for (index, edge) in copy.bonds.iter_mut().enumerate() {
            if edge.stereo.is_some() && bond(BondId(index as u32)) {
                edge.stereo = None;
            }
        }
        copy
    }

    /// Returns whether `x` and `y` are cis or trans across the double bond
    /// `id`.
    ///
    /// `x` and `y` can be any neighbour of one end and any neighbour of the
    /// other end, in either order. Returns `None` if the configuration of
    /// the bond is not specified ([`Bond::stereo`]), or if `x` and `y` are
    /// not such a pair.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range. An out-of-range id comes from a
    /// different molecule.
    pub fn geometry(&self, id: BondId, x: AtomId, y: AtomId) -> Option<Geometry> {
        let bond = self.bond(id);
        let stereo = bond.stereo()?;
        let (a, b) = bond.atoms();
        let beside = |end, other, n| n != other && self.bond_between(end, n).is_some();
        let (x, y) = if beside(a, b, x) && beside(b, a, y) {
            (x, y)
        } else if beside(a, b, y) && beside(b, a, x) {
            (y, x)
        } else {
            return None;
        };
        let (reference_a, reference_b) = stereo.references;
        Some(if (x == reference_a) == (y == reference_b) {
            stereo.geometry
        } else {
            stereo.geometry.reversed()
        })
    }

    /// Returns the molecular formula, including hydrogens.
    pub fn formula(&self) -> Formula {
        Formula::of(self)
    }

    /// Returns every ring: the relevant cycles, smallest first. The
    /// [`rings`](crate::rings) module defines this set of rings.
    pub fn rings(&self) -> &[Ring] {
        self.rings.rings.values()
    }

    /// Returns the ring with id `id`.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range. An out-of-range id comes from a
    /// different molecule.
    pub fn ring(&self, id: RingId) -> &Ring {
        &self.rings.rings[id]
    }

    /// Returns every ring system, in order of the lowest atom id of each
    /// system.
    pub fn ring_systems(&self) -> &[RingSystem] {
        self.rings.systems.values()
    }

    /// Returns the ring system with id `id`.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range. An out-of-range id comes from a
    /// different molecule.
    pub fn ring_system(&self, id: RingSystemId) -> &RingSystem {
        &self.rings.systems[id]
    }

    /// Iterates over the rings of ring system `id`, smallest first.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range. An out-of-range id comes from a
    /// different molecule.
    pub fn rings_of(&self, id: RingSystemId) -> impl ExactSizeIterator<Item = &Ring> {
        let rings = self.ring_system(id).rings().iter();
        rings.map(|&ring| self.ring(ring))
    }

    /// Returns the ring system that contains bond `id`, or `None` if the
    /// bond is not in a ring.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range. An out-of-range id comes from a
    /// different molecule.
    pub fn ring_system_of(&self, id: BondId) -> Option<&RingSystem> {
        self.rings.by_bond[id].map(|system| &self.rings.systems[system])
    }
}

/// A handle to one atom of a [`Molecule`]: the atom id and a reference to
/// the molecule.
///
/// It dereferences to the [`Atom`], so `atom.kind` and `atom.charge`
/// read the fields of the atom directly.
#[derive(Debug, Clone, Copy)]
pub struct AtomRef<'m> {
    molecule: &'m Molecule,
    id: AtomId,
}

impl<'m> AtomRef<'m> {
    pub fn id(self) -> AtomId {
        self.id
    }

    pub fn molecule(self) -> &'m Molecule {
        self.molecule
    }

    /// Iterates over the atoms bonded to this atom, in the order in which
    /// their bonds were added. Implicit hydrogens are not atoms and are not
    /// included.
    pub fn neighbours(self) -> impl ExactSizeIterator<Item = AtomRef<'m>> {
        self.bonds().map(|(_, other)| other)
    }

    /// Iterates over the neighbours that are not hydrogen atoms.
    pub fn heavy_neighbours(self) -> impl Iterator<Item = AtomRef<'m>> {
        self.neighbours().filter(|to| !to.is(Element::Hydrogen))
    }

    /// Iterates over the bonds of this atom, each with the atom at its
    /// other end, in the order of [`neighbours`](AtomRef::neighbours).
    pub fn bonds(self) -> impl ExactSizeIterator<Item = (BondRef<'m>, AtomRef<'m>)> {
        let molecule = self.molecule;
        molecule.adjacency[self.id.index()].iter().map(move |&i| {
            let other = molecule.bonds[i]
                .other(self.id)
                .expect("adjacency lists only the atom's own bonds");
            (
                BondRef {
                    molecule,
                    id: BondId(i as u32),
                },
                AtomRef {
                    molecule,
                    id: other,
                },
            )
        })
    }

    /// Returns the total number of hydrogens on this atom: its implicit
    /// hydrogens ([`Atom::hydrogens`]) plus its neighbours that are explicit
    /// hydrogen atoms. An unknown implicit count contributes zero.
    pub fn hydrogen_count(self) -> usize {
        let atoms = self
            .neighbours()
            .filter(|to| to.is(Element::Hydrogen))
            .count();
        usize::from(self.hydrogens.unwrap_or(0)) + atoms
    }

    /// Returns the chirality of this atom as a tetrahedral centre, if the
    /// source specified one.
    pub fn stereo(self) -> Option<&'m Tetrahedral> {
        let centres = &self.molecule.stereocentres;
        centres
            .binary_search_by_key(&self.id, |t| t.centre)
            .ok()
            .map(|i| &centres[i])
    }

    /// Returns the number of atoms bonded to this atom. Implicit hydrogens
    /// are not included.
    pub fn degree(self) -> usize {
        self.molecule.adjacency[self.id.index()].len()
    }

    /// Iterates over the rings that contain this atom, smallest first.
    pub fn rings(self) -> impl ExactSizeIterator<Item = &'m Ring> {
        let rings = &self.molecule.rings;
        rings.by_atom[self.id].iter().map(|&id| &rings.rings[id])
    }

    /// Returns whether this atom is in at least one ring that is aromatic
    /// by `rule` ([`Ring::is_aromatic`]).
    ///
    /// This differs from [`is_stated_aromatic`](Self::is_stated_aromatic), which returns
    /// only the aromaticity that the source marked.
    pub fn in_aromatic_ring(self, rule: Aromaticity) -> bool {
        self.rings().any(|ring| ring.is_aromatic(rule))
    }

    /// Iterates over the ring systems that contain this atom. There are
    /// none for an atom that is not in a ring, one for most ring atoms, and
    /// two or more for a spiro atom, which joins ring systems.
    pub fn ring_systems(self) -> impl ExactSizeIterator<Item = &'m RingSystem> {
        let rings = &self.molecule.rings;
        let systems = rings.systems_by_atom[self.id].iter();
        systems.map(|&id| &rings.systems[id])
    }

    pub fn is_in_ring(self) -> bool {
        !self.molecule.rings.by_atom[self.id].is_empty()
    }

    /// Returns whether this atom is a plain hydrogen atom: a hydrogen atom
    /// that is equivalent to an implicit hydrogen of its neighbour.
    ///
    /// A plain hydrogen atom is neutral, has no specific isotope and no
    /// implicit hydrogens of its own, and has exactly one bond. That bond is
    /// a single bond to an atom that is not hydrogen. Deuterium, H⁺, the
    /// atoms of H₂ and a bridging hydrogen are not plain hydrogen atoms.
    pub fn is_plain_hydrogen(self) -> bool {
        let plain = self.is(Element::Hydrogen)
            && self.charge == 0
            && self.isotope.is_none()
            && self.hydrogens.unwrap_or(0) == 0;
        let mut bonds = self.bonds();
        plain
            && matches!(
                (bonds.next(), bonds.next()),
                (Some((bond, to)), None)
                    if bond.order() == BondOrder::Single && !to.is(Element::Hydrogen)
            )
    }

    /// Returns whether the source marked at least one bond of this atom as
    /// aromatic. A lowercase SMILES atom has this meaning. The result
    /// depends on how the source wrote the molecule. To test the atom with
    /// a rule of aromaticity, use
    /// [`in_aromatic_ring`](Self::in_aromatic_ring).
    pub fn is_stated_aromatic(self) -> bool {
        self.bonds().any(|(bond, _)| bond.is_stated_aromatic())
    }

    /// Returns the bond order sum of this atom: the total order of its
    /// bonds. This sum is compared with
    /// [`Element::normal_valences`](crate::Element::normal_valences) to infer
    /// the hydrogens of the atom. The sum saturates at `u8::MAX`.
    pub fn bond_sum(self) -> u8 {
        self.bonds()
            .map(|(bond, _)| bond.order().valence())
            .fold(0, u8::saturating_add)
    }
}

impl Deref for AtomRef<'_> {
    type Target = Atom;

    fn deref(&self) -> &Atom {
        &self.molecule.atoms[self.id.index()]
    }
}

/// Two handles are equal if they refer to the same atom of the same
/// molecule. The molecule must be the same object in memory; an equal
/// molecule at a different address does not compare equal.
impl PartialEq for AtomRef<'_> {
    fn eq(&self, other: &Self) -> bool {
        std::ptr::eq(self.molecule, other.molecule) && self.id == other.id
    }
}

impl Eq for AtomRef<'_> {}

/// A handle to one bond of a [`Molecule`]: the bond id and a reference to
/// the molecule.
///
/// It dereferences to the [`Bond`], so `bond.order()` and `bond.atoms()`
/// call the methods of the bond directly.
#[derive(Debug, Clone, Copy)]
pub struct BondRef<'m> {
    molecule: &'m Molecule,
    id: BondId,
}

impl<'m> BondRef<'m> {
    pub fn id(self) -> BondId {
        self.id
    }

    pub fn molecule(self) -> &'m Molecule {
        self.molecule
    }

    /// Returns handles to the atoms at the two ends, in the order in which
    /// the bond was added. These are the atoms of [`Bond::atoms`].
    pub fn ends(self) -> (AtomRef<'m>, AtomRef<'m>) {
        let (a, b) = self.atoms();
        (self.molecule.atom(a), self.molecule.atom(b))
    }

    /// Returns the ring system that contains this bond, or `None` if the
    /// bond is not in a ring.
    pub fn ring_system(self) -> Option<&'m RingSystem> {
        self.molecule.ring_system_of(self.id)
    }

    pub fn is_in_ring(self) -> bool {
        self.ring_system().is_some()
    }

    /// Iterates over the rings that contain this bond, smallest first.
    pub fn rings(self) -> impl Iterator<Item = &'m Ring> {
        let id = self.id;
        let (a, _) = self.ends();
        a.rings().filter(move |ring| ring.bonds().contains(&id))
    }

    /// Returns whether this bond is in at least one ring that is aromatic
    /// by `rule` ([`Ring::is_aromatic`]).
    ///
    /// This differs from
    /// [`is_stated_aromatic`](Bond::is_stated_aromatic), which returns
    /// only the aromaticity that the source marked. A Kekulé form and an
    /// aromatic form of the same molecule give the same result here.
    pub fn in_aromatic_ring(self, rule: Aromaticity) -> bool {
        self.rings().any(|ring| ring.is_aromatic(rule))
    }

    /// Returns whether `x` and `y` are cis or trans across this double
    /// bond. See [`Molecule::geometry`].
    pub fn geometry(self, x: AtomId, y: AtomId) -> Option<Geometry> {
        self.molecule.geometry(self.id, x, y)
    }
}

impl Deref for BondRef<'_> {
    type Target = Bond;

    fn deref(&self) -> &Bond {
        &self.molecule.bonds[self.id.index()]
    }
}

/// Two handles are equal if they refer to the same bond of the same
/// molecule. The molecule must be the same object in memory; an equal
/// molecule at a different address does not compare equal.
impl PartialEq for BondRef<'_> {
    fn eq(&self, other: &Self) -> bool {
        std::ptr::eq(self.molecule, other.molecule) && self.id == other.id
    }
}

impl Eq for BondRef<'_> {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Element;

    /// Returns the heavy-atom skeleton of acetic acid, CH3-C(=O)-OH.
    fn acetic_acid() -> (Molecule, [AtomId; 4]) {
        let mut b = MoleculeBuilder::new();
        let methyl = b.add_atom(Element::Carbon);
        let carboxyl = b.add_atom(Element::Carbon);
        let carbonyl_o = b.add_atom(Element::Oxygen);
        let hydroxyl_o = b.add_atom(Element::Oxygen);
        b.add_bond(methyl, carboxyl, BondOrder::Single).unwrap();
        b.add_bond(carboxyl, carbonyl_o, BondOrder::Double).unwrap();
        b.add_bond(carboxyl, hydroxyl_o, BondOrder::Single).unwrap();
        (
            b.build(Hydrogens::AsStated).unwrap(),
            [methyl, carboxyl, carbonyl_o, hydroxyl_o],
        )
    }

    #[test]
    fn bond_sums_and_degrees() {
        let (mol, [methyl, carboxyl, carbonyl_o, hydroxyl_o]) = acetic_acid();
        let sums: Vec<_> = [methyl, carboxyl, carbonyl_o, hydroxyl_o]
            .map(|id| (mol.atom(id).degree(), mol.atom(id).bond_sum()))
            .into();
        assert_eq!(sums, [(1, 1), (3, 4), (1, 2), (1, 1)]);
    }

    #[test]
    fn bonds_and_neighbours_give_the_atom_at_the_other_end() {
        let (mol, [methyl, carboxyl, carbonyl_o, _]) = acetic_acid();
        let mut seen: Vec<_> = mol
            .atom(carboxyl)
            .bonds()
            .map(|(bond, atom)| (atom.element().unwrap(), bond.order()))
            .collect();
        seen.sort();
        assert_eq!(
            seen,
            [
                (Element::Carbon, BondOrder::Single),
                (Element::Oxygen, BondOrder::Single),
                (Element::Oxygen, BondOrder::Double),
            ]
        );
        let oxygen = mol.atom(carbonyl_o).neighbours().next().unwrap();
        assert_eq!(oxygen, mol.atom(carboxyl));
        assert_ne!(oxygen, mol.atom(methyl));
    }

    #[test]
    fn atom_refs_deref_to_the_atom() {
        let (mol, [_, _, carbonyl_o, _]) = acetic_acid();
        let o = mol.atom(carbonyl_o);
        assert!(o.is(Element::Oxygen));
        assert_eq!(o.hydrogens, None);
    }

    #[test]
    fn bad_bonds_are_refused() {
        let mut b = MoleculeBuilder::new();
        let c = b.add_atom(Element::Carbon);
        let o = b.add_atom(Element::Oxygen);
        b.add_bond(c, o, BondOrder::Single).unwrap();

        assert_eq!(
            b.add_bond(o, c, BondOrder::Double),
            Err(BondError::AlreadyBonded(o, c))
        );
        assert_eq!(
            b.add_bond(c, c, BondOrder::Single),
            Err(BondError::SelfBond(c))
        );

        let mut other = MoleculeBuilder::new();
        other.add_atom(Element::Carbon);
        other.add_atom(Element::Carbon);
        let stray = other.add_atom(Element::Carbon);
        assert_eq!(
            b.add_bond(c, stray, BondOrder::Single),
            Err(BondError::UnknownAtom(stray))
        );
    }

    #[test]
    fn infer_hydrogens_fills_acetic_acid() {
        let (mol, ids) = acetic_acid();
        let mol = mol.infer_hydrogens();
        let hydrogens = ids.map(|id| mol.atom(id).hydrogens);
        // CH3-C(=O)-OH
        assert_eq!(hydrogens, [Some(3), Some(0), Some(0), Some(1)]);
    }

    #[test]
    fn infer_hydrogens_picks_sulfur_valence_from_its_bonds() {
        // Methanethiol CS, DMSO CS(=O)C, and dimethyl sulfone CS(=O)(=O)C.
        let sulfur_h = |oxygens: &[BondOrder]| {
            let mut b = MoleculeBuilder::new();
            let s = b.add_atom(Element::Sulfur);
            let c = b.add_atom(Element::Carbon);
            b.add_bond(s, c, BondOrder::Single).unwrap();
            if !oxygens.is_empty() {
                let c2 = b.add_atom(Element::Carbon);
                b.add_bond(s, c2, BondOrder::Single).unwrap();
            }
            for &order in oxygens {
                let o = b.add_atom(Element::Oxygen);
                b.add_bond(s, o, order).unwrap();
            }
            b.build(Hydrogens::Infer).unwrap().atom(s).hydrogens
        };
        assert_eq!(sulfur_h(&[]), Some(1));
        assert_eq!(sulfur_h(&[BondOrder::Double]), Some(0));
        assert_eq!(sulfur_h(&[BondOrder::Double, BondOrder::Double]), Some(0));
    }

    #[test]
    fn infer_hydrogens_leaves_known_counts_alone() {
        // `[C]` in SMILES is a carbon with a known count of zero hydrogens.
        let mut b = MoleculeBuilder::new();
        let bare = b.add_atom(Atom {
            hydrogens: Some(0),
            ..Atom::new(Element::Carbon)
        });
        let mol = b.build(Hydrogens::Infer).unwrap();
        assert_eq!(mol.atom(bare).hydrogens, Some(0));
    }

    #[test]
    fn infer_hydrogens_leaves_what_it_cannot_infer_unknown() {
        let mut b = MoleculeBuilder::new();
        let iron = b.add_atom(Element::Iron);
        let ferrous = b.add_atom(Atom {
            charge: 2,
            ..Atom::new(Element::Iron)
        });
        let mol = b.build(Hydrogens::Infer).unwrap();
        assert_eq!(mol.atom(iron).hydrogens, None);
        assert_eq!(mol.atom(ferrous).hydrogens, None);
    }

    #[test]
    fn infer_hydrogens_uses_the_valences_of_a_charged_atom() {
        let charged = |element, charge| Atom {
            charge,
            ..Atom::new(element)
        };
        // Acetate with an ammonium, a sodium and a chloride ion.
        let mut b = MoleculeBuilder::new();
        let methyl = b.add_atom(Element::Carbon);
        let carboxyl = b.add_atom(Element::Carbon);
        let carbonyl = b.add_atom(Element::Oxygen);
        let oxide = b.add_atom(charged(Element::Oxygen, -1));
        let ammonium = b.add_atom(charged(Element::Nitrogen, 1));
        let sodium = b.add_atom(charged(Element::Sodium, 1));
        let chloride = b.add_atom(charged(Element::Chlorine, -1));
        b.add_bond(methyl, carboxyl, BondOrder::Single).unwrap();
        b.add_bond(carboxyl, carbonyl, BondOrder::Double).unwrap();
        b.add_bond(carboxyl, oxide, BondOrder::Single).unwrap();
        let mol = b.build(Hydrogens::Infer).unwrap();
        assert_eq!(mol.check_hydrogens(), Ok(()));
        let count = |id| mol.atom(id).hydrogens;
        assert_eq!(
            [oxide, ammonium, sodium, chloride].map(count),
            [Some(0), Some(4), Some(0), Some(0)]
        );
    }

    /// Returns the inferred hydrogen count of atom 0 of a molecule built
    /// from `atoms` and `bonds`. The atoms are neutral with unknown counts.
    /// Each bond gives two atom indices and an order.
    fn inferred(atoms: &[Element], bonds: &[(usize, usize, BondOrder)]) -> Option<u8> {
        let mut b = MoleculeBuilder::new();
        let ids: Vec<_> = atoms.iter().map(|&e| b.add_atom(e)).collect();
        for &(x, y, order) in bonds {
            b.add_bond(ids[x], ids[y], order).unwrap();
        }
        b.build(Hydrogens::Infer).unwrap().atom(ids[0]).hydrogens
    }

    #[test]
    fn infer_hydrogens_takes_bonds_past_the_lowest_valence_to_a_metal_as_dative() {
        use BondOrder::*;
        use Element::*;
        // Trimethylamine on copper, trimethylphosphine on palladium, and
        // dimethyl sulfide on iron. No hydrogen is added for a higher valence.
        let ligand = |centre, metal| {
            inferred(
                &[centre, Carbon, Carbon, Carbon, metal],
                &[
                    (0, 1, Single),
                    (0, 2, Single),
                    (0, 3, Single),
                    (0, 4, Single),
                ],
            )
        };
        assert_eq!(ligand(Nitrogen, Copper), Some(0));
        assert_eq!(ligand(Phosphorus, Palladium), Some(0));
        let sulfide = inferred(
            &[Sulfur, Carbon, Carbon, Iron],
            &[(0, 1, Single), (0, 2, Single), (0, 3, Single)],
        );
        assert_eq!(sulfide, Some(0));
        // An imine nitrogen, as in a pyridine, on copper.
        let imine = inferred(
            &[Nitrogen, Carbon, Carbon, Copper],
            &[(0, 1, Double), (0, 2, Single), (0, 3, Single)],
        );
        assert_eq!(imine, Some(0));
        // DMSO bound through its sulfur.
        let dmso = inferred(
            &[Sulfur, Carbon, Carbon, Oxygen, Ruthenium],
            &[
                (0, 1, Single),
                (0, 2, Single),
                (0, 3, Double),
                (0, 4, Single),
            ],
        );
        assert_eq!(dmso, Some(0));
        // A sulfur that bridges two metals.
        let bridge = inferred(
            &[Sulfur, Carbon, Iron, Iron],
            &[(0, 1, Single), (0, 2, Single), (0, 3, Single)],
        );
        assert_eq!(bridge, Some(0));
    }

    #[test]
    fn infer_hydrogens_within_the_lowest_valence_counts_metal_bonds() {
        use BondOrder::*;
        use Element::*;
        // Amido and hydroxo ligands, as OpenSMILES reads `N[Cu]` and `O[Cu]`.
        assert_eq!(inferred(&[Nitrogen, Copper], &[(0, 1, Single)]), Some(2));
        assert_eq!(inferred(&[Oxygen, Copper], &[(0, 1, Single)]), Some(1));
        assert_eq!(
            inferred(
                &[Nitrogen, Carbon, Copper],
                &[(0, 1, Single), (0, 2, Single)]
            ),
            Some(1)
        );
        // Organometallic carbons: methyl on magnesium and methyl on zinc.
        assert_eq!(inferred(&[Carbon, Magnesium], &[(0, 1, Single)]), Some(3));
        assert_eq!(inferred(&[Carbon, Zinc], &[(0, 1, Single)]), Some(3));
        // Zinc has no normal valences, so its count is unknown.
        assert_eq!(inferred(&[Zinc, Carbon], &[(0, 1, Single)]), None);
    }

    #[test]
    fn infer_hydrogens_still_reaches_higher_valences_without_metals() {
        use BondOrder::*;
        use Element::*;
        // Methylphosphinic acid, CP(=O)O, gets one P-H for valence 5.
        let phosphinic = inferred(
            &[Phosphorus, Carbon, Oxygen, Oxygen],
            &[(0, 1, Single), (0, 2, Double), (0, 3, Single)],
        );
        assert_eq!(phosphinic, Some(1));
        // OpenSMILES reads this nitrogen as neutral with four single bonds
        // to carbon.
        let nitrogen = inferred(
            &[Nitrogen, Carbon, Carbon, Carbon, Carbon],
            &[
                (0, 1, Single),
                (0, 2, Single),
                (0, 3, Single),
                (0, 4, Single),
            ],
        );
        assert_eq!(nitrogen, Some(1));
    }

    #[test]
    fn infer_hydrogens_on_a_metal_bound_atom_with_a_known_count_is_unchanged() {
        let mut b = MoleculeBuilder::new();
        let n = b.add_atom(Atom {
            hydrogens: Some(3),
            ..Atom::new(Element::Nitrogen)
        });
        let cu = b.add_atom(Element::Copper);
        b.add_bond(n, cu, BondOrder::Single).unwrap();
        let mol = b.build(Hydrogens::Infer).unwrap();
        assert_eq!(mol.atom(n).hydrogens, Some(3));
        assert_eq!(mol.atom(cu).hydrogens, None);
    }

    /// A carbon bonded to F, Cl and Br, with one implicit hydrogen.
    fn halomethane() -> (MoleculeBuilder, AtomId, [Neighbour; 3]) {
        let mut b = MoleculeBuilder::new();
        let f = b.add_atom(Element::Fluorine);
        let c = b.add_atom(Atom {
            hydrogens: Some(1),
            ..Atom::new(Element::Carbon)
        });
        let cl = b.add_atom(Element::Chlorine);
        let br = b.add_atom(Element::Bromine);
        for x in [f, cl, br] {
            b.add_bond(c, x, BondOrder::Single).unwrap();
        }
        (b, c, [f, cl, br].map(Neighbour::Atom))
    }

    #[test]
    fn a_tetrahedral_centre_is_the_same_given_in_any_order() {
        let h = Neighbour::Hydrogen;
        let (mut b, c, [f, cl, br]) = halomethane();
        b.set_tetrahedral(c, [f, h, cl, br], Winding::Clockwise)
            .unwrap();
        let first = b.build(Hydrogens::AsStated).unwrap();

        let (mut b, c, _) = halomethane();
        b.set_tetrahedral(c, [br, cl, h, f], Winding::Clockwise)
            .unwrap();
        // A second call replaces the first. It is the same centre, seen from
        // the hydrogen.
        b.set_tetrahedral(c, [h, f, cl, br], Winding::Anticlockwise)
            .unwrap();
        let second = b.build(Hydrogens::AsStated).unwrap();
        assert_eq!(first, second);
        assert_eq!(first.stereocentres().len(), 1);
        assert_eq!(first.atom(c).stereo().unwrap().neighbours(), [f, cl, br, h]);

        let (mut b, c, _) = halomethane();
        b.set_tetrahedral(c, [f, h, br, cl], Winding::Clockwise)
            .unwrap();
        assert_ne!(
            first,
            b.build(Hydrogens::AsStated).unwrap(),
            "the mirror image"
        );
        let (b, _, _) = halomethane();
        assert_ne!(
            first,
            b.build(Hydrogens::AsStated).unwrap(),
            "no handedness stated"
        );
    }

    #[test]
    fn a_tetrahedral_centre_needs_its_own_four_neighbours() {
        let h = Neighbour::Hydrogen;
        let (mut b, c, [f, cl, br]) = halomethane();
        let stray = b.add_atom(Element::Iodine);
        let not_them = Err(StereoError::NotTheNeighbours(c));
        for neighbours in [
            [f, cl, br, Neighbour::LonePair],
            [f, cl, cl, h],
            [f, cl, Neighbour::Atom(stray), h],
            [f, cl, h, Neighbour::LonePair],
        ] {
            assert_eq!(
                b.set_tetrahedral(c, neighbours, Winding::Clockwise),
                not_them
            );
        }
        assert!(
            b.build(Hydrogens::AsStated)
                .unwrap()
                .stereocentres()
                .is_empty()
        );
    }

    /// 1-bromo-1-chloro-2-fluoroethene: Cl and Br on one carbon, F on the
    /// other.
    fn haloethene() -> (MoleculeBuilder, [AtomId; 5]) {
        let mut b = MoleculeBuilder::new();
        let ids @ [cl, c1, br, c2, f] = [
            Element::Chlorine,
            Element::Carbon,
            Element::Bromine,
            Element::Carbon,
            Element::Fluorine,
        ]
        .map(|e| b.add_atom(e));
        b.add_bond(cl, c1, BondOrder::Single).unwrap();
        b.add_bond(c1, br, BondOrder::Single).unwrap();
        b.add_bond(c1, c2, BondOrder::Double).unwrap();
        b.add_bond(c2, f, BondOrder::Single).unwrap();
        (b, ids)
    }

    #[test]
    fn double_bond_geometry_is_the_same_given_by_either_neighbour() {
        let (mut b, [cl, c1, _, c2, f]) = haloethene();
        b.set_bond_stereo((c1, cl), (c2, f), Geometry::Trans)
            .unwrap();
        let first = b.build(Hydrogens::AsStated).unwrap();

        // Br is trans to Cl, so it is cis to F. The result does not depend
        // on the order of the ends.
        let (mut b, [cl, c1, br, c2, f]) = haloethene();
        b.set_bond_stereo((c2, f), (c1, br), Geometry::Cis).unwrap();
        let second = b.build(Hydrogens::AsStated).unwrap();
        assert_eq!(first, second);

        let double = first.bond_between(c1, c2).unwrap();
        let stereo = double.stereo().unwrap();
        assert_eq!(stereo.references(), (cl, f));
        assert_eq!(stereo.geometry(), Geometry::Trans);
        assert_eq!(double.geometry(f, br), Some(Geometry::Cis));
        assert_eq!(first.geometry(double.id(), cl, br), None);
        assert_eq!(first.bond_between(cl, c1).unwrap().stereo(), None);
    }

    #[test]
    fn double_bond_geometry_needs_a_double_bond_and_its_neighbours() {
        let (mut b, [cl, c1, br, c2, f]) = haloethene();
        assert_eq!(
            b.set_bond_stereo((cl, c1), (c1, br), Geometry::Cis),
            Err(StereoError::NotADoubleBond { a: cl, b: c1 })
        );
        assert_eq!(
            b.set_bond_stereo((c1, c2), (c2, f), Geometry::Cis),
            Err(StereoError::NotASubstituent { atom: c2, end: c1 })
        );
        assert_eq!(
            b.set_bond_stereo((c1, f), (c2, f), Geometry::Cis),
            Err(StereoError::NotASubstituent { atom: f, end: c1 })
        );
    }

    #[test]
    fn check_hydrogens_names_each_atom_whose_count_is_not_known() {
        let (skeleton, [methyl, carboxyl, carbonyl_o, hydroxyl_o]) = acetic_acid();
        let unknown = skeleton.check_hydrogens().unwrap_err();
        assert_eq!(unknown.atoms(), [methyl, carboxyl, carbonyl_o, hydroxyl_o]);
        assert_eq!(
            unknown.to_string(),
            "the hydrogen counts of atoms 0, 1, 2, 3 are not known"
        );

        let acid = skeleton.infer_hydrogens();
        assert_eq!(acid.check_hydrogens(), Ok(()));

        // Inference leaves the count of a transition metal unknown.
        let mut b = MoleculeBuilder::new();
        let carbon = b.add_atom(Element::Carbon);
        let iron = b.add_atom(Element::Iron);
        b.add_bond(carbon, iron, BondOrder::Single).unwrap();
        let unknown = b.build(Hydrogens::Infer).unwrap().check_hydrogens();
        assert_eq!(
            unknown.as_ref().map_err(UnknownHydrogens::atoms),
            Err(&[iron][..])
        );
        assert_eq!(
            unknown.unwrap_err().to_string(),
            "the hydrogen count of atom 1 is not known"
        );
    }

    #[test]
    fn a_centre_given_another_bond_after_it_was_set_is_refused() {
        let h = Neighbour::Hydrogen;
        let (mut b, c, [f, cl, br]) = halomethane();
        b.set_tetrahedral(c, [f, cl, br, h], Winding::Clockwise)
            .unwrap();
        let iodine = b.add_atom(Element::Iodine);
        b.add_bond(c, iodine, BondOrder::Single).unwrap();
        assert_eq!(
            b.build(Hydrogens::Infer),
            Err(BuildError::Stereo(StereoError::NotTheNeighbours(c)))
        );
    }

    #[test]
    fn a_tetrahedral_centre_sets_the_hydrogen_count_of_its_atom() {
        // A carbon bonded to F and Cl, with no stated hydrogen count.
        // Inference gives it two hydrogens.
        let skeleton = || {
            let mut b = MoleculeBuilder::new();
            let [c, f, cl] =
                [Element::Carbon, Element::Fluorine, Element::Chlorine].map(|e| b.add_atom(e));
            b.add_bond(c, f, BondOrder::Single).unwrap();
            b.add_bond(c, cl, BondOrder::Single).unwrap();
            (b, c, [f, cl].map(Neighbour::Atom))
        };
        let (b, c, _) = skeleton();
        assert_eq!(
            b.build(Hydrogens::Infer).unwrap().atom(c).hydrogens,
            Some(2)
        );

        // A centre set with one hydrogen and a lone pair has one hydrogen.
        let (mut b, c, [f, cl]) = skeleton();
        let neighbours = [f, cl, Neighbour::Hydrogen, Neighbour::LonePair];
        b.set_tetrahedral(c, neighbours, Winding::Clockwise)
            .unwrap();
        let mol = b.clone().build(Hydrogens::Infer).unwrap();
        assert_eq!(mol.atom(c).hydrogens, Some(1));
        assert_eq!(mol.atom(c).stereo().unwrap().neighbours(), {
            let mut sorted = neighbours;
            sorted.sort();
            sorted
        });
        // A later inference does not change the count.
        let stated = b.build(Hydrogens::AsStated).unwrap();
        assert_eq!(stated.atom(c).hydrogens, Some(1));
        assert_eq!(stated.infer_hydrogens(), mol);

        // A centre set with no hydrogen has zero hydrogens.
        let (mut b, c, [f, cl]) = skeleton();
        let lone_pair = Neighbour::LonePair;
        assert_eq!(
            b.set_tetrahedral(c, [f, cl, lone_pair, lone_pair], Winding::Clockwise),
            Err(StereoError::NotTheNeighbours(c)),
            "refused, and the count left alone"
        );
        let third = b.add_atom(Element::Bromine);
        b.add_bond(c, third, BondOrder::Single).unwrap();
        b.set_tetrahedral(c, [f, cl, third.into(), lone_pair], Winding::Clockwise)
            .unwrap();
        assert_eq!(
            b.build(Hydrogens::Infer).unwrap().atom(c).hydrogens,
            Some(0)
        );
    }

    #[test]
    fn a_double_bond_end_given_a_third_neighbour_after_it_was_set_is_refused() {
        let (mut b, [cl, c1, _, c2, f]) = haloethene();
        b.set_bond_stereo((c1, cl), (c2, f), Geometry::Trans)
            .unwrap();
        let methyl = b.add_atom(Element::Carbon);
        b.add_bond(c1, methyl, BondOrder::Single).unwrap();
        assert_eq!(
            b.build(Hydrogens::Infer),
            Err(BuildError::Stereo(StereoError::NotPlanar(c1)))
        );
    }

    #[test]
    fn double_bond_geometry_is_the_same_whenever_the_bonds_around_it_are_added() {
        // 1-chloro-2-fluoropropene. The methyl is added first, so it is the
        // lowest neighbour of its carbon.
        let skeleton = || {
            let mut b = MoleculeBuilder::new();
            let ids @ [methyl, cl, c1, c2, f] = [
                Element::Carbon,
                Element::Chlorine,
                Element::Carbon,
                Element::Carbon,
                Element::Fluorine,
            ]
            .map(|e| b.add_atom(e));
            b.add_bond(cl, c1, BondOrder::Single).unwrap();
            b.add_bond(c1, c2, BondOrder::Double).unwrap();
            b.add_bond(c2, f, BondOrder::Single).unwrap();
            (b, ids, (c2, methyl))
        };

        let (mut b, [_, cl, c1, c2, f], (end, methyl)) = skeleton();
        b.add_bond(end, methyl, BondOrder::Single).unwrap();
        b.set_bond_stereo((c1, cl), (c2, f), Geometry::Trans)
            .unwrap();
        let first = b.build(Hydrogens::Infer).unwrap();

        let (mut b, [_, cl, c1, c2, f], (end, methyl)) = skeleton();
        b.set_bond_stereo((c1, cl), (c2, f), Geometry::Trans)
            .unwrap();
        b.add_bond(end, methyl, BondOrder::Single).unwrap();
        let second = b.build(Hydrogens::Infer).unwrap();

        assert_eq!(first, second);
        let double = second.bond_between(c1, c2).unwrap();
        assert_eq!(double.stereo().unwrap().references(), (cl, methyl));
        assert_eq!(double.geometry(cl, f), Some(Geometry::Trans));
        assert_eq!(double.geometry(cl, methyl), Some(Geometry::Cis));
    }

    #[test]
    #[should_panic(expected = "is not in this molecule")]
    fn out_of_range_ids_panic() {
        let (mol, _) = acetic_acid();
        let mut other = MoleculeBuilder::new();
        for _ in 0..5 {
            other.add_atom(Element::Carbon);
        }
        let stray = other.add_atom(Element::Carbon);
        mol.atom(stray);
    }

    #[test]
    fn a_copied_centre_keeps_its_chirality_when_its_hydrogen_atom_becomes_a_count() {
        // A carbon with F, Cl, Br and a hydrogen that is an atom.
        let mut b = MoleculeBuilder::new();
        let centre = b.add_atom(Atom {
            hydrogens: Some(0),
            ..Atom::from(Element::Carbon)
        });
        let around = [
            Element::Fluorine,
            Element::Chlorine,
            Element::Bromine,
            Element::Hydrogen,
        ]
        .map(|element| {
            let atom = b.add_atom(Atom {
                hydrogens: Some(0),
                ..Atom::from(element)
            });
            b.add_bond(centre, atom, BondOrder::Single).unwrap();
            atom
        });
        b.set_tetrahedral(centre, around.map(Neighbour::Atom), Winding::Clockwise)
            .unwrap();
        let explicit = b.build(Hydrogens::AsStated).unwrap();
        let hydrogen = around[3];

        // Remove the hydrogen atom and add it to the count on the carbon.
        let mut b = MoleculeBuilder::new();
        let map = b.append(&explicit, |atom| match atom.id() {
            id if id == hydrogen => None,
            id if id == centre => Some(Atom {
                hydrogens: Some(1),
                ..*atom
            }),
            _ => Some(*atom),
        });
        let counted = b.build(Hydrogens::AsStated).unwrap();
        let stated = counted.atom(map[centre].unwrap()).stereo().unwrap();
        let [f, cl, br] = [0, 1, 2].map(|i| Neighbour::Atom(map[around[i]].unwrap()));
        assert_eq!(
            stated.winding_of([f, cl, br, Neighbour::Hydrogen]),
            Some(Winding::Clockwise)
        );

        // If the hydrogen is removed and not counted, the centre has only
        // three neighbours. It has no stereo.
        let mut b = MoleculeBuilder::new();
        let map = b.append(&explicit, |atom| (atom.id() != hydrogen).then_some(*atom));
        let short = b.build(Hydrogens::AsStated).unwrap();
        assert!(short.atom(map[centre].unwrap()).stereo().is_none());
    }
}
