//! A molecule as a graph: atoms joined by bonds.
//!
//! A molecule is assembled with a [`MoleculeBuilder`] and then frozen into a
//! [`Molecule`], which never changes. So an [`AtomId`] a molecule handed out
//! stays valid for that molecule's whole life, with nothing that could delete
//! the atom out from under it. Changing a molecule means building a new one.
//!
//! Walking a molecule is done through [`AtomRef`] and [`BondRef`] handles,
//! which borrow the molecule they came from and so cannot be pointed at a
//! different one. A bare [`AtomId`] or [`BondId`] is only for *storing* a
//! reference to an atom or bond, in a field or in an
//! [`AtomMap`].
//!
//! An [`AtomId`] does not record which molecule it came from, so one used on
//! the wrong molecule is caught only if it is out of range there. If borrowing
//! handles get cumbersome — atoms held across an API boundary, say, or kept
//! alongside an owned molecule — the fallback is an owned id carrying a
//! process-unique molecule id, taken from a global counter when the molecule
//! is built and checked on every lookup. Nothing needs it yet.
//!
//! Building a molecule also finds its rings ([`Molecule::rings`]), and gives
//! any aromatic bonds whose order was left open single or double orders.
//!
//! Where the source states them, a molecule also holds its tetrahedral
//! centres and double-bond geometries: see the [`stereo`](crate::stereo)
//! module.

use std::ops::Deref;

use thiserror::Error;

use crate::kekule::{self, KekuleError};
use crate::rings::{Ring, RingId, RingSystem, RingSystemId, Rings, is_metal};
use crate::stereo::{BondStereo, Geometry, Neighbour, StereoError, Tetrahedral, Winding};
use crate::{AromaticOrder, Atom, AtomMap, Bond, BondId, BondOrder, Element, Formula};

/// Names one atom of a [`Molecule`].
///
/// It can only be had from the builder or molecule that holds the atom: there
/// is no way to make one from an integer. An id is meaningful only for the
/// molecule it came from; see the [module docs](self).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct AtomId(pub(crate) u32);

impl AtomId {
    /// The atom's position in the molecule, counting from 0 in the order the
    /// atoms were added.
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// Written as its [`index`](AtomId::index): `3`.
impl std::fmt::Display for AtomId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.index().fmt(f)
    }
}

/// Why a bond could not be added.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum BondError {
    #[error("atom {0} is not in this molecule")]
    UnknownAtom(AtomId),
    #[error("atom {0} cannot be bonded to itself")]
    SelfBond(AtomId),
    #[error("atoms {0} and {1} are already bonded")]
    AlreadyBonded(AtomId, AtomId),
}

/// Why [`MoleculeBuilder::build`] could not build a molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum BuildError {
    /// The aromatic bonds left open could not be made single and double.
    #[error(transparent)]
    Kekule(#[from] KekuleError),
    /// Stereo that was stated no longer fits the bonds: one was added to
    /// a centre, or to an end of a double bond, after its stereo was set.
    #[error(transparent)]
    Stereo(#[from] StereoError),
}

/// Some atoms' hydrogen counts are not known ([`Atom::hydrogens`] is
/// `None`), and what was asked turns on them: a lone pair or a C–H, an
/// alcohol or an ether. From [`Molecule::check_hydrogens`].
///
/// A molecule built with [`Hydrogens::Infer`] has every count known but
/// those of charged atoms and of the transition metals, which no valence
/// says. A molecule read from SMILES or the CCD has every count known.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("{} not known", Self::list(&self.atoms))]
pub struct UnknownHydrogens {
    atoms: Vec<AtomId>,
}

impl UnknownHydrogens {
    /// The atoms whose count is not known, in order of id. Never empty.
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

/// What [`MoleculeBuilder::build`] does about hydrogens the atoms do not
/// state: those whose [`Atom::hydrogens`] is `None`.
///
/// Every build says which, because the two give different molecules and
/// neither is a safe thing to get by not thinking about it. A carbon added
/// as a bare [`Element`] with one bond is a methyl group if its hydrogens
/// are inferred, and an atom of unknown hydrogen count if not, which reads
/// as none wherever a count is needed: in the formula, in matching, in
/// what the molecule is recognised as.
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
    /// Fill in each count not stated from the atom's bonds and its
    /// element's usual valences, as SMILES does for `C` and `O`: what
    /// [`Molecule::infer_hydrogens`] does, which says what it cannot
    /// infer. Counts that are stated, zero included, are kept.
    ///
    /// This is what a molecule built by hand from elements and bonds
    /// nearly always wants.
    Infer,
    /// Leave each count as the atoms state it, `None` where they do not.
    ///
    /// For a source that states every count, as the CCD does by listing
    /// each hydrogen as an atom, and for a skeleton whose hydrogens are
    /// not wanted or not yet known.
    AsStated,
}

/// Assembles a [`Molecule`] an atom and a bond at a time.
#[derive(Debug, Clone, Default)]
pub struct MoleculeBuilder {
    atoms: Vec<Atom>,
    bonds: Vec<Bond>,
    /// For each atom, the indices into `bonds` of the bonds it is on.
    adjacency: Vec<Vec<usize>>,
    /// The aromatic bonds whose order [`MoleculeBuilder::build`] chooses.
    open: Vec<usize>,
    stereocentres: Vec<Tetrahedral>,
}

impl MoleculeBuilder {
    pub fn new() -> MoleculeBuilder {
        MoleculeBuilder::default()
    }

    /// Adds an atom, returning the id that names it.
    pub fn add_atom(&mut self, atom: impl Into<Atom>) -> AtomId {
        let id = AtomId(u32::try_from(self.atoms.len()).expect("more than u32::MAX atoms"));
        self.atoms.push(atom.into());
        self.adjacency.push(Vec::new());
        id
    }

    /// Bonds two atoms already added. There is at most one bond between any
    /// pair of atoms; to make it double, add it as [`BondOrder::Double`].
    pub fn add_bond(&mut self, a: AtomId, b: AtomId, order: BondOrder) -> Result<(), BondError> {
        self.push_bond(a, b, order, false).map(drop)
    }

    /// Bonds two atoms with a bond the source calls aromatic
    /// ([`Bond::is_aromatic`]).
    ///
    /// `order` is the bond's order in a Kekulé form, where the source gives
    /// one, as the CCD does, or [`AromaticOrder::Open`] to leave it to
    /// [`build`](Self::build) to choose single or double, as SMILES's
    /// `c1ccccc1` does.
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

    /// States the handedness of a tetrahedral centre. Looking from the first
    /// of `neighbours` towards `centre`, the other three run `winding` in
    /// the order given.
    ///
    /// `neighbours` must be every atom bonded to `centre`, so set this once
    /// its bonds are added, made up to four with its hydrogen
    /// ([`Neighbour::Hydrogen`], if it has exactly one held as a count) or
    /// its lone pair. The order is free: the molecule keeps the centre in
    /// one fixed form ([`Tetrahedral`]). Setting a centre again replaces
    /// what was set.
    ///
    /// A centre states its hydrogen count. If `centre`'s
    /// [`Atom::hydrogens`] is not yet known, this makes it one if
    /// [`Neighbour::Hydrogen`] is among `neighbours` and none if not, so
    /// that [`Hydrogens::Infer`] cannot later give it a count the centre
    /// does not show.
    ///
    /// [`build`](Self::build) checks the centre again, and refuses it if a
    /// bond added since has given it a neighbour it does not list.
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

    /// Whether `neighbours`, four of them all different, are the atoms
    /// bonded to `centre` so far, with a hydrogen or lone pair to make up
    /// the number.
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

    /// States the geometry of the double bond between `a` and `b`:
    /// `beside_a`, a neighbour of `a`, and `beside_b`, a neighbour of `b`,
    /// are `geometry` across it.
    ///
    /// Either neighbour of an end will do: the molecule keeps the geometry
    /// in one fixed form ([`BondStereo`]), so set this once the bonds
    /// around both ends are added. The bond must have been added as
    /// [`BondOrder::Double`], not as an aromatic bond with its order left
    /// open.
    ///
    /// [`build`](Self::build) checks the geometry again, and refuses it if
    /// a bond added since has given an end a third neighbour off the
    /// double bond.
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
            .ok_or(StereoError::NotADoubleBond(a, b))?;
        self.bonds[bond].stereo =
            Some(self.bond_stereo(bond, (a, beside_a), (b, beside_b), geometry)?);
        Ok(())
    }

    /// Double bond `bond`'s geometry in its fixed form, given as
    /// [`set_bond_stereo`](Self::set_bond_stereo) is given it, against the
    /// bonds so far.
    fn bond_stereo(
        &self,
        bond: usize,
        (a, beside_a): (AtomId, AtomId),
        (b, beside_b): (AtomId, AtomId),
        geometry: Geometry,
    ) -> Result<BondStereo, StereoError> {
        // The lowest neighbour of `end` off the double bond, and whether
        // `beside` is it.
        let reference = |end: AtomId, other: AtomId, beside: AtomId| {
            let off: Vec<AtomId> = self.adjacency[end.index()]
                .iter()
                .filter_map(|&i| self.bonds[i].other(end))
                .filter(|&n| n != other)
                .collect();
            if !off.contains(&beside) {
                return Err(StereoError::NotASubstituent(beside, end));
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

    /// Checks every stated centre and double-bond geometry against the
    /// bonds as they finally are, putting each geometry back in its fixed
    /// form: a bond added since may have given an end a lower neighbour.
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

    /// Adds a copy of `molecule`, or of part of it: the atoms `atom` gives,
    /// as it gives them, in their order, with every bond between two atoms
    /// that are kept. The map says which new atom each atom of `molecule`
    /// became, `None` for one left out.
    ///
    /// This is how a molecule is changed, by building it again, and how
    /// several are joined into one: copy each in, then bond them.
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
    /// // Two methanols less a water: dimethyl ether.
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
    /// Stereo is kept where everything it is told by is kept. A centre that
    /// lost its one hydrogen has a lone pair in its place, and the other
    /// way round; one whose hydrogen was an atom that is left out, and
    /// that now counts one hydrogen, has that in the atom's place; one
    /// whose neighbours no longer fit is no longer stated.
    /// As when it is set by hand, a copied centre or double bond is
    /// checked again by [`build`](Self::build): bond a copied centre to
    /// something more, or give a copied double bond's end a third
    /// neighbour, and the build is refused.
    pub fn append(
        &mut self,
        molecule: &Molecule,
        mut atom: impl FnMut(AtomRef<'_>) -> Option<Atom>,
    ) -> AtomMap<Option<AtomId>> {
        let new: AtomMap<Option<(AtomId, Atom)>> = molecule
            .atoms()
            .map(|old| atom(old).map(|atom| (self.add_atom(atom), atom)))
            .collect();
        let id = |old: AtomId| new[old].map(|(id, _)| id);

        for bond in &molecule.bonds {
            let (Some(x), Some(y)) = (id(bond.a), id(bond.b)) else {
                continue;
            };
            self.push_bond(x, y, bond.order, bond.aromatic)
                .expect("the bond was in the molecule, so its atoms are distinct and joined once");
        }

        for centre in &molecule.stereocentres {
            let Some((at, atom)) = new[centre.centre] else {
                continue;
            };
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
            // A hydrogen that was an atom and is now the centre's count.
            let mut counted = atom.hydrogens == Some(1) && !has(Neighbour::Hydrogen);
            let neighbours = old.map(|n| match n {
                Neighbour::Atom(old) => match id(old) {
                    Some(to) => Neighbour::Atom(to),
                    None if counted && molecule.atoms[old.index()].element == Element::Hydrogen => {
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
                // Refused if the neighbours no longer fit the atom.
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
            {
                let _ = self.set_bond_stereo((x, beside_x), (y, beside_y), stereo.geometry());
            }
        }

        new.iter().map(|(_, new)| new.map(|(id, _)| id)).collect()
    }

    /// Freezes the molecule. Every id this builder handed out names the same
    /// atom in the molecule.
    ///
    /// `hydrogens` says what to do about atoms that do not state how many
    /// hydrogens they have: [`Hydrogens::Infer`] them, or leave them
    /// [`Hydrogens::AsStated`].
    ///
    /// Stated stereo is checked again against the bonds as they finally
    /// are, and refused if a bond added after it was set has made it
    /// wrong: a centre given a fifth neighbour, or a double bond's end a
    /// third.
    ///
    /// Aromatic bonds added with no order are made single or double, as
    /// the [`crate::kekule`] module describes, which fails if no
    /// arrangement fits. Then the molecule's rings are found.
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
}

/// A molecule: atoms joined by bonds. Built with a [`MoleculeBuilder`], and
/// unchangeable once built.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Molecule {
    pub(crate) atoms: Vec<Atom>,
    pub(crate) bonds: Vec<Bond>,
    pub(crate) adjacency: Vec<Vec<usize>>,
    /// Found from the bonds when the molecule is built.
    rings: Rings,
    /// Sorted by centre, each centre at most once.
    stereocentres: Vec<Tetrahedral>,
}

impl Molecule {
    /// Fills in every atom's [`Atom::hydrogens`] still `None`, from its bonds
    /// and [`Element::implicit_hydrogens`](crate::Element::implicit_hydrogens).
    ///
    /// An atom whose count is already known, zero included, is left alone. So
    /// is one that cannot be inferred, which stays `None`:
    ///
    /// - an element with no normal valences: the transition metals of
    ///   groups 3 through 11;
    /// - a charged atom. Charge changes the valence (N⁺ takes four bonds, O⁻
    ///   one) and the valence table describes neutral atoms only. SMILES
    ///   never leaves a charged atom's hydrogens to be inferred, so nothing
    ///   reads one this way yet.
    ///
    /// One departure from [`Element::implicit_hydrogens`](crate::Element::implicit_hydrogens), and so from
    /// OpenSMILES: an atom bonded to a metal whose bonds already take it past
    /// its lowest normal valence gets no hydrogens. Its bonds to the metal are
    /// lone pairs lent, not bonds of its own, as for the nitrogen of a
    /// pyridine or amine bound to copper, `C1=CC=N([Cu])C=C1` or
    /// `CN(C)(C)[Cu]`, the phosphorus of a phosphine bound to palladium, or
    /// the sulfur of a thioether bound to iron. Counting them would make it up
    /// to a higher valence with a hydrogen no one meant: an N–H with five
    /// bonds. An atom within its lowest valence is inferred as usual, so
    /// `N[Cu]` is still an NH₂ bound to copper.
    ///
    /// Only hydrogen counts change, never atoms or bonds, so every [`AtomId`]
    /// still names the same atom and the rings are the same rings. Their
    /// [`Ring::huckel`] is checked again, since it can turn on hydrogens.
    pub fn infer_hydrogens(mut self) -> Molecule {
        for i in 0..self.atoms.len() {
            let atom = self.atoms[i];
            if atom.hydrogens.is_some() || atom.charge != 0 {
                continue;
            }
            let this = self.atom(AtomId(i as u32));
            let bond_sum = this.bond_sum();
            let lowest = atom.element.normal_valences().first().copied();
            let lent_to_metal = lowest.is_some_and(|lowest| bond_sum > lowest)
                && this.neighbours().any(|other| is_metal(other.element));
            self.atoms[i].hydrogens = if lent_to_metal {
                Some(0)
            } else {
                atom.element.implicit_hydrogens(bond_sum)
            };
        }
        let mut rings = std::mem::take(&mut self.rings);
        rings.assess(&self);
        self.rings = rings;
        self
    }

    /// Whether every atom's hydrogen count is known: `Err` with those that
    /// are not if any is not.
    ///
    /// The functions that tell what a molecule is, its functional groups,
    /// π systems and reactive sites, and what mm-bio recognises, need the
    /// counts, and check them with this before they start.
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

    /// The number of atoms, not counting hydrogens held as a count on their
    /// heavy atom ([`Atom::hydrogens`]).
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    /// The atom `id` names.
    ///
    /// # Panics
    ///
    /// If `id` is out of range, which means it came from a different molecule.
    pub fn atom(&self, id: AtomId) -> AtomRef<'_> {
        assert!(
            id.index() < self.atoms.len(),
            "{id:?} is not in this molecule"
        );
        AtomRef { molecule: self, id }
    }

    /// Every atom, in the order they were added.
    pub fn atoms(&self) -> impl ExactSizeIterator<Item = AtomRef<'_>> {
        (0..self.atoms.len()).map(|i| AtomRef {
            molecule: self,
            id: AtomId(i as u32),
        })
    }

    /// Every bond, in the order they were added: [`BondId::index`] is the
    /// position here.
    pub fn bonds(&self) -> impl ExactSizeIterator<Item = BondRef<'_>> + Clone {
        (0..self.bonds.len()).map(|i| BondRef {
            molecule: self,
            id: BondId(i as u32),
        })
    }

    /// The bond `id` names.
    ///
    /// # Panics
    ///
    /// If `id` is out of range, which means it came from a different molecule.
    pub fn bond(&self, id: BondId) -> BondRef<'_> {
        assert!(
            id.index() < self.bonds.len(),
            "{id:?} is not in this molecule"
        );
        BondRef { molecule: self, id }
    }

    /// The bond joining `a` and `b`, if they are bonded.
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

    /// Every tetrahedral centre whose handedness is stated, in order of
    /// the centre's id.
    pub fn stereocentres(&self) -> &[Tetrahedral] {
        &self.stereocentres
    }

    /// Whether `x` and `y` are cis or trans across double bond `id`, for
    /// any neighbour of one end and any neighbour of the other, given
    /// either way round. `None` if the bond's geometry is not stated
    /// ([`Bond::stereo`]), or `x` and `y` are not such a pair.
    ///
    /// # Panics
    ///
    /// If `id` is out of range, which means it came from a different molecule.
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

    /// The molecular formula, hydrogens included.
    pub fn formula(&self) -> Formula {
        Formula::of(self)
    }

    /// Every ring: the relevant cycles, smallest first. See the
    /// [`rings`](crate::rings) module for which rings these are.
    pub fn rings(&self) -> &[Ring] {
        self.rings.rings.values()
    }

    /// The ring `id` names.
    ///
    /// # Panics
    ///
    /// If `id` is out of range, which means it came from a different molecule.
    pub fn ring(&self, id: RingId) -> &Ring {
        &self.rings.rings[id]
    }

    /// Every ring system, in order of their lowest atom id.
    pub fn ring_systems(&self) -> &[RingSystem] {
        self.rings.systems.values()
    }

    /// The ring system `id` names.
    ///
    /// # Panics
    ///
    /// If `id` is out of range, which means it came from a different molecule.
    pub fn ring_system(&self, id: RingSystemId) -> &RingSystem {
        &self.rings.systems[id]
    }

    /// The rings of ring system `id`, smallest first.
    ///
    /// # Panics
    ///
    /// If `id` is out of range, which means it came from a different molecule.
    pub fn rings_of(&self, id: RingSystemId) -> impl ExactSizeIterator<Item = &Ring> {
        let rings = self.ring_system(id).rings().iter();
        rings.map(|&ring| self.ring(ring))
    }

    /// The ring system bond `id` is on, or `None` if it is on no ring.
    ///
    /// # Panics
    ///
    /// If `id` is out of range, which means it came from a different molecule.
    pub fn ring_system_of(&self, id: BondId) -> Option<&RingSystem> {
        self.rings.by_bond[id].map(|system| &self.rings.systems[system])
    }
}

/// One atom of a [`Molecule`], with the molecule it belongs to.
///
/// Dereferences to the [`Atom`] itself, so `atom.element` and `atom.charge`
/// read straight through.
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

    /// The atoms bonded to this one, in the order their bonds were added.
    /// Hydrogens held as a count are not atoms, and are not among them.
    pub fn neighbours(self) -> impl ExactSizeIterator<Item = AtomRef<'m>> {
        self.bonds().map(|(_, other)| other)
    }

    /// The neighbours that are not hydrogen.
    pub fn heavy_neighbours(self) -> impl Iterator<Item = AtomRef<'m>> {
        self.neighbours()
            .filter(|to| to.element != Element::Hydrogen)
    }

    /// The bonds this atom is on, each with the atom at its other end, in
    /// the order of [`neighbours`](AtomRef::neighbours).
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

    /// How many hydrogens are on this atom, whichever way they are held:
    /// its count ([`Atom::hydrogens`]) and its neighbours that are hydrogen
    /// atoms. A count not yet known adds none.
    pub fn hydrogen_count(self) -> usize {
        let atoms = self
            .neighbours()
            .filter(|to| to.element == Element::Hydrogen)
            .count();
        usize::from(self.hydrogens.unwrap_or(0)) + atoms
    }

    /// This atom's handedness as a tetrahedral centre, where the source
    /// stated one.
    pub fn stereo(self) -> Option<&'m Tetrahedral> {
        let centres = &self.molecule.stereocentres;
        centres
            .binary_search_by_key(&self.id, |t| t.centre)
            .ok()
            .map(|i| &centres[i])
    }

    /// The number of atoms bonded to this one, not counting hydrogens held
    /// as a count.
    pub fn degree(self) -> usize {
        self.molecule.adjacency[self.id.index()].len()
    }

    /// The rings this atom is on, smallest first.
    pub fn rings(self) -> impl ExactSizeIterator<Item = &'m Ring> {
        let rings = &self.molecule.rings;
        rings.by_atom[self.id].iter().map(|&id| &rings.rings[id])
    }

    /// The ring systems this atom is in: none for an atom on no ring, one
    /// for most ring atoms, and two or more for a spiro atom, which joins
    /// them.
    pub fn ring_systems(self) -> impl ExactSizeIterator<Item = &'m RingSystem> {
        let rings = &self.molecule.rings;
        let systems = rings.systems_by_atom[self.id].iter();
        systems.map(|&id| &rings.systems[id])
    }

    pub fn is_in_ring(self) -> bool {
        !self.molecule.rings.by_atom[self.id].is_empty()
    }

    /// Whether the source called any of this atom's bonds aromatic, which is
    /// what a lowercase SMILES atom means.
    pub fn is_aromatic(self) -> bool {
        self.bonds().any(|(bond, _)| bond.is_aromatic())
    }

    /// The total order of this atom's bonds: what is compared against
    /// [`Element::normal_valences`](crate::Element::normal_valences) to infer
    /// its hydrogens.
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

/// Two handles are equal when they name the same atom of the same molecule
/// (the same molecule in memory, not merely an equal one).
impl PartialEq for AtomRef<'_> {
    fn eq(&self, other: &Self) -> bool {
        std::ptr::eq(self.molecule, other.molecule) && self.id == other.id
    }
}

impl Eq for AtomRef<'_> {}

/// One bond of a [`Molecule`], with the molecule it belongs to.
///
/// Dereferences to the [`Bond`] itself, so `bond.order()` and
/// `bond.atoms()` read straight through.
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

    /// The atoms at the two ends, in the order the bond was added: those
    /// of [`Bond::atoms`], as handles.
    pub fn ends(self) -> (AtomRef<'m>, AtomRef<'m>) {
        let (a, b) = self.atoms();
        (self.molecule.atom(a), self.molecule.atom(b))
    }

    /// The ring system this bond is on, or `None` if it is on no ring.
    pub fn ring_system(self) -> Option<&'m RingSystem> {
        self.molecule.ring_system_of(self.id)
    }

    pub fn is_in_ring(self) -> bool {
        self.ring_system().is_some()
    }

    /// Whether `x` and `y` are cis or trans across this double bond: see
    /// [`Molecule::geometry`].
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

/// Two handles are equal when they name the same bond of the same molecule
/// (the same molecule in memory, not merely an equal one).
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

    /// Acetic acid, CH3-C(=O)-OH, as the heavy-atom skeleton.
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
    fn neighbours_see_the_other_end() {
        let (mol, [methyl, carboxyl, carbonyl_o, _]) = acetic_acid();
        let mut seen: Vec<_> = mol
            .atom(carboxyl)
            .bonds()
            .map(|(bond, atom)| (atom.element, bond.order()))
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
        assert_eq!(o.element, Element::Oxygen);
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
        // Methanethiol CS, DMSO CS(=O)C and dimethyl sulfone CS(=O)(=O)C.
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
        // `[C]` in SMILES: a carbon known to carry no hydrogens.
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
        let ammonium = b.add_atom(Atom {
            charge: 1,
            ..Atom::new(Element::Nitrogen)
        });
        let mol = b.build(Hydrogens::Infer).unwrap();
        assert_eq!(mol.atom(iron).hydrogens, None);
        assert_eq!(mol.atom(ammonium).hydrogens, None);
    }

    /// Atom 0's inferred hydrogens in a molecule built from `atoms` (all
    /// neutral, hydrogens unknown) and single, double or triple `bonds`
    /// between them by index.
    fn inferred(atoms: &[Element], bonds: &[(usize, usize, BondOrder)]) -> Option<u8> {
        let mut b = MoleculeBuilder::new();
        let ids: Vec<_> = atoms.iter().map(|&e| b.add_atom(e)).collect();
        for &(x, y, order) in bonds {
            b.add_bond(ids[x], ids[y], order).unwrap();
        }
        b.build(Hydrogens::Infer).unwrap().atom(ids[0]).hydrogens
    }

    #[test]
    fn infer_hydrogens_takes_bonds_past_the_lowest_valence_to_a_metal_as_lent() {
        use BondOrder::*;
        use Element::*;
        // Trimethylamine on copper, trimethylphosphine on palladium, and
        // dimethyl sulfide on iron: no hydrogen to make up a higher valence.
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
        // Bridging two metals.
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
        // An amido and a hydroxo ligand, as OpenSMILES reads `N[Cu]`, `O[Cu]`.
        assert_eq!(inferred(&[Nitrogen, Copper], &[(0, 1, Single)]), Some(2));
        assert_eq!(inferred(&[Oxygen, Copper], &[(0, 1, Single)]), Some(1));
        assert_eq!(
            inferred(
                &[Nitrogen, Carbon, Copper],
                &[(0, 1, Single), (0, 2, Single)]
            ),
            Some(1)
        );
        // Organometallic carbons: methyl on magnesium, on zinc.
        assert_eq!(inferred(&[Carbon, Magnesium], &[(0, 1, Single)]), Some(3));
        assert_eq!(inferred(&[Carbon, Zinc], &[(0, 1, Single)]), Some(3));
    }

    #[test]
    fn infer_hydrogens_still_reaches_higher_valences_without_metals() {
        use BondOrder::*;
        use Element::*;
        // Methylphosphinic acid, CP(=O)O: P–H to make up 5.
        let phosphinic = inferred(
            &[Phosphorus, Carbon, Oxygen, Oxygen],
            &[(0, 1, Single), (0, 2, Double), (0, 3, Single)],
        );
        assert_eq!(phosphinic, Some(1));
        // A nitrogen with four single bonds to carbon and no charge, as
        // OpenSMILES reads it.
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

    /// A carbon bonded to F, Cl and Br, with one hydrogen held as a count.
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
        // Set again, it is replaced: the same centre seen from the hydrogen.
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

        // Br is across from Cl, so cis to F; and the ends may be swapped.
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
            Err(StereoError::NotADoubleBond(cl, c1))
        );
        assert_eq!(
            b.set_bond_stereo((c1, c2), (c2, f), Geometry::Cis),
            Err(StereoError::NotASubstituent(c2, c1))
        );
        assert_eq!(
            b.set_bond_stereo((c1, f), (c2, f), Geometry::Cis),
            Err(StereoError::NotASubstituent(f, c1))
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

        // Inference leaves a charged atom unknown: an acetate's oxygen
        // given its charge but not its count.
        let mut b = MoleculeBuilder::new();
        let carbon = b.add_atom(Element::Carbon);
        let oxygen = b.add_atom(Atom {
            charge: -1,
            ..Atom::new(Element::Oxygen)
        });
        b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
        let unknown = b.build(Hydrogens::Infer).unwrap().check_hydrogens();
        assert_eq!(
            unknown.as_ref().map_err(UnknownHydrogens::atoms),
            Err(&[oxygen][..])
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
    fn a_centre_states_its_hydrogen_count() {
        // A carbon bonded to F and Cl, its hydrogens not stated: inferred,
        // it would have two.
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

        // Set with one hydrogen and a lone pair, it has the one.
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
        // Inferring later cannot change it either.
        let stated = b.build(Hydrogens::AsStated).unwrap();
        assert_eq!(stated.atom(c).hydrogens, Some(1));
        assert_eq!(stated.infer_hydrogens(), mol);

        // Set with no hydrogen, it has none.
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
        // 1-chloro-2-fluoropropene, with the methyl added first so that it
        // is the lowest neighbour of its carbon.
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
    fn a_copied_centre_keeps_its_hand_when_its_hydrogen_atom_becomes_a_count() {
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

        // Leave the hydrogen out and count it on the carbon.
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

        // Left out and not counted, the centre has nothing to tell it by.
        let mut b = MoleculeBuilder::new();
        let map = b.append(&explicit, |atom| (atom.id() != hydrogen).then_some(*atom));
        let short = b.build(Hydrogens::AsStated).unwrap();
        assert!(short.atom(map[centre].unwrap()).stereo().is_none());
    }
}
