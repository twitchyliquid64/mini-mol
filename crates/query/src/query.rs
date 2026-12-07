//! The query graph: [`Query`], its atom and bond expressions, and
//! [`QueryBuilder`], which makes a query.

use std::sync::Arc;

use mm_core::{Element, Geometry, Hybridisation, Winding};
use thiserror::Error;

/// The identifier of one atom of a [`Query`].
///
/// Only the query that made the id can use it. The ids of a query are
/// numbered from 0 in the order in which the atoms were added.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct QueryAtomId(pub(crate) u32);

impl QueryAtomId {
    /// Returns the position of the atom in the order in which the atoms were
    /// added, from 0.
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

impl std::fmt::Display for QueryAtomId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}

/// The identifier of one bond of a [`Query`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct QueryBondId(pub(crate) u32);

impl QueryBondId {
    /// Returns the position of the bond in the order in which the bonds were
    /// added, from 0.
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// A logical expression over primitive tests `P`.
///
/// An `And` with no operands is true, and an `Or` with no operands is
/// false. The SMARTS operators `!`, `&`, `,` and `;` become this tree. The
/// tree has no operator precedence of its own.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Expr<P> {
    Primitive(P),
    Not(Box<Expr<P>>),
    And(Vec<Expr<P>>),
    Or(Vec<Expr<P>>),
}

impl<P> Expr<P> {
    /// Returns the negation of this expression.
    pub fn negated(self) -> Expr<P> {
        Expr::Not(Box::new(self))
    }

    /// Returns whether the expression is true when `test` gives the value
    /// of each primitive. The operands of `And` and `Or` are evaluated in
    /// order, and the evaluation stops when the result is known.
    pub fn evaluate(&self, test: &mut impl FnMut(&P) -> bool) -> bool {
        match self {
            Expr::Primitive(p) => test(p),
            Expr::Not(inner) => !inner.evaluate(test),
            Expr::And(items) => items.iter().all(|item| item.evaluate(test)),
            Expr::Or(items) => items.iter().any(|item| item.evaluate(test)),
        }
    }

    /// Returns the primitives that must all be true for the expression to
    /// be true because they are operands of the top-level `And`, or the
    /// expression itself.
    pub fn conjuncts(&self) -> impl Iterator<Item = &P> {
        let items = match self {
            Expr::And(items) => items.as_slice(),
            other => std::slice::from_ref(other),
        };
        items.iter().filter_map(|item| match item {
            Expr::Primitive(p) => Some(p),
            _ => None,
        })
    }
}

impl<P> From<P> for Expr<P> {
    fn from(primitive: P) -> Expr<P> {
        Expr::Primitive(primitive)
    }
}

/// A test on one atom of the target molecule.
///
/// Each primitive has a SMARTS form, given in brackets. The counts include
/// hydrogen atoms of the target as well as implicit hydrogens, as Daylight
/// defines them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum AtomPrimitive {
    /// Every atom (`*`).
    Any,
    /// The element (`#6`, `C`, `c`, `Cl`).
    Element(Element),
    /// An atom in an aromatic ring (`a`). The target perceives aromaticity
    /// by Hückel's rule. See [`Target`](crate::Target).
    Aromatic,
    /// An atom that is not in an aromatic ring (`A`).
    Aliphatic,
    /// The implicit hydrogens plus the hydrogen atoms bonded to the atom
    /// (`H<n>`).
    TotalHydrogens(u8),
    /// The implicit hydrogens only (`h<n>`).
    ImplicitHydrogens(u8),
    /// The number of bonded atoms, which includes hydrogen atoms (`D<n>`).
    Degree(u8),
    /// The number of bonded atoms plus the implicit hydrogens (`X<n>`).
    Connectivity(u8),
    /// The bond order sum plus the implicit hydrogens (`v<n>`). An aromatic
    /// bond counts with its order in the Kekulé form.
    Valence(u8),
    /// The formal charge (`+`, `-2`).
    Charge(i8),
    /// The mass number (`13C`). An atom with no isotope set does not match.
    Isotope(u16),
    /// An atom in at least one ring (`R`, `r` or `x` with no number).
    InRing,
    /// The number of rings that contain the atom (`R<n>`). The rings are the
    /// relevant cycles ([`Molecule::rings`](mm_core::Molecule::rings)). For
    /// most molecules these are the rings of the SSSR. In a cage the two
    /// differ: each atom of cubane is in 3 relevant cycles.
    RingCount(u8),
    /// The size of the smallest ring that contains the atom (`r<n>`).
    SmallestRing(u32),
    /// The number of ring bonds of the atom (`x<n>`).
    RingBonds(u8),
    /// The hybridisation (`^<n>`: 0 for s, 1 for sp, 2 for sp², 3 for sp³).
    Hybridisation(Hybridisation),
    /// The first atom of the query maps to this atom in at least one match
    /// (`$(...)`). Stereo is not checked in the inner query.
    Recursive(Arc<Query>),
}

/// A test on one bond of the target molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BondPrimitive {
    /// A single bond that is not aromatic (`-`).
    Single,
    /// A double bond that is not aromatic (`=`).
    Double,
    /// A triple bond (`#`).
    Triple,
    /// An aromatic bond (`:`).
    Aromatic,
    /// A bond in a ring (`@`).
    Ring,
    /// Every bond (`~`).
    Any,
}

impl BondPrimitive {
    /// Returns the expression of a bond that SMARTS writes with no symbol: a
    /// single bond or an aromatic bond.
    pub fn unwritten() -> Expr<BondPrimitive> {
        Expr::Or(vec![BondPrimitive::Single.into(), BondPrimitive::Aromatic.into()])
    }
}

/// One of the four neighbours of a tetrahedral centre of a query.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum QueryNeighbour {
    /// An atom of the query bonded to the centre.
    Atom(QueryAtomId),
    /// The neighbour of the target centre that no query atom maps to: an
    /// implicit hydrogen, a hydrogen atom, a lone pair or another atom.
    /// `[C@H]` writes this neighbour as its hydrogen.
    Other,
}

/// The chirality of a tetrahedral centre of a query.
///
/// Viewed from the first neighbour towards the centre, the other three
/// neighbours run in the direction of the winding, as in
/// [`Tetrahedral`](mm_core::Tetrahedral).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct QueryCentre {
    pub(crate) centre: QueryAtomId,
    pub(crate) neighbours: [QueryNeighbour; 4],
    pub(crate) winding: Winding,
}

impl QueryCentre {
    pub const fn centre(&self) -> QueryAtomId {
        self.centre
    }

    pub const fn neighbours(&self) -> [QueryNeighbour; 4] {
        self.neighbours
    }

    pub const fn winding(&self) -> Winding {
        self.winding
    }
}

/// The cis/trans configuration of a double bond of a query.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct QueryDoubleBond {
    pub(crate) bond: QueryBondId,
    pub(crate) references: (QueryAtomId, QueryAtomId),
    pub(crate) geometry: Geometry,
}

impl QueryDoubleBond {
    pub const fn bond(&self) -> QueryBondId {
        self.bond
    }

    /// Returns a neighbour of each end of the bond, in the order of the
    /// ends of the bond ([`Query::bond_atoms`]).
    pub const fn references(&self) -> (QueryAtomId, QueryAtomId) {
        self.references
    }

    /// Returns whether the two [`references`](Self::references) are cis or
    /// trans.
    pub const fn geometry(&self) -> Geometry {
        self.geometry
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct QueryAtom {
    pub(crate) expr: Expr<AtomPrimitive>,
    pub(crate) class: Option<u32>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct QueryBond {
    pub(crate) atoms: (QueryAtomId, QueryAtomId),
    pub(crate) expr: Expr<BondPrimitive>,
}

/// A pattern to find in molecules: a graph of atoms and bonds, each with an
/// expression that a target atom or bond must satisfy.
///
/// [`QueryBuilder`] makes a query. `mm_parse::smarts` reads one from
/// SMARTS, and [`Query::from_molecule`] makes one from a molecule. A query
/// never changes after it is built.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Query {
    pub(crate) atoms: Vec<QueryAtom>,
    pub(crate) bonds: Vec<QueryBond>,
    /// For each atom, its bonded atoms and the bonds to them.
    pub(crate) neighbours: Vec<Vec<(QueryAtomId, QueryBondId)>>,
    pub(crate) centres: Vec<QueryCentre>,
    pub(crate) double_bonds: Vec<QueryDoubleBond>,
}

impl Query {
    /// Returns the number of atoms.
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    /// Returns whether the query has no atoms. An empty query has no
    /// matches.
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    /// Returns the ids of the atoms, in order.
    pub fn atoms(&self) -> impl ExactSizeIterator<Item = QueryAtomId> + use<> {
        (0..self.atoms.len() as u32).map(QueryAtomId)
    }

    /// Returns the ids of the bonds, in order.
    pub fn bonds(&self) -> impl ExactSizeIterator<Item = QueryBondId> + use<> {
        (0..self.bonds.len() as u32).map(QueryBondId)
    }

    /// Returns the expression of atom `id`.
    ///
    /// # Panics
    ///
    /// Panics if `id` is not an atom of this query. The other methods that
    /// take an id panic in the same way.
    pub fn atom_expr(&self, id: QueryAtomId) -> &Expr<AtomPrimitive> {
        &self.atoms[id.index()].expr
    }

    /// Returns the atom class of atom `id`, as in the SMARTS `[C:1]`. The
    /// class has no effect on matching.
    pub fn atom_class(&self, id: QueryAtomId) -> Option<u32> {
        self.atoms[id.index()].class
    }

    /// Returns the two atoms of bond `id`, in the order in which the bond
    /// was added.
    pub fn bond_atoms(&self, id: QueryBondId) -> (QueryAtomId, QueryAtomId) {
        self.bonds[id.index()].atoms
    }

    /// Returns the expression of bond `id`.
    pub fn bond_expr(&self, id: QueryBondId) -> &Expr<BondPrimitive> {
        &self.bonds[id.index()].expr
    }

    /// Returns the atoms bonded to atom `id`, each with the bond to it.
    pub fn neighbours(
        &self,
        id: QueryAtomId,
    ) -> impl ExactSizeIterator<Item = (QueryAtomId, QueryBondId)> + '_ {
        self.neighbours[id.index()].iter().copied()
    }

    /// Returns the tetrahedral centres that the query specifies.
    pub fn centres(&self) -> &[QueryCentre] {
        &self.centres
    }

    /// Returns the double bond configurations that the query specifies.
    pub fn double_bonds(&self) -> &[QueryDoubleBond] {
        &self.double_bonds
    }

    pub(crate) fn bond_between(&self, a: QueryAtomId, b: QueryAtomId) -> Option<QueryBondId> {
        self.neighbours[a.index()]
            .iter()
            .find(|&&(to, _)| to == b)
            .map(|&(_, bond)| bond)
    }
}

/// The reason that [`QueryBuilder`] refused a bond or a stereo
/// configuration.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum QueryError {
    #[error("atom {0} is not an atom of this query")]
    UnknownAtom(QueryAtomId),
    #[error("atom {0} cannot bond to itself")]
    SelfBond(QueryAtomId),
    #[error("atoms {0} and {1} are already bonded")]
    DuplicateBond(QueryAtomId, QueryAtomId),
    #[error(
        "the neighbours of centre {0} must be four distinct neighbours of it, \
         with at most one that is not an atom of the query"
    )]
    InvalidCentre(QueryAtomId),
    #[error("atom {0} already has a chirality")]
    DuplicateCentre(QueryAtomId),
    #[error(
        "a double bond configuration needs a bond and a neighbour of each of its two ends, \
         other than the other end"
    )]
    InvalidDoubleBond,
    #[error("the bond already has a configuration")]
    DuplicateDoubleBond,
}

/// Makes a [`Query`] one atom and one bond at a time.
///
/// ```
/// use mm_core::Element;
/// use mm_query::{AtomPrimitive, BondPrimitive, QueryBuilder};
///
/// // A carbonyl: a carbon with a double bond to an oxygen.
/// let mut b = QueryBuilder::new();
/// let c = b.add_atom(AtomPrimitive::Element(Element::Carbon));
/// let o = b.add_atom(AtomPrimitive::Element(Element::Oxygen));
/// b.add_bond(c, o, BondPrimitive::Double)?;
/// let carbonyl = b.build();
/// assert_eq!(carbonyl.len(), 2);
/// # Ok::<(), mm_query::QueryError>(())
/// ```
#[derive(Debug, Clone, Default)]
pub struct QueryBuilder {
    query: Query,
}

impl QueryBuilder {
    pub fn new() -> QueryBuilder {
        QueryBuilder::default()
    }

    /// Adds an atom with the expression `expr` and returns its id.
    pub fn add_atom(&mut self, expr: impl Into<Expr<AtomPrimitive>>) -> QueryAtomId {
        let id = QueryAtomId(
            u32::try_from(self.query.atoms.len()).expect("more than u32::MAX query atoms"),
        );
        self.query.atoms.push(QueryAtom {
            expr: expr.into(),
            class: None,
        });
        self.query.neighbours.push(Vec::new());
        id
    }

    /// Sets the atom class of atom `id`.
    ///
    /// # Errors
    ///
    /// Returns [`QueryError::UnknownAtom`] if `id` is not an atom of this
    /// query.
    pub fn set_class(&mut self, id: QueryAtomId, class: u32) -> Result<(), QueryError> {
        self.check(id)?;
        self.query.atoms[id.index()].class = Some(class);
        Ok(())
    }

    /// Adds a bond between `a` and `b` with the expression `expr`, and
    /// returns its id.
    ///
    /// # Errors
    ///
    /// Returns an error if an atom is not an atom of this query, if `a` and
    /// `b` are the same atom, or if they are already bonded.
    pub fn add_bond(
        &mut self,
        a: QueryAtomId,
        b: QueryAtomId,
        expr: impl Into<Expr<BondPrimitive>>,
    ) -> Result<QueryBondId, QueryError> {
        self.check(a)?;
        self.check(b)?;
        if a == b {
            return Err(QueryError::SelfBond(a));
        }
        if self.query.bond_between(a, b).is_some() {
            return Err(QueryError::DuplicateBond(a, b));
        }
        let id = QueryBondId(
            u32::try_from(self.query.bonds.len()).expect("more than u32::MAX query bonds"),
        );
        self.query.bonds.push(QueryBond {
            atoms: (a, b),
            expr: expr.into(),
        });
        self.query.neighbours[a.index()].push((b, id));
        self.query.neighbours[b.index()].push((a, id));
        Ok(id)
    }

    /// Specifies the chirality of `centre`: viewed from the first of
    /// `neighbours`, the other three run in the direction of `winding`.
    ///
    /// The neighbours are atoms bonded to `centre`, and at most one
    /// [`QueryNeighbour::Other`].
    ///
    /// # Errors
    ///
    /// Returns an error if `centre` is not an atom of this query, if the
    /// neighbours are not as described above, or if `centre` already has a
    /// chirality.
    pub fn set_chirality(
        &mut self,
        centre: QueryAtomId,
        neighbours: [QueryNeighbour; 4],
        winding: Winding,
    ) -> Result<(), QueryError> {
        self.check(centre)?;
        let atoms: Vec<QueryAtomId> = neighbours
            .iter()
            .filter_map(|n| match n {
                QueryNeighbour::Atom(id) => Some(*id),
                QueryNeighbour::Other => None,
            })
            .collect();
        let distinct = atoms
            .iter()
            .enumerate()
            .all(|(i, a)| !atoms[..i].contains(a));
        let bonded = atoms
            .iter()
            .all(|&a| self.query.bond_between(centre, a).is_some());
        if atoms.len() < 3 || !distinct || !bonded {
            return Err(QueryError::InvalidCentre(centre));
        }
        if self.query.centres.iter().any(|c| c.centre == centre) {
            return Err(QueryError::DuplicateCentre(centre));
        }
        self.query.centres.push(QueryCentre {
            centre,
            neighbours,
            winding,
        });
        Ok(())
    }

    /// Specifies that `beside_a` and `beside_b` are on the sides of the
    /// double bond between `a` and `b` that `geometry` gives.
    /// `beside_a` is bonded to `a` and `beside_b` is bonded to `b`.
    ///
    /// The query bond does not have to test for a double bond. The
    /// configuration applies to the target bond that it maps to.
    ///
    /// # Errors
    ///
    /// Returns [`QueryError::InvalidDoubleBond`] if one of the three bonds
    /// is missing, and [`QueryError::DuplicateDoubleBond`] if the bond
    /// already has a configuration.
    pub fn set_double_bond(
        &mut self,
        (a, beside_a): (QueryAtomId, QueryAtomId),
        (b, beside_b): (QueryAtomId, QueryAtomId),
        geometry: Geometry,
    ) -> Result<(), QueryError> {
        for id in [a, beside_a, b, beside_b] {
            self.check(id)?;
        }
        let q = &self.query;
        let (Some(bond), Some(_), Some(_)) = (
            q.bond_between(a, b),
            q.bond_between(a, beside_a).filter(|_| beside_a != b),
            q.bond_between(b, beside_b).filter(|_| beside_b != a),
        ) else {
            return Err(QueryError::InvalidDoubleBond);
        };
        if q.double_bonds.iter().any(|d| d.bond == bond) {
            return Err(QueryError::DuplicateDoubleBond);
        }
        // Store the references in the order of the ends of the bond.
        let references = if q.bonds[bond.index()].atoms.0 == a {
            (beside_a, beside_b)
        } else {
            (beside_b, beside_a)
        };
        self.query.double_bonds.push(QueryDoubleBond {
            bond,
            references,
            geometry,
        });
        Ok(())
    }

    /// Returns the query.
    pub fn build(self) -> Query {
        self.query
    }

    fn check(&self, id: QueryAtomId) -> Result<(), QueryError> {
        (id.index() < self.query.atoms.len())
            .then_some(())
            .ok_or(QueryError::UnknownAtom(id))
    }
}
