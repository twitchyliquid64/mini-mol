//! Transforms: rules that make products from reactant molecules. See
//! [`Transform`].
//!
//! A transform is written as a reaction SMARTS. The reactant templates
//! are patterns to find in the input molecules. The product templates
//! state the result. An atom with a class (`[C:1]`) on both sides is a
//! *mapped* atom: the transform keeps it and changes it as the product
//! template states. The rules are those of RDKit:
//!
//! - A reactant template atom whose class is not on a product template
//!   atom is removed.
//! - A product template atom whose class is not on a reactant template
//!   atom is a new atom. It must state one element, or be written as a
//!   wildcard (`*`, `[1*]` or `[#0]`). A wildcard in a product template
//!   makes a wildcard atom, with the isotope label that the template
//!   states: `[C:1]Br>>[C:1][1*]` replaces a bromine with the attachment
//!   point `[1*]`.
//! - A mapped atom keeps each property that the product template does not
//!   state. `[N+:1]>>[N:1]` does not change the charge, and `[N+:1]>>[N+0:1]`
//!   removes it.
//! - A bond between two mapped atoms that the reactant template has and the
//!   product template does not have is removed. A bond that the product
//!   template has and the molecule does not have is added.
//! - Atoms that no template matches are not changed. They stay bonded to
//!   their neighbours.
//! - The products are the connected components of the result that have a
//!   product template atom. The other components are discarded.
//!
//! # Hydrogen counts
//!
//! A product template atom that states a hydrogen count gets that count.
//! For any other atom, if the transform changes its bonds, its charge or
//! its element, the count is inferred again from the new bonds
//! ([`Hydrogens::Infer`]). An atom that the transform does not change
//! keeps its count.
//!
//! # Aromatic rings
//!
//! If the transform changes an atom of an aromatic ring system, the
//! aromatic bonds of that system get a new Kekulé form. The stored form
//! can have its double bonds in the wrong positions for the changed atom,
//! for example if an exocyclic double bond becomes single. A bond to which
//! the product template gives an order, or which it makes aliphatic, keeps
//! that order.
//!
//! # Stereo
//!
//! The chirality of a mapped atom follows the two templates:
//!
//! | Reactant template | Product template | Result |
//! |---|---|---|
//! | no chirality | no chirality | kept |
//! | chirality | the same chirality | kept |
//! | chirality | the opposite chirality | inverted |
//! | chirality | no chirality | removed |
//! | no chirality | chirality | set as the product template states |
//!
//! A kept or inverted centre can have one neighbour replaced. The new
//! neighbour takes the position of the old one. If more than one
//! neighbour is replaced, the centre loses its chirality. A product atom
//! with three neighbours and no hydrogen keeps its chirality only if it is
//! an element of group 15 or 16, which has a lone pair as its fourth
//! neighbour. For example, the carbon of a new double bond loses its
//! chirality.
//!
//! The same table applies to the geometry of a double bond, except that a
//! geometry in the product template is always set as stated.
//!
//! The chirality in a reactant template is not a condition of the match.
//!
//! [`Transform::with_centre_change`] states the inversion or the loss of
//! the chirality of a mapped atom without a chirality in the templates.
//! [`Transform::with_trans_bond`] makes a new double bond trans if it has
//! one hydrogen at each end. [`Transform::with_ring_closure`] limits the size
//! of the ring that a new bond closes.

use std::collections::HashSet;

use mm_algo::components;
use mm_core::{
    AromaticOrder, Atom, AtomId, AtomKind, AtomMap, BondEdit, BondMap, BondOrder, BondRef,
    CheckedMolecule, Element, Geometry, Hydrogens, Molecule, MoleculeBuilder, Neighbour,
    RingSystemId, Winding,
};
use mm_parse::smarts::{self, ReactionSmarts};
use mm_query::{
    AtomPrimitive, BondPrimitive, Expr, Match, MatchOptions, Query, QueryAtomId, QueryNeighbour,
    Stereo, Target, Uniqueness,
};
use thiserror::Error;

use crate::search::{classes, duplicate};
use crate::{MapNumber, Reaction, Role, Species};

/// The reason that a [`Transform`] could not be made.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum TransformError {
    #[error("two {0} template atoms have the class {1}")]
    DuplicateClass(Role, MapNumber),
    /// A new atom needs one element, or it must be written as a wildcard
    /// (`*` or `[#0]`). `[C,N]` and `[!C]` state neither.
    #[error(
        "atom {atom} of product template {template} is a new atom and states neither one element nor a wildcard"
    )]
    NoElement { template: usize, atom: usize },
    /// A new bond needs one order. `~` and `-,=` do not state one.
    #[error("a bond of product template {template} is a new bond and does not state one order")]
    NoOrder { template: usize },
    /// A [`CentreChange`], [`Transform::with_trans_bond`] and
    /// [`Transform::with_ring_closure`] need an atom that is in a reactant
    /// template and in a product template.
    #[error("no atom with the class {0} is in a reactant template and in a product template")]
    NoMappedAtom(u32),
}

/// What a transform does to the chirality of a mapped atom. Use it for a
/// centre that the templates cannot state, because the number of its
/// neighbours differs between the molecules that the transform runs on.
/// See [`Transform::with_centre_change`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CentreChange {
    /// The centre gets the opposite chirality: the new neighbour bonds to
    /// the side opposite the neighbour that leaves, as in an SN2
    /// substitution.
    Inverted,
    /// The centre loses its chirality, as in a substitution through a
    /// planar carbocation.
    Removed,
}

/// The reason that a reaction SMARTS did not give a [`Transform`].
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum TransformParseError {
    #[error(transparent)]
    Smarts(#[from] smarts::Error),
    #[error(transparent)]
    Transform(#[from] TransformError),
}

/// The reason that a [`Transform`] could not run on the given molecules.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum RunError {
    #[error("the transform has {expected} reactant templates, but {found} molecules were given")]
    WrongReactantCount { expected: usize, found: usize },
}

/// Where a product atom comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Origin {
    /// The atom that this atom of this reactant template matches.
    Mapped { template: usize, atom: QueryAtomId },
    /// A new atom of this kind: an element, or a wildcard.
    New(AtomKind),
}

/// What a product template atom states. `None` means not stated.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
struct Stated {
    element: Option<Element>,
    /// `true` if the atom is written as a wildcard: `*` or `#0`. This has
    /// an effect only on a new atom, which is then a wildcard atom. A
    /// mapped atom keeps its element, as in RDKit.
    wildcard: bool,
    aromatic: bool,
    aliphatic: bool,
    charge: Option<i8>,
    hydrogens: Option<u8>,
    isotope: Option<u16>,
}

impl Stated {
    /// Reads the primitives that `expr` requires: `expr` itself, or the
    /// operands of its conjunctions. A primitive under a negation or a
    /// disjunction states nothing.
    fn of(expr: &Expr<AtomPrimitive>) -> Stated {
        let mut stated = Stated::default();
        let mut stack = vec![expr];
        while let Some(expr) = stack.pop() {
            match expr {
                Expr::And(operands) => stack.extend(operands),
                Expr::Primitive(AtomPrimitive::Element(element)) => stated.element = Some(*element),
                Expr::Primitive(AtomPrimitive::Any | AtomPrimitive::Wildcard) => {
                    stated.wildcard = true;
                }
                Expr::Primitive(AtomPrimitive::Aromatic) => stated.aromatic = true,
                Expr::Primitive(AtomPrimitive::Aliphatic) => stated.aliphatic = true,
                Expr::Primitive(AtomPrimitive::Charge(charge)) => stated.charge = Some(*charge),
                Expr::Primitive(AtomPrimitive::TotalHydrogens(count)) => {
                    stated.hydrogens = Some(*count);
                }
                Expr::Primitive(AtomPrimitive::Isotope(isotope)) => stated.isotope = Some(*isotope),
                _ => {}
            }
        }
        stated
    }
}

/// One atom of the product templates.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct ProductAtom {
    origin: Origin,
    stated: Stated,
}

/// What a product template states about a bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BondRule {
    Order(BondOrder),
    Aromatic,
    /// No bond symbol: a single bond, or an aromatic bond between two
    /// aromatic atoms. An aromatic bond of the molecule does not change,
    /// unless the product template states that one of its atoms is
    /// aliphatic.
    Unwritten,
    /// An expression with no single order, on a bond that the reactant
    /// template also has. The bond does not change.
    Keep,
}

impl BondRule {
    fn of(expr: &Expr<BondPrimitive>) -> BondRule {
        match expr {
            Expr::Primitive(BondPrimitive::Single) => BondRule::Order(BondOrder::Single),
            Expr::Primitive(BondPrimitive::Double) => BondRule::Order(BondOrder::Double),
            Expr::Primitive(BondPrimitive::Triple) => BondRule::Order(BondOrder::Triple),
            Expr::Primitive(BondPrimitive::Aromatic) => BondRule::Aromatic,
            other if *other == BondPrimitive::unwritten() => BondRule::Unwritten,
            _ => BondRule::Keep,
        }
    }
}

/// What the templates state about the chirality of a product atom.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CentreRule {
    /// The centre keeps its chirality, or gets the opposite chirality.
    Carry {
        invert: bool,
    },
    Remove,
    /// The chirality of the product template: the product atom of each
    /// neighbour, or `None` for the neighbour that the template does not
    /// have, and the winding.
    Set([Option<usize>; 4], Winding),
}

/// What the templates state about the geometry of the double bond between
/// two product atoms.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DoubleBondRule {
    Remove,
    /// The product atoms beside the first and the second atom of the bond,
    /// and their geometry.
    Set((usize, usize), Geometry),
}

/// A rule that makes products from reactant molecules.
///
/// See the [module documentation](self) for the rules. A transform is
/// checked when it is made, so [`run`](Self::run) cannot fail because of
/// the transform.
///
/// ```
/// use mm_parse::smiles;
/// use mm_rxn::Transform;
///
/// let amide = Transform::parse("[C:1](=[O:2])[OH].[NX3;H2:3]>>[C:1](=[O:2])[N:3]")?;
/// let acid = smiles::molecule("CC(=O)O")?;
/// let amine = smiles::molecule("NCC")?;
/// let outcomes: Vec<_> = amide.run(&[&acid, &amine])?.collect();
/// assert_eq!(outcomes.len(), 1);
/// assert_eq!(outcomes[0].reaction().products()[0].canonical_smiles(), "CCNC(C)=O");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Transform {
    reactants: Vec<Query>,
    products: Vec<Query>,
    atoms: Vec<ProductAtom>,
    /// Each bond of the product templates: its two product atoms and its
    /// rule.
    bonds: Vec<(usize, usize, BondRule)>,
    /// For each reactant template and each of its atoms: the product atom
    /// that it becomes, or `None` if the transform removes it.
    fates: Vec<Vec<Option<usize>>>,
    /// The reactant template bonds that the transform removes: the
    /// template, and the two atoms of the bond. Both atoms are mapped.
    broken: Vec<(usize, QueryAtomId, QueryAtomId)>,
    centres: Vec<(usize, CentreRule)>,
    double_bonds: Vec<((usize, usize), DoubleBondRule)>,
    /// The product atoms of each double bond that
    /// [`Transform::with_trans_bond`] makes trans.
    trans: Vec<(usize, usize)>,
    /// The product atoms of each bond of [`Transform::with_ring_closure`],
    /// and the permitted sizes of its ring.
    closures: Vec<((usize, usize), Vec<usize>)>,
}

impl Transform {
    /// Makes a transform from the reactant templates and the product
    /// templates.
    ///
    /// # Errors
    ///
    /// Returns a [`TransformError`] if a class occurs two times on one
    /// side, if a new atom does not state one element, or if a new bond
    /// does not state one order.
    pub fn new(reactants: Vec<Query>, products: Vec<Query>) -> Result<Transform, TransformError> {
        if let Some(class) = duplicate(&classes(&reactants)) {
            return Err(TransformError::DuplicateClass(Role::Reactant, class));
        }
        if let Some(class) = duplicate(&classes(&products)) {
            return Err(TransformError::DuplicateClass(Role::Product, class));
        }
        let class_of =
            |query: &Query, atom: QueryAtomId| query.atom_class(atom).and_then(MapNumber::new);
        // The reactant template atom of each class.
        let mapped = |class: MapNumber| {
            reactants.iter().enumerate().find_map(|(template, query)| {
                query
                    .atoms()
                    .find(|&atom| class_of(query, atom) == Some(class))
                    .map(|atom| Origin::Mapped { template, atom })
            })
        };

        // The product atoms, numbered through all product templates.
        let offsets: Vec<usize> = products
            .iter()
            .scan(0, |next, query| {
                let offset = *next;
                *next += query.len();
                Some(offset)
            })
            .collect();
        let atoms = products
            .iter()
            .enumerate()
            .flat_map(|(template, query)| query.atoms().map(move |atom| (template, query, atom)))
            .map(|(template, query, atom)| {
                let stated = Stated::of(query.atom_expr(atom));
                let origin = match class_of(query, atom).and_then(mapped) {
                    Some(origin) => origin,
                    None => Origin::New(
                        stated
                            .element
                            .map(AtomKind::Element)
                            .or(stated.wildcard.then_some(AtomKind::Wildcard))
                            .ok_or(TransformError::NoElement {
                                template,
                                atom: atom.index(),
                            })?,
                    ),
                };
                Ok(ProductAtom { origin, stated })
            })
            .collect::<Result<Vec<ProductAtom>, TransformError>>()?;

        let fates: Vec<Vec<Option<usize>>> = reactants
            .iter()
            .enumerate()
            .map(|(template, query)| {
                query
                    .atoms()
                    .map(|atom| {
                        let origin = Origin::Mapped { template, atom };
                        atoms.iter().position(|product| product.origin == origin)
                    })
                    .collect()
            })
            .collect();
        // Returns the reactant template bond between two product atoms.
        let reactant_bond = |a: usize, b: usize| match (atoms[a].origin, atoms[b].origin) {
            (
                Origin::Mapped { template, atom: x },
                Origin::Mapped {
                    template: other,
                    atom: y,
                },
            ) if template == other => {
                let query = &reactants[template];
                query
                    .bonds()
                    .find(|&bond| [(x, y), (y, x)].contains(&query.bond_atoms(bond)))
                    .map(|bond| (template, bond))
            }
            _ => None,
        };

        let bonds = products
            .iter()
            .zip(&offsets)
            .enumerate()
            .flat_map(|(template, (query, &offset))| {
                query
                    .bonds()
                    .map(move |bond| (template, query, offset, bond))
            })
            .map(|(template, query, offset, bond)| {
                let (x, y) = query.bond_atoms(bond);
                let (a, b) = (offset + x.index(), offset + y.index());
                let rule = BondRule::of(query.bond_expr(bond));
                if rule == BondRule::Keep && reactant_bond(a, b).is_none() {
                    return Err(TransformError::NoOrder { template });
                }
                Ok((a, b, rule))
            })
            .collect::<Result<Vec<_>, TransformError>>()?;
        let has_product_bond = |a: usize, b: usize| {
            bonds
                .iter()
                .any(|&(x, y, _)| (x, y) == (a, b) || (x, y) == (b, a))
        };

        let broken = reactants
            .iter()
            .zip(&fates)
            .enumerate()
            .flat_map(|(template, (query, fates))| {
                query.bonds().filter_map(move |bond| {
                    let (x, y) = query.bond_atoms(bond);
                    Some((template, x, y, fates[x.index()]?, fates[y.index()]?))
                })
            })
            .filter(|&(_, _, _, a, b)| !has_product_bond(a, b))
            .map(|(template, x, y, _, _)| (template, x, y))
            .collect();

        // The chirality of each product atom.
        let mut centres = Vec::new();
        for (query, &offset) in products.iter().zip(&offsets) {
            for atom in query.atoms() {
                let product = offset + atom.index();
                let after = query.centres().iter().find(|c| c.centre() == atom);
                let before = match atoms[product].origin {
                    Origin::Mapped { template, atom } => reactants[template]
                        .centres()
                        .iter()
                        .find(|c| c.centre() == atom)
                        .map(|centre| (template, centre)),
                    Origin::New(_) => None,
                };
                let set = |centre: &mm_query::QueryCentre| {
                    let neighbours = centre.neighbours().map(|n| match n {
                        QueryNeighbour::Atom(id) => Some(offset + id.index()),
                        QueryNeighbour::Other => None,
                    });
                    CentreRule::Set(neighbours, centre.winding())
                };
                let rule = match (before, after) {
                    (None, None) => continue,
                    (Some(_), None) => CentreRule::Remove,
                    (None, Some(after)) => set(after),
                    (Some((template, before)), Some(after)) => {
                        let old = before.neighbours().map(|n| match n {
                            QueryNeighbour::Atom(id) => {
                                fates[template][id.index()].map_or(Label::Replaced, Label::Mapped)
                            }
                            QueryNeighbour::Other => Label::Other,
                        });
                        let new = after.neighbours().map(|n| match n {
                            QueryNeighbour::Atom(id) => match atoms[offset + id.index()].origin {
                                Origin::Mapped { .. } => Label::Mapped(offset + id.index()),
                                Origin::New(_) => Label::Replaced,
                            },
                            QueryNeighbour::Other => Label::Other,
                        });
                        match relative_parity(old, new) {
                            Some(odd) => CentreRule::Carry {
                                invert: (before.winding() == after.winding()) == odd,
                            },
                            None => set(after),
                        }
                    }
                };
                centres.push((product, rule));
            }
        }

        // The geometry of each double bond of the product templates, and
        // each geometry that only the reactant templates have.
        let mut double_bonds: Vec<((usize, usize), DoubleBondRule)> = products
            .iter()
            .zip(&offsets)
            .flat_map(|(query, &offset)| {
                query.double_bonds().iter().map(move |stereo| {
                    let (x, y) = query.bond_atoms(stereo.bond());
                    let (beside_x, beside_y) = stereo.references();
                    let at = |atom: QueryAtomId| offset + atom.index();
                    (
                        (at(x), at(y)),
                        DoubleBondRule::Set((at(beside_x), at(beside_y)), stereo.geometry()),
                    )
                })
            })
            .collect();
        let removed: Vec<_> = reactants
            .iter()
            .zip(&fates)
            .flat_map(|(query, fates)| {
                query.double_bonds().iter().filter_map(move |stereo| {
                    let (x, y) = query.bond_atoms(stereo.bond());
                    Some((fates[x.index()]?, fates[y.index()]?))
                })
            })
            .filter(|&(a, b)| {
                !double_bonds
                    .iter()
                    .any(|&(ends, _)| ends == (a, b) || ends == (b, a))
            })
            .map(|ends| (ends, DoubleBondRule::Remove))
            .collect();
        double_bonds.extend(removed);

        Ok(Transform {
            reactants,
            products,
            atoms,
            bonds,
            fates,
            broken,
            centres,
            double_bonds,
            trans: Vec::new(),
            closures: Vec::new(),
        })
    }

    /// Parses a reaction SMARTS and makes a transform from it. The agent
    /// templates are ignored.
    ///
    /// # Errors
    ///
    /// Returns a [`TransformParseError`] if the input is not a valid
    /// reaction SMARTS, or if [`Transform::new`] refuses its templates.
    pub fn parse(input: &str) -> Result<Transform, TransformParseError> {
        Ok(Transform::try_from(&smarts::parse_reaction(input)?)?)
    }

    /// Returns the transform with the change `change` to the chirality of
    /// the atom with the class `class`. The change replaces what the
    /// templates state about the chirality of that atom.
    ///
    /// A template states a chirality only with each neighbour of the
    /// centre. A template such as `[CX4:1]Br`, which matches a carbon with
    /// any number of neighbours, cannot state one. This function gives such
    /// a transform the inversion of an SN2 substitution.
    ///
    /// # Errors
    ///
    /// Returns [`TransformError::NoMappedAtom`] if no atom with the class
    /// is in a reactant template and in a product template.
    ///
    /// ```
    /// use mm_parse::smiles;
    /// use mm_rxn::{CentreChange, Transform};
    ///
    /// let sn2 = Transform::parse("[CX4:1]Br.[SH-:2]>>[C:1][SH+0:2]")?
    ///     .with_centre_change(1, CentreChange::Inverted)?;
    /// let bromide = smiles::molecule("C[C@H](Br)CC")?;
    /// let thiolate = smiles::molecule("[SH-]")?;
    /// let outcomes: Vec<_> = sn2.run(&[&bromide, &thiolate])?.collect();
    /// let product = outcomes[0].reaction().products()[0].canonical_smiles();
    /// assert_eq!(product, smiles::write_canonical(&smiles::molecule("C[C@@H](S)CC")?));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_centre_change(
        mut self,
        class: u32,
        change: CentreChange,
    ) -> Result<Transform, TransformError> {
        let product = self.mapped_atom(class)?;
        let rule = match change {
            CentreChange::Inverted => CentreRule::Carry { invert: true },
            CentreChange::Removed => CentreRule::Remove,
        };
        self.centres.retain(|&(at, _)| at != product);
        self.centres.push((product, rule));
        Ok(self)
    }

    /// Returns the transform with a trans geometry for the double bond
    /// between the atoms with the classes `a` and `b`. Use it for a reaction
    /// that makes mainly the more stable alkene, such as the Heck reaction.
    ///
    /// The bond gets the geometry only if each of its two atoms has one
    /// hydrogen and one other neighbour, and if the bond is not in a ring. A
    /// different alkene keeps the geometry that the templates give it: with
    /// three or four neighbours, the larger groups decide, and a small ring
    /// permits only the cis geometry.
    ///
    /// # Errors
    ///
    /// Returns [`TransformError::NoMappedAtom`] if no atom with one of the
    /// classes is in a reactant template and in a product template.
    ///
    /// ```
    /// use mm_parse::smiles;
    /// use mm_rxn::Transform;
    ///
    /// let wittig = Transform::parse("[C:1]=[O:3].[C:2]=[P:4]>>[C:1]=[C:2].[O:3]=[P:4]")?
    ///     .with_trans_bond(1, 2)?;
    /// let aldehyde = smiles::molecule("O=Cc1ccccc1")?;
    /// let ylide = smiles::molecule("COC(=O)C=P(C)(C)C")?;
    /// let outcomes: Vec<_> = wittig.run(&[&aldehyde, &ylide])?.collect();
    /// let product = outcomes[0].reaction().products()[0].canonical_smiles();
    /// assert_eq!(product, smiles::write_canonical(&smiles::molecule("COC(=O)/C=C/c1ccccc1")?));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_trans_bond(mut self, a: u32, b: u32) -> Result<Transform, TransformError> {
        let ends = (self.mapped_atom(a)?, self.mapped_atom(b)?);
        self.trans.push(ends);
        Ok(self)
    }

    /// Returns the transform with a limit on the ring that the bond between
    /// the atoms with the classes `a` and `b` closes. The transform gives an
    /// outcome only if this bond is in a ring and the number of atoms of the
    /// ring is in `sizes`.
    ///
    /// Two templates in one group match two parts of one molecule, but they
    /// do not state the distance between the parts. This function states it.
    ///
    /// # Errors
    ///
    /// Returns [`TransformError::NoMappedAtom`] if no atom with one of the
    /// classes is in a reactant template and in a product template.
    ///
    /// ```
    /// use mm_parse::smiles;
    /// use mm_rxn::Transform;
    ///
    /// let lactam = Transform::parse("([NH2:1].[C:2](=[O:3])[O:4][CH3:5])>>[N:1][C:2]=[O:3].[O:4][C:5]")?
    ///     .with_ring_closure(1, 2, &[5, 6])?;
    /// let five = smiles::molecule("COC(=O)CCCN")?;
    /// let nine = smiles::molecule("COC(=O)CCCCCCCN")?;
    /// assert_eq!(lactam.run(&[&five])?.count(), 1);
    /// assert_eq!(lactam.run(&[&nine])?.count(), 0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_ring_closure(
        mut self,
        a: u32,
        b: u32,
        sizes: &[usize],
    ) -> Result<Transform, TransformError> {
        let ends = (self.mapped_atom(a)?, self.mapped_atom(b)?);
        self.closures.push((ends, sizes.to_vec()));
        Ok(self)
    }

    /// Returns the product atom with the class `class` that is also in a
    /// reactant template.
    fn mapped_atom(&self, class: u32) -> Result<usize, TransformError> {
        self.products
            .iter()
            .flat_map(|query| query.atoms().map(move |atom| query.atom_class(atom)))
            .zip(&self.atoms)
            .position(|(of, atom)| {
                of == Some(class) && matches!(atom.origin, Origin::Mapped { .. })
            })
            .ok_or(TransformError::NoMappedAtom(class))
    }

    /// Returns the reactant templates.
    pub fn reactants(&self) -> &[Query] {
        &self.reactants
    }

    /// Returns the product templates.
    pub fn products(&self) -> &[Query] {
        &self.products
    }

    /// Returns the transform with its two sides exchanged.
    ///
    /// # Errors
    ///
    /// Returns a [`TransformError`] if the reactant templates are not
    /// valid product templates: an atom that this transform removes does
    /// not state one element, or a bond to such an atom does not state one
    /// order.
    pub fn reversed(&self) -> Result<Transform, TransformError> {
        Transform::new(self.products.clone(), self.reactants.clone())
    }

    /// Runs the transform on `reactants`: one molecule for each reactant
    /// template, in the order of the templates.
    ///
    /// Returns each [`Outcome`]: a [`Reaction`] and the input atom that
    /// each template atom with a class matched. The reactants of the
    /// reaction are the given molecules, and its products are the
    /// molecules that the transform makes. Each atom of a reactant has an
    /// atom map, and a product atom that comes from a reactant has the
    /// atom map of that atom. A new atom has no atom map.
    ///
    /// There is one outcome for each way that the templates match the
    /// molecules, in the order of the matches, with the first template
    /// varying slowest. An outcome whose products have the same canonical
    /// SMILES as those of an earlier outcome is omitted. A match that gives
    /// an atom more bonds than its element allows, or an aromatic ring
    /// with no Kekulé form, gives no outcome.
    ///
    /// For a reaction inside one molecule, write the reactant side as one
    /// template with a component group, as in `([N:1].[C:2]Br)>>[N:1][C:2]`.
    ///
    /// # Errors
    ///
    /// Returns a [`RunError`] if the number of molecules is not the number
    /// of reactant templates.
    pub fn run<'a>(&'a self, reactants: &[&'a CheckedMolecule]) -> Result<Outcomes<'a>, RunError> {
        if reactants.len() != self.reactants.len() {
            return Err(RunError::WrongReactantCount {
                expected: self.reactants.len(),
                found: reactants.len(),
            });
        }
        let targets: Vec<Target<'a>> = reactants
            .iter()
            .map(|molecule| Target::new(molecule))
            .collect();
        let matches: Vec<Vec<Match>> = self
            .reactants
            .iter()
            .zip(&targets)
            .map(|(query, target)| query.matches(target, EVERY_MAP).collect())
            .collect();
        let molecules = (0..reactants.len()).collect();
        Ok(Outcomes::new(self, targets, matches, molecules))
    }

    /// Runs the transform on the molecules of a flask, in any order.
    ///
    /// The method tries each assignment of distinct molecules to the
    /// reactant templates, and runs the transform on each assignment as
    /// [`run`](Self::run) does. `molecules` can hold more molecules than
    /// the transform has templates. One molecule is not used for two
    /// templates: for a reaction of a molecule with itself, give the
    /// molecule two times.
    ///
    /// The [`MatchedAtom::molecule`] of an outcome is a position in
    /// `molecules`. An outcome with the same [`Reaction::key`] as an
    /// earlier outcome is omitted. The assignments are in lexicographic
    /// order of the positions of their molecules. If `molecules` has fewer
    /// molecules than the transform has templates, there is no outcome.
    ///
    /// ```
    /// use mm_parse::smiles;
    /// use mm_rxn::Transform;
    ///
    /// let amide = Transform::parse("[C:1](=[O:2])[OH].[NX3;H2:3]>>[C:1](=[O:2])[N:3]")?;
    /// let amine = smiles::molecule("NCC")?;
    /// let acid = smiles::molecule("CC(=O)O")?;
    /// let outcomes: Vec<_> = amide.run_unordered(&[&amine, &acid]).collect();
    /// assert_eq!(outcomes.len(), 1);
    /// let nitrogen = outcomes[0].atom_of(3).unwrap();
    /// assert_eq!((nitrogen.molecule, nitrogen.atom.index()), (0, 0));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn run_unordered<'a>(
        &'a self,
        molecules: &[&'a CheckedMolecule],
    ) -> impl Iterator<Item = Outcome> + 'a {
        let mut seen = HashSet::new();
        self.unordered(molecules, true)
            .filter(move |outcome| seen.insert(outcome.reaction.key()))
    }

    /// Runs the transform on the molecules of a flask, in any order, as
    /// [`run_unordered`](Self::run_unordered) does, and returns the outcome
    /// of each match. Equal outcomes are not omitted.
    ///
    /// Two matches on equivalent atoms of a molecule give equal reactions.
    /// The number of such outcomes is the number of equivalent sites of
    /// the reaction. A template with symmetry also gives equal outcomes:
    /// compare the [`Outcome::matched`] atoms of the classes of interest.
    ///
    /// ```
    /// use mm_parse::smiles;
    /// use mm_rxn::Transform;
    ///
    /// let bromination = Transform::parse("[cH:1]>>[c:1]Br")?;
    /// let benzene = smiles::molecule("c1ccccc1")?;
    /// assert_eq!(bromination.run_unordered(&[&benzene]).count(), 1);
    /// assert_eq!(bromination.run_unordered_each_match(&[&benzene]).count(), 6);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn run_unordered_each_match<'a>(
        &'a self,
        molecules: &[&'a CheckedMolecule],
    ) -> impl Iterator<Item = Outcome> + 'a {
        self.unordered(molecules, false)
    }

    /// Returns the outcomes of each assignment of distinct molecules to
    /// the reactant templates. If `distinct` is `true`, an assignment gives
    /// each product set one time.
    fn unordered<'a>(
        &'a self,
        molecules: &[&'a CheckedMolecule],
        distinct: bool,
    ) -> impl Iterator<Item = Outcome> + 'a {
        let targets: Vec<Target<'a>> = molecules
            .iter()
            .map(|molecule| Target::new(molecule))
            .collect();
        // The matches of each template in each molecule.
        let matches: Vec<Vec<Vec<Match>>> = self
            .reactants
            .iter()
            .map(|query| {
                targets
                    .iter()
                    .map(|target| query.matches(target, EVERY_MAP).collect())
                    .collect()
            })
            .collect();
        assignments(molecules.len(), self.reactants.len())
            .into_iter()
            .flat_map(move |chosen| {
                // An assignment in which a template has no match gives no
                // outcome. Skip it before the copy of its matches.
                let possible = chosen
                    .iter()
                    .zip(&matches)
                    .all(|(&m, by_molecule)| !by_molecule[m].is_empty());
                possible
                    .then(|| {
                        let assigned = chosen.iter().map(|&m| targets[m].clone()).collect();
                        let found = chosen
                            .iter()
                            .zip(&matches)
                            .map(|(&m, by_molecule)| by_molecule[m].clone())
                            .collect();
                        let outcomes = Outcomes::new(self, assigned, found, chosen);
                        if distinct {
                            outcomes
                        } else {
                            outcomes.of_each_match()
                        }
                    })
                    .into_iter()
                    .flatten()
            })
    }

    /// Returns the input atom that each template atom with a class matches,
    /// for one match of each reactant template. `molecules` gives the
    /// position of the molecule of each template.
    fn matched_atoms(&self, found: &[&Match], molecules: &[usize]) -> Vec<MatchedAtom> {
        self.reactants
            .iter()
            .zip(found)
            .zip(molecules)
            .enumerate()
            .flat_map(|(template, ((query, found), &molecule))| {
                query.atoms().filter_map(move |atom| {
                    query.atom_class(atom).map(|class| MatchedAtom {
                        class,
                        template,
                        molecule,
                        atom: found[atom],
                    })
                })
            })
            .collect()
    }

    /// Returns the outcome for one match of each reactant template, or
    /// `None` if the result is not a valid set of molecules.
    fn apply(&self, targets: &[Target<'_>], found: &[&Match]) -> Option<Reaction> {
        let molecules: Vec<&CheckedMolecule> = targets.iter().map(Target::molecule).collect();
        // The input atom of each product atom that is not new.
        let place = |product: usize| match self.atoms[product].origin {
            Origin::Mapped { template, atom } => Some((template, found[template][atom])),
            Origin::New(_) => None,
        };

        // For each input atom: the product atom that it becomes.
        let mut becomes: Vec<AtomMap<Option<usize>>> =
            molecules.iter().map(|m| AtomMap::new(m, None)).collect();
        let mut removed: Vec<AtomMap<bool>> =
            molecules.iter().map(|m| AtomMap::new(m, false)).collect();
        // The atoms that a reactant template matches.
        let mut matched: Vec<AtomMap<bool>> = removed.clone();
        for (template, fates) in self.fates.iter().enumerate() {
            for (&atom, &fate) in found[template].atoms().iter().zip(fates) {
                matched[template][atom] = true;
                becomes[template][atom] = fate;
                removed[template][atom] = fate.is_none();
            }
        }

        // The edit of each input bond, and the atoms whose bonds, charge
        // or element change.
        let mut edits: Vec<BondMap<BondEdit>> = molecules
            .iter()
            .map(|m| BondMap::new(m, BondEdit::Keep))
            .collect();
        let mut changed: Vec<AtomMap<bool>> = removed.clone();
        for (index, molecule) in molecules.iter().enumerate() {
            for bond in molecule.bonds() {
                let (a, b) = bond.atoms();
                if removed[index][a] != removed[index][b] {
                    changed[index][a] = true;
                    changed[index][b] = true;
                }
            }
        }
        for (index, molecule) in molecules.iter().enumerate() {
            for (id, &product) in becomes[index].iter() {
                let (Some(product), atom) = (product, molecule.atom(id)) else {
                    continue;
                };
                let stated = self.atoms[product].stated;
                changed[index][id] |= stated.element.is_some_and(|e| !atom.is(e))
                    || stated.charge.is_some_and(|c| c != atom.charge);
            }
        }
        for &(template, x, y) in &self.broken {
            let (a, b) = (found[template][x], found[template][y]);
            let bond = molecules[template]
                .bond_between(a, b)
                .expect("the template has this bond, so the match has it");
            edits[template][bond.id()] = BondEdit::Remove;
            changed[template][a] = true;
            changed[template][b] = true;
        }
        // The input bonds that a product template gives an order, or makes
        // aliphatic.
        let mut ruled: Vec<BondMap<bool>> =
            molecules.iter().map(|m| BondMap::new(m, false)).collect();
        // The product template bonds that the input molecules do not have.
        let mut added = Vec::new();
        for &(a, b, rule) in &self.bonds {
            let existing = match (place(a), place(b)) {
                (Some((i, x)), Some((j, y))) if i == j => {
                    molecules[i].bond_between(x, y).map(|bond| (i, bond))
                }
                _ => None,
            };
            let Some((index, bond)) = existing else {
                for (index, atom) in [place(a), place(b)].into_iter().flatten() {
                    changed[index][atom] = true;
                }
                added.push((a, b, rule));
                continue;
            };
            let (x, y) = bond.atoms();
            // An aromatic bond stays aromatic unless the product template
            // states an order, or states that one of its atoms is aliphatic.
            let aromatic = targets[index].is_aromatic_bond(x, y)
                && !(rule == BondRule::Unwritten
                    && (self.atoms[a].stated.aliphatic || self.atoms[b].stated.aliphatic));
            let edit = match rule {
                BondRule::Order(order) if order != bond.order() => BondEdit::Order(order),
                BondRule::Aromatic if !aromatic => BondEdit::Aromatic(AromaticOrder::Open),
                BondRule::Unwritten if !aromatic && bond.order() != BondOrder::Single => {
                    BondEdit::Order(BondOrder::Single)
                }
                _ => BondEdit::Keep,
            };
            ruled[index][bond.id()] =
                !(aromatic && matches!(rule, BondRule::Aromatic | BondRule::Unwritten));
            if edit != BondEdit::Keep {
                edits[index][bond.id()] = edit;
                changed[index][x] = true;
                changed[index][y] = true;
            }
        }

        // An aromatic ring system with a changed atom gets a new Kekulé
        // form. The stored form can have its double bonds in the wrong
        // places for the changed atoms, for example if an exocyclic double
        // bond becomes single. A bond that a product template gives an order,
        // or makes aliphatic, keeps that order.
        for (index, target) in targets.iter().enumerate() {
            let molecule = target.molecule();
            let aromatic_system = |bond: &BondRef<'_>| {
                let (a, b) = bond.atoms();
                bond.ring_system()
                    .filter(|_| target.is_aromatic_bond(a, b))
                    .map(|system| system.id())
            };
            let systems: HashSet<RingSystemId> = molecule
                .bonds()
                .filter(|bond| {
                    let (a, b) = bond.atoms();
                    changed[index][a] || changed[index][b]
                })
                .filter_map(|bond| aromatic_system(&bond))
                .collect();
            for bond in molecule.bonds() {
                let open = edits[index][bond.id()] == BondEdit::Keep
                    && !ruled[index][bond.id()]
                    && aromatic_system(&bond).is_some_and(|system| systems.contains(&system));
                if open {
                    edits[index][bond.id()] = BondEdit::Aromatic(AromaticOrder::Open);
                }
            }
        }

        // The first build: the atoms and the bonds, with the stereo of the
        // atoms that no template matches and that do not change.
        let touched = |index: usize, atom: AtomId| matched[index][atom] || changed[index][atom];
        let mut builder = MoleculeBuilder::new();
        let copies: Vec<AtomMap<Option<AtomId>>> = molecules
            .iter()
            .enumerate()
            .map(|(index, molecule)| {
                let plain = molecule.without_stereo(
                    |atom| touched(index, atom),
                    |bond| {
                        let (a, b) = molecule.bond(bond).atoms();
                        touched(index, a) || touched(index, b)
                    },
                );
                builder.append_with(
                    &plain,
                    |atom| {
                        let id = atom.id();
                        if removed[index][id] {
                            return None;
                        }
                        let mut copy = *atom;
                        let stated = becomes[index][id].map(|at| self.atoms[at].stated);
                        if let Some(stated) = stated {
                            copy.kind = stated.element.map_or(copy.kind, AtomKind::from);
                            copy.charge = stated.charge.unwrap_or(copy.charge);
                            copy.isotope = stated.isotope.or(copy.isotope);
                        }
                        if changed[index][id] {
                            copy.hydrogens = None;
                        }
                        if let Some(count) = stated.and_then(|stated| stated.hydrogens) {
                            copy.hydrogens = Some(count);
                        }
                        Some(copy)
                    },
                    |bond| edits[index][bond.id()],
                )
            })
            .collect();
        let created: Vec<Option<AtomId>> = self
            .atoms
            .iter()
            .map(|product| match product.origin {
                Origin::Mapped { .. } => None,
                Origin::New(kind) => Some(builder.add_atom(Atom {
                    kind,
                    charge: product.stated.charge.unwrap_or(0),
                    isotope: product.stated.isotope,
                    hydrogens: product.stated.hydrogens,
                })),
            })
            .collect();
        // The atom of the result for each product atom.
        let result_atom = |product: usize| {
            created[product]
                .or_else(|| place(product).and_then(|(index, atom)| copies[index][atom]))
        };
        for &(a, b, rule) in &added {
            let (x, y) = (result_atom(a)?, result_atom(b)?);
            let aromatic = match rule {
                BondRule::Aromatic => true,
                BondRule::Unwritten => {
                    self.atoms[a].stated.aromatic && self.atoms[b].stated.aromatic
                }
                BondRule::Order(_) | BondRule::Keep => false,
            };
            let order = match rule {
                BondRule::Order(order) => order,
                _ => BondOrder::Single,
            };
            if aromatic {
                builder.add_aromatic_bond(x, y, AromaticOrder::Open).ok()?;
            } else {
                builder.add_bond(x, y, order).ok()?;
            }
        }
        let first = builder.build(Hydrogens::Infer).ok()?.checked().ok()?;
        let too_many_bonds = |atom: AtomId| {
            let atom = first.atom(atom);
            let valences = atom.valences();
            let used = atom.bond_sum() + atom.hydrogens.unwrap_or(0);
            valences.iter().max().is_some_and(|&most| used > most)
        };
        let any_invalid = copies.iter().zip(&changed).any(|(copy, changed)| {
            copy.iter()
                .any(|(old, new)| changed[old] && new.is_some_and(too_many_bonds))
        });
        if any_invalid {
            return None;
        }
        let closes_each_ring = self.closures.iter().all(|((a, b), sizes)| {
            result_atom(*a)
                .zip(result_atom(*b))
                .and_then(|(x, y)| first.bond_between(x, y))
                .is_some_and(|bond| bond.rings().any(|ring| sizes.contains(&ring.len())))
        });
        if !closes_each_ring {
            return None;
        }

        // The second build: the stereo of the atoms that the first build
        // left without stereo.
        let mut builder = MoleculeBuilder::new();
        let same = builder.append(&first, |atom| Some(*atom));
        debug_assert!(same.iter().all(|(old, new)| *new == Some(old)));
        let rule_of = |product: Option<usize>| {
            self.centres
                .iter()
                .find(|&&(at, _)| Some(at) == product)
                .map(|&(_, rule)| rule)
        };
        for (index, molecule) in molecules.iter().enumerate() {
            for centre in molecule.stereocentres() {
                let old = centre.centre();
                let Some(new) = copies[index][old].filter(|_| touched(index, old)) else {
                    continue;
                };
                let invert = match rule_of(becomes[index][old]) {
                    None => false,
                    Some(CentreRule::Carry { invert }) => invert,
                    Some(CentreRule::Remove | CentreRule::Set(..)) => continue,
                };
                let kept = centre.neighbours().map(|n| match n {
                    Neighbour::Atom(id) => copies[index][id].map(Neighbour::Atom),
                    other => Some(other),
                });
                if let Some(neighbours) = replace_one(&first, new, kept) {
                    let winding = if invert {
                        centre.winding().reversed()
                    } else {
                        centre.winding()
                    };
                    // The centre keeps no chirality if its new neighbours
                    // cannot have one. This is not an error of the outcome.
                    let _ = builder.set_tetrahedral(new, neighbours, winding);
                }
            }
        }
        for &(product, rule) in &self.centres {
            if let (CentreRule::Set(neighbours, winding), Some(centre)) =
                (rule, result_atom(product))
            {
                let stated = neighbours.map(|n| n.and_then(result_atom).map(Neighbour::Atom));
                if let Some(neighbours) = replace_one(&first, centre, stated) {
                    // As above: a centre that cannot have a chirality gets
                    // none.
                    let _ = builder.set_tetrahedral(centre, neighbours, winding);
                }
            }
        }

        let ruled: Vec<(AtomId, AtomId)> = self
            .double_bonds
            .iter()
            .filter_map(|&((a, b), _)| Some((result_atom(a)?, result_atom(b)?)))
            .collect();
        for (index, molecule) in molecules.iter().enumerate() {
            let copy = &copies[index];
            for bond in molecule.bonds() {
                let (Some(stereo), (a, b)) = (bond.stereo(), bond.atoms()) else {
                    continue;
                };
                if !(touched(index, a) || touched(index, b)) {
                    continue;
                }
                let (Some(x), Some(y)) = (copy[a], copy[b]) else {
                    continue;
                };
                if ruled.contains(&(x, y)) || ruled.contains(&(y, x)) {
                    continue;
                }
                let (beside_a, beside_b) = stereo.references();
                let ends = (
                    carried_reference(molecule, &first, copy, (a, b), beside_a),
                    carried_reference(molecule, &first, copy, (b, a), beside_b),
                );
                if let (Some((beside_x, flip_x)), Some((beside_y, flip_y))) = ends {
                    let geometry = if flip_x == flip_y {
                        stereo.geometry()
                    } else {
                        stereo.geometry().reversed()
                    };
                    // The bond keeps no geometry if it is no longer a
                    // double bond with one or two neighbours at each end.
                    let _ = builder.set_bond_stereo((x, beside_x), (y, beside_y), geometry);
                }
            }
        }
        for &((a, b), rule) in &self.double_bonds {
            if let DoubleBondRule::Set((beside_a, beside_b), geometry) = rule {
                let atoms = [a, beside_a, b, beside_b].map(result_atom);
                if let [Some(x), Some(beside_x), Some(y), Some(beside_y)] = atoms {
                    // As above: a bond that cannot have a geometry gets
                    // none.
                    let _ = builder.set_bond_stereo((x, beside_x), (y, beside_y), geometry);
                }
            }
        }
        for &(a, b) in &self.trans {
            let Some((x, y)) = result_atom(a).zip(result_atom(b)) else {
                continue;
            };
            let is_in_ring = first.bond_between(x, y).is_none_or(BondRef::is_in_ring);
            let beside = |end: AtomId, other: AtomId| {
                let atom = first.atom(end);
                let mut others = atom.neighbours().map(|n| n.id()).filter(|&n| n != other);
                others
                    .next()
                    .filter(|_| others.next().is_none() && atom.hydrogens == Some(1))
            };
            if let (false, Some(beside_x), Some(beside_y)) =
                (is_in_ring, beside(x, y), beside(y, x))
            {
                // As above: a bond that is not a double bond gets no
                // geometry.
                let _ = builder.set_bond_stereo((x, beside_x), (y, beside_y), Geometry::Trans);
            }
        }
        let result = builder.build(Hydrogens::AsStated).ok()?.checked().ok()?;

        // The atom map of each input atom: the atoms of all the molecules
        // are numbered from 1.
        let offsets: Vec<u32> = molecules
            .iter()
            .scan(0, |next, molecule| {
                let offset = *next;
                *next += molecule.len() as u32;
                Some(offset)
            })
            .collect();
        let number =
            |index: usize, atom: AtomId| MapNumber::new(offsets[index] + atom.index() as u32 + 1);
        let mut maps: AtomMap<Option<MapNumber>> = AtomMap::new(&result, None);
        for (index, copy) in copies.iter().enumerate() {
            for (old, new) in copy.iter() {
                if let Some(new) = *new {
                    maps[new] = number(index, old);
                }
            }
        }
        let reactants = molecules
            .iter()
            .enumerate()
            .map(|(index, &molecule)| {
                let maps = molecule
                    .atoms()
                    .map(|atom| number(index, atom.id()))
                    .collect();
                Species::new(molecule.clone(), maps).ok()
            })
            .collect::<Option<Vec<Species>>>()?;

        // The products: the components that have a product template atom,
        // in the order of their first product template atoms.
        let template_atoms: Vec<AtomId> = (0..self.atoms.len()).filter_map(result_atom).collect();
        let mut parts: Vec<(usize, Vec<AtomId>)> = components(&result)
            .into_iter()
            .filter_map(|atoms| {
                let first = template_atoms
                    .iter()
                    .position(|atom| atoms.contains(atom))?;
                Some((first, atoms))
            })
            .collect();
        parts.sort_unstable_by_key(|&(first, _)| first);
        let products = parts
            .iter()
            .map(|(_, atoms)| {
                let maps = atoms.iter().map(|&atom| maps[atom]).collect();
                let part = result.fragment(atoms);
                Species::new(part, maps).ok()
            })
            .collect::<Option<Vec<Species>>>()?;
        Reaction::new(reactants, Vec::new(), products).ok()
    }
}

impl TryFrom<&ReactionSmarts> for Transform {
    type Error = TransformError;

    fn try_from(parsed: &ReactionSmarts) -> Result<Transform, TransformError> {
        Transform::new(parsed.reactants().to_vec(), parsed.products().to_vec())
    }
}

/// A neighbour of a centre of a template, in a form that the two sides of
/// a transform have in common.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Label {
    /// A mapped atom: its product atom.
    Mapped(usize),
    /// An atom that the transform removes, or a new atom. If each side
    /// has one, the new atom replaces the removed atom.
    Replaced,
    /// The neighbour that the template does not have as an atom.
    Other,
}

/// Compares the neighbours of a centre in the reactant template (`old`)
/// and in the product template (`new`).
///
/// Returns `Some(true)` if the order of `new` is an odd permutation of the
/// order of `old`, and `Some(false)` if it is an even permutation. Returns
/// `None` if the two sides do not have the same neighbours, or if a side
/// has the same label two times.
fn relative_parity(old: [Label; 4], new: [Label; 4]) -> Option<bool> {
    let positions = new
        .iter()
        .map(|neighbour| old.iter().position(|other| other == neighbour))
        .collect::<Option<Vec<usize>>>()?;
    let distinct = (0..4).all(|position| positions.contains(&position));
    distinct.then(|| {
        let inversions = positions
            .iter()
            .enumerate()
            .flat_map(|(i, a)| positions[i + 1..].iter().map(move |b| (a, b)))
            .filter(|(a, b)| a > b)
            .count();
        inversions % 2 == 1
    })
}

/// Completes the four neighbours of `centre` in `molecule`.
///
/// `known` has the neighbours in the order that the winding refers to. A
/// `None` is a neighbour that the centre does not have any more, or that
/// is not stated. A neighbour of `known` that the centre does not have is
/// also treated as `None`. Returns the neighbours with each `None`
/// replaced, if exactly one neighbour of `centre` is not in `known` for
/// each `None`, and at most one is replaced. Returns `None` otherwise.
///
/// A centre with three neighbours and no hydrogen has a lone pair as its
/// fourth neighbour only if it is an element of group 15 or 16, as in the
/// SMILES reader. Otherwise it is not a centre, for example a carbon that
/// lost its hydrogen to a new double bond, and the function returns
/// `None`.
fn replace_one(
    molecule: &Molecule,
    centre: AtomId,
    known: [Option<Neighbour>; 4],
) -> Option<[Neighbour; 4]> {
    let atom = molecule.atom(centre);
    let mut actual: Vec<Neighbour> = atom.neighbours().map(|n| Neighbour::Atom(n.id())).collect();
    match (actual.len(), atom.hydrogens) {
        (4, Some(0)) => {}
        (3, Some(1)) => actual.push(Neighbour::Hydrogen),
        (3, Some(0))
            if atom
                .element()
                .is_some_and(Element::can_have_lone_pair_centre) =>
        {
            actual.push(Neighbour::LonePair)
        }
        _ => return None,
    }
    let known = known.map(|n| n.filter(|n| actual.contains(n)));
    let mut free = actual.iter().filter(|n| !known.contains(&Some(**n)));
    let missing = known.iter().filter(|n| n.is_none()).count();
    let replacement = free.next().copied();
    if missing > 1 || free.next().is_some() || (missing == 1) != replacement.is_some() {
        return None;
    }
    let neighbours = known.map(|n| n.or(replacement));
    neighbours
        .iter()
        .all(Option::is_some)
        .then(|| neighbours.map(|n| n.expect("each neighbour is known")))
}

/// Finds the reference neighbour of one end of a double bond in the
/// result.
///
/// `ends` is the end and the other end of the bond in `source`, and
/// `beside` is the reference neighbour of the end. `result` is the changed
/// molecule and `copy` maps the atoms of `source` to it. Returns the
/// reference neighbour in `result`, and `true` if it is on the opposite
/// side from `beside`. Returns `None` if the end has no neighbour whose
/// side is known.
fn carried_reference(
    source: &Molecule,
    result: &Molecule,
    copy: &AtomMap<Option<AtomId>>,
    (end, other): (AtomId, AtomId),
    beside: AtomId,
) -> Option<(AtomId, bool)> {
    let (new_end, new_other) = (copy[end]?, copy[other]?);
    let bonded = |atom: AtomId| result.bond_between(new_end, atom).is_some();
    if let Some(same) = copy[beside].filter(|&atom| bonded(atom)) {
        return Some((same, false));
    }
    // The other substituent of the end is on the opposite side.
    let opposite = source
        .atom(end)
        .neighbours()
        .map(|n| n.id())
        .filter(|&n| n != other && n != beside)
        .find_map(|n| copy[n].filter(|&atom| bonded(atom)));
    if let Some(opposite) = opposite {
        return Some((opposite, true));
    }
    // One new neighbour replaces the reference neighbour.
    let mut new = result
        .atom(new_end)
        .neighbours()
        .map(|n| n.id())
        .filter(|&n| n != new_other);
    match (new.next(), new.next()) {
        (Some(only), None) => Some((only, false)),
        _ => None,
    }
}

/// The match options that return each map of a pattern. Two maps to the
/// same atoms can give different results, so the transform tries each
/// map.
const EVERY_MAP: MatchOptions = MatchOptions {
    uniqueness: Uniqueness::Mapping,
    stereo: Stereo::Ignored,
    limit: None,
};

/// Returns each sequence of `length` distinct numbers below `count`, in
/// lexicographic order.
fn assignments(count: usize, length: usize) -> Vec<Vec<usize>> {
    (0..length).fold(vec![Vec::new()], |partial, _| {
        partial
            .into_iter()
            .flat_map(|chosen: Vec<usize>| {
                (0..count)
                    .filter(|next| !chosen.contains(next))
                    .map(|next| chosen.iter().copied().chain([next]).collect())
                    .collect::<Vec<Vec<usize>>>()
            })
            .collect()
    })
}

/// An atom of an input molecule that a reactant template atom with a
/// class matched in an [`Outcome`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct MatchedAtom {
    /// The class of the template atom, as `3` in `[N:3]`.
    pub class: u32,
    /// The position of the reactant template.
    pub template: usize,
    /// The position of the input molecule in the slice given to
    /// [`Transform::run`] or [`Transform::run_unordered`].
    pub molecule: usize,
    /// The atom of the input molecule.
    pub atom: AtomId,
}

/// One result of a transform: the reaction, and the input atom that each
/// reactant template atom with a class matched.
///
/// The atom maps of the reaction are the positions of the input atoms, so
/// they do not give the classes of the templates. Use
/// [`atom_of`](Self::atom_of) to find the atom of a class.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Outcome {
    reaction: Reaction,
    matched: Vec<MatchedAtom>,
}

impl Outcome {
    /// Returns the reaction.
    pub fn reaction(&self) -> &Reaction {
        &self.reaction
    }

    /// Returns the reaction and discards the matched atoms.
    pub fn into_reaction(self) -> Reaction {
        self.reaction
    }

    /// Returns the matched atoms, in the order of the templates and of
    /// their atoms.
    pub fn matched(&self) -> &[MatchedAtom] {
        &self.matched
    }

    /// Returns the atom that the template atom with class `class` matched.
    pub fn atom_of(&self, class: u32) -> Option<MatchedAtom> {
        self.matched
            .iter()
            .copied()
            .find(|found| found.class == class)
    }
}

/// The iterator that [`Transform::run`] returns: each [`Outcome`].
#[derive(Debug)]
pub struct Outcomes<'a> {
    transform: &'a Transform,
    targets: Vec<Target<'a>>,
    /// The position of the input molecule of each template.
    molecules: Vec<usize>,
    /// Every match of each reactant template.
    matches: Vec<Vec<Match>>,
    /// The match of each template for the next outcome.
    position: Vec<usize>,
    exhausted: bool,
    /// The product SMILES of the outcomes that were returned, or `None` if
    /// the iterator returns equal outcomes too.
    seen: Option<HashSet<String>>,
}

impl<'a> Outcomes<'a> {
    fn new(
        transform: &'a Transform,
        targets: Vec<Target<'a>>,
        matches: Vec<Vec<Match>>,
        molecules: Vec<usize>,
    ) -> Outcomes<'a> {
        let exhausted = matches.iter().any(Vec::is_empty);
        Outcomes {
            transform,
            targets,
            molecules,
            position: vec![0; matches.len()],
            matches,
            exhausted,
            seen: Some(HashSet::new()),
        }
    }

    /// Returns the iterator with no removal of equal outcomes: it gives
    /// the outcome of each set of matches.
    fn of_each_match(self) -> Outcomes<'a> {
        Outcomes { seen: None, ..self }
    }

    /// Moves to the next set of matches. The last template varies fastest.
    fn advance(&mut self) {
        for (position, matches) in self.position.iter_mut().zip(&self.matches).rev() {
            *position += 1;
            if *position < matches.len() {
                return;
            }
            *position = 0;
        }
        self.exhausted = true;
    }
}

impl Iterator for Outcomes<'_> {
    type Item = Outcome;

    fn next(&mut self) -> Option<Outcome> {
        while !self.exhausted {
            let found: Vec<&Match> = self
                .matches
                .iter()
                .zip(&self.position)
                .map(|(matches, &position)| &matches[position])
                .collect();
            let reaction = self.transform.apply(&self.targets, &found);
            let outcome = reaction
                .filter(|reaction| {
                    self.seen.as_mut().is_none_or(|seen| {
                        let key: Vec<String> = reaction
                            .products()
                            .iter()
                            .map(Species::canonical_smiles)
                            .collect();
                        seen.insert(key.join("."))
                    })
                })
                .map(|reaction| Outcome {
                    reaction,
                    matched: self.transform.matched_atoms(&found, &self.molecules),
                });
            self.advance();
            if outcome.is_some() {
                return outcome;
            }
        }
        None
    }
}
