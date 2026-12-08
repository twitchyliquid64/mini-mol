//! Rules that change the charges, hydrogen counts and bond orders of the
//! atoms that a pattern matches.
//!
//! A [`Rule`] is the data of one rule. A [`Compiled`] rule has the pattern
//! as a [`Query`], and [`Compiled::apply`] makes the changes at one match.

use std::collections::HashSet;

use mm_core::{
    AromaticOrder, Atom, AtomMap, BondEdit, BondMap, BondOrder, Hydrogens, Molecule,
    MoleculeBuilder, RingSystemId,
};
use mm_parse::smarts;
use mm_query::{Match, Query, QueryAtomId, Target};

/// The order that a rule gives to a bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Order {
    Single,
    Double,
    Triple,
    /// The bond stays aromatic. The rule moves the double bonds of the
    /// aromatic ring system, so the Kekulé form is assigned again.
    Aromatic,
}

/// One rule: a pattern and the changes to the atoms that it matches.
///
/// An atom of the pattern is identified by its class, the number after the
/// colon in `[N:1]`.
#[derive(Debug)]
pub(crate) struct Rule {
    pub(crate) name: &'static str,
    /// The rule as reaction SMARTS, as RDKit writes it. The pattern is the
    /// part before `>>`. The part after `>>` is not read. The other fields
    /// state its changes.
    pub(crate) reaction: &'static str,
    /// The new charge of an atom: the class of the atom and the charge.
    pub(crate) charges: &'static [(u32, i8)],
    /// The new implicit hydrogen count of an atom: the class of the atom
    /// and the count.
    pub(crate) hydrogens: &'static [(u32, u8)],
    /// The new order of a bond: the classes of its two atoms and the order.
    pub(crate) bonds: &'static [(u32, u32, Order)],
}

/// A [`Rule`] with its pattern parsed and its classes resolved to the atoms
/// of the pattern.
#[derive(Debug)]
pub(crate) struct Compiled {
    pub(crate) query: Query,
    charges: Vec<(QueryAtomId, i8)>,
    hydrogens: Vec<(QueryAtomId, u8)>,
    bonds: Vec<(QueryAtomId, QueryAtomId, Order)>,
}

impl Compiled {
    /// Parses the pattern of `rule`.
    ///
    /// # Panics
    ///
    /// Panics if the pattern is not valid SMARTS, or if the rule names a
    /// class that the pattern does not have. The rules are constant tables,
    /// and a test compiles each table.
    pub(crate) fn new(rule: &Rule) -> Compiled {
        let name = rule.name;
        let pattern = rule
            .reaction
            .split(">>")
            .next()
            .expect("a split has at least one part");
        let query = smarts::parse(pattern)
            .unwrap_or_else(|error| panic!("the pattern of {name} is not valid: {error}"));
        let atom = |class: u32| {
            query
                .atoms()
                .find(|&atom| query.atom_class(atom) == Some(class))
                .unwrap_or_else(|| panic!("the pattern of {name} has no atom with class {class}"))
        };
        Compiled {
            charges: rule.charges.iter().map(|&(c, q)| (atom(c), q)).collect(),
            hydrogens: rule.hydrogens.iter().map(|&(c, h)| (atom(c), h)).collect(),
            bonds: rule
                .bonds
                .iter()
                .map(|&(a, b, order)| (atom(a), atom(b), order))
                .collect(),
            query,
        }
    }

    /// Returns the molecule of `target` with the changes of this rule made
    /// at `found`, a match of the pattern of this rule in `target`.
    ///
    /// The atoms keep their ids. Stereo is kept as
    /// [`MoleculeBuilder::append_with`] keeps it.
    ///
    /// If the rule gives a bond the order [`Order::Aromatic`], the aromatic
    /// bonds of the ring system of that bond get a new Kekulé form, because
    /// the stored form can have its double bonds in the wrong places for
    /// the changed atoms.
    ///
    /// Returns `None` if the changed ring system has no Kekulé form. The
    /// rule then does not apply at this match.
    pub(crate) fn apply(&self, target: &Target<'_>, found: &Match) -> Option<Molecule> {
        let molecule = target.molecule();
        let mut atoms: AtomMap<Atom> = molecule.atoms().map(|atom| *atom).collect();
        for &(atom, charge) in &self.charges {
            atoms[found[atom]].charge = charge;
        }
        for &(atom, hydrogens) in &self.hydrogens {
            atoms[found[atom]].hydrogens = Some(hydrogens);
        }

        let mut orders: BondMap<Option<Order>> = BondMap::new(molecule, None);
        // The ring systems that get a new Kekulé form.
        let mut reassigned: HashSet<RingSystemId> = HashSet::new();
        for &(a, b, order) in &self.bonds {
            let bond = molecule
                .bond_between(found[a], found[b])
                .expect("the pattern has a bond between the two atoms, so the match has one");
            orders[bond.id()] = Some(order);
            if order == Order::Aromatic {
                reassigned.extend(bond.ring_system().map(|system| system.id()));
            }
        }

        let mut builder = MoleculeBuilder::new();
        builder.append_with(
            molecule,
            |atom| Some(atoms[atom.id()]),
            |bond| {
                let (a, b) = bond.atoms();
                let in_reassigned = || {
                    target.is_aromatic_bond(a, b)
                        && bond
                            .ring_system()
                            .is_some_and(|system| reassigned.contains(&system.id()))
                };
                match orders[bond.id()] {
                    Some(Order::Single) => BondEdit::Order(BondOrder::Single),
                    Some(Order::Double) => BondEdit::Order(BondOrder::Double),
                    Some(Order::Triple) => BondEdit::Order(BondOrder::Triple),
                    Some(Order::Aromatic) => BondEdit::Aromatic(AromaticOrder::Open),
                    None if in_reassigned() => BondEdit::Aromatic(AromaticOrder::Open),
                    None => BondEdit::Keep,
                }
            },
        );
        // The build fails only if the open bonds have no Kekulé form.
        builder.build(Hydrogens::AsStated).ok()
    }
}
