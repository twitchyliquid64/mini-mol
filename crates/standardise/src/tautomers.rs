//! Enumerates the tautomers of a molecule: [`tautomers`].

use std::collections::{BTreeMap, HashSet};
use std::sync::{Arc, LazyLock};

use mm_core::{
    AromaticOrder, Atom, AtomId, AtomMap, BondEdit, BondMap, BondOrder, Hydrogens, Molecule,
    MoleculeBuilder, RingSystemId, UnknownHydrogens,
};
use mm_parse::{smarts, smiles};
use mm_query::{
    AtomPrimitive, BondPrimitive, Expr, Match, MatchOptions, Query, QueryBuilder, Target,
    Uniqueness,
};

use crate::StandardiseOptions;
use crate::data::tautomers::{TRANSFORMS, Transform};
use crate::score::tautomer_score;

/// The transforms of [`TRANSFORMS`], in the same order.
static COMPILED: LazyLock<Vec<Compiled>> =
    LazyLock::new(|| TRANSFORMS.iter().map(Compiled::new).collect());

/// A [`Transform`] with its pattern parsed.
#[derive(Debug)]
struct Compiled {
    /// The pattern. An aromatic bond of a molecule matches a single bond
    /// and a double bond of the pattern.
    query: Query,
    /// The order of each bond of the pattern, as the pattern writes it.
    written: Vec<BondOrder>,
    /// The new order of each bond of the pattern. `None` if each single
    /// bond becomes a double bond and each double bond becomes a single
    /// bond.
    orders: Option<Vec<BondOrder>>,
    /// The change of the charge of each atom of the pattern. Empty if no
    /// charge changes.
    charges: Vec<i8>,
}

impl Compiled {
    /// Parses `transform`.
    ///
    /// # Panics
    ///
    /// Panics if the pattern is not valid SMARTS, or if the bonds or the
    /// charges are not valid. The transforms are a constant table, and a
    /// test compiles the table.
    fn new(transform: &Transform) -> Compiled {
        let name = transform.name;
        let query = smarts::parse(transform.pattern)
            .unwrap_or_else(|error| panic!("the pattern of {name} is not valid: {error}"));
        let orders: Vec<BondOrder> = transform
            .bonds
            .chars()
            .map(|symbol| match symbol {
                '-' => BondOrder::Single,
                '=' => BondOrder::Double,
                '#' => BondOrder::Triple,
                other => panic!("{name} has the bond symbol {other}"),
            })
            .collect();
        let charges: Vec<i8> = transform
            .charges
            .chars()
            .map(|symbol| match symbol {
                '+' => 1,
                '0' => 0,
                '-' => -1,
                other => panic!("{name} has the charge symbol {other}"),
            })
            .collect();
        assert!(
            orders.is_empty() || orders.len() == query.bonds().len(),
            "{name} does not give an order to each bond"
        );
        assert!(
            charges.len() <= query.len(),
            "{name} gives a charge to an atom that the pattern does not have"
        );
        Compiled {
            written: query
                .bonds()
                .map(|bond| written_order(query.bond_expr(bond)))
                .collect(),
            query: with_kekule_bonds(&query),
            orders: (!orders.is_empty()).then_some(orders),
            charges,
        }
    }

    /// Returns the molecule of `target` with a hydrogen moved from the
    /// first atom of `found` to the last atom, and the bonds of `found`
    /// changed. `found` is a match of the pattern of this transform in
    /// `target`.
    ///
    /// The atoms keep their ids. In each ring system that contains an atom
    /// of `found`, the aromatic bonds that are not in `found` get a new
    /// Kekulé form, because the hydrogen counts of the atoms changed.
    ///
    /// Returns `None` if the transform does not apply at this match:
    ///
    /// - The first atom has no implicit hydrogen.
    /// - A changed ring system has no Kekulé form.
    /// - The valence of an atom changes. For example, an aromatic nitrogen
    ///   with a hydrogen cannot get a second hydrogen.
    /// - An atom with one double bond or none gets a second double bond.
    ///   An atom of an aromatic ring that loses its hydrogen cannot get a
    ///   double bond outside the ring.
    ///
    /// A transform that states bond orders or charges can change the
    /// valence and the number of double bonds of the atoms of `found`.
    fn apply(&self, target: &Target<'_>, found: &Match) -> Option<Molecule> {
        let molecule = target.molecule();
        let path = found.atoms();
        let (&first, &last) = (path.first()?, path.last()?);

        let mut atoms: AtomMap<Atom> = molecule.atoms().map(|atom| *atom).collect();
        atoms[first].hydrogens = Some(atoms[first].hydrogens?.checked_sub(1)?);
        atoms[last].hydrogens = Some(atoms[last].hydrogens?.checked_add(1)?);
        for (&atom, &change) in path.iter().zip(&self.charges) {
            atoms[atom].charge = atoms[atom].charge.checked_add(change)?;
        }

        let mut edits: BondMap<Option<BondEdit>> = BondMap::new(molecule, None);
        for (index, &id) in found.bonds().iter().enumerate() {
            let (a, b) = molecule.bond(id).atoms();
            let aromatic = target.is_aromatic_bond(a, b);
            edits[id] = Some(match &self.orders {
                // RDKit assigns the Kekulé form of an aromatic ring again
                // after it sets the stated orders.
                Some(_) if aromatic => BondEdit::Aromatic(AromaticOrder::Open),
                Some(orders) => BondEdit::Order(orders[index]),
                // Each single bond becomes a double bond and each double
                // bond becomes a single bond. For an aromatic bond, the
                // order that the pattern writes is its order in one Kekulé
                // form of the ring.
                None => BondEdit::Order(match self.written[index] {
                    BondOrder::Single => BondOrder::Double,
                    BondOrder::Double => BondOrder::Single,
                    other => other,
                }),
            });
        }
        let changed: HashSet<RingSystemId> = path
            .iter()
            .flat_map(|&atom| molecule.atom(atom).ring_systems())
            .map(|system| system.id())
            .collect();

        let mut builder = MoleculeBuilder::new();
        builder.append_with(
            molecule,
            |atom| Some(atoms[atom.id()]),
            |bond| {
                let (a, b) = bond.atoms();
                let reassigned = || {
                    target.is_aromatic_bond(a, b)
                        && bond
                            .ring_system()
                            .is_some_and(|system| changed.contains(&system.id()))
                };
                match edits[bond.id()] {
                    Some(edit) => edit,
                    None if reassigned() => BondEdit::Aromatic(AromaticOrder::Open),
                    None => BondEdit::Keep,
                }
            },
        );
        // The build fails only if the open bonds have no Kekulé form.
        let product = builder.build(Hydrogens::AsStated).ok()?;

        let valence = |of: &Molecule, id: AtomId| {
            let atom = of.atom(id);
            u16::from(atom.bond_sum()) + u16::from(atom.hydrogens.unwrap_or(0))
        };
        let double_bonds = |of: &Molecule, id: AtomId| {
            of.atom(id)
                .bonds()
                .filter(|(bond, _)| bond.order() == BondOrder::Double)
                .count()
        };
        let states_changes = self.orders.is_some() || !self.charges.is_empty();
        molecule
            .atoms()
            .map(|atom| atom.id())
            .filter(|id| !(states_changes && path.contains(id)))
            .all(|id| {
                valence(molecule, id) == valence(&product, id)
                    && double_bonds(&product, id) <= double_bonds(molecule, id).max(1)
            })
            .then_some(product)
    }
}

/// Returns the order of a bond as a pattern writes it: double for `=`,
/// triple for `#`, and single for every other bond.
fn written_order(expr: &Expr<BondPrimitive>) -> BondOrder {
    let has = |primitive: BondPrimitive| {
        let mut found = false;
        expr.evaluate(&mut |&p| {
            found |= p == primitive;
            false
        });
        found
    };
    if has(BondPrimitive::Triple) {
        BondOrder::Triple
    } else if has(BondPrimitive::Double) {
        BondOrder::Double
    } else {
        BondOrder::Single
    }
}

/// Returns a copy of `query` in which an aromatic bond of a molecule also
/// matches `-` and `=`.
///
/// RDKit tests the patterns on a Kekulé form, in which each bond of an
/// aromatic ring is a single bond or a double bond. A molecule has more
/// than one Kekulé form, and the transforms must not depend on the form
/// that is stored. A transform that is not possible gives a molecule with
/// no Kekulé form, and [`Compiled::apply`] rejects it.
fn with_kekule_bonds(query: &Query) -> Query {
    let mut builder = QueryBuilder::new();
    let atoms: Vec<_> = query
        .atoms()
        .map(|atom| builder.add_atom(atom_with_kekule_bonds(query.atom_expr(atom))))
        .collect();
    for bond in query.bonds() {
        let (a, b) = query.bond_atoms(bond);
        builder
            .add_bond(
                atoms[a.index()],
                atoms[b.index()],
                bond_with_kekule_bonds(query.bond_expr(bond)),
            )
            .expect("the bond was in a valid query");
    }
    builder.build()
}

/// Applies [`with_kekule_bonds`] to each recursive pattern of `expr`.
fn atom_with_kekule_bonds(expr: &Expr<AtomPrimitive>) -> Expr<AtomPrimitive> {
    let all = |items: &[Expr<AtomPrimitive>]| items.iter().map(atom_with_kekule_bonds).collect();
    match expr {
        Expr::Primitive(AtomPrimitive::Recursive(inner)) => {
            AtomPrimitive::Recursive(Arc::new(with_kekule_bonds(inner))).into()
        }
        Expr::Primitive(other) => other.clone().into(),
        Expr::Not(inner) => atom_with_kekule_bonds(inner).negated(),
        Expr::And(items) => Expr::And(all(items)),
        Expr::Or(items) => Expr::Or(all(items)),
    }
}

/// Returns `expr` with each `-` and each `=` changed so that it also
/// matches an aromatic bond.
fn bond_with_kekule_bonds(expr: &Expr<BondPrimitive>) -> Expr<BondPrimitive> {
    let all = |items: &[Expr<BondPrimitive>]| items.iter().map(bond_with_kekule_bonds).collect();
    match expr {
        Expr::Primitive(order @ (BondPrimitive::Single | BondPrimitive::Double)) => {
            Expr::Or(vec![(*order).into(), BondPrimitive::Aromatic.into()])
        }
        Expr::Primitive(other) => (*other).into(),
        Expr::Not(inner) => bond_with_kekule_bonds(inner).negated(),
        Expr::And(items) => Expr::And(all(items)),
        Expr::Or(items) => Expr::Or(all(items)),
    }
}

/// How the search of [`tautomers`] ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TautomerSearch {
    /// The search found every tautomer that the transforms give.
    Complete,
    /// The search stopped at [`StandardiseOptions::max_tautomers`]. The
    /// molecule can have more tautomers.
    TautomerLimit,
    /// The search stopped at [`StandardiseOptions::max_transforms`]. The
    /// molecule can have more tautomers.
    TransformLimit,
}

/// The result of [`tautomers`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Tautomers {
    molecules: Vec<Molecule>,
    /// The score of each molecule of `molecules`.
    scores: Vec<i32>,
    /// The position of the canonical tautomer in `molecules`.
    canonical: usize,
    search: TautomerSearch,
}

impl Tautomers {
    /// Returns the tautomers, in the order of their canonical SMILES. The
    /// list has at least one molecule. The atoms of each tautomer have the
    /// ids of the atoms of the input.
    pub fn molecules(&self) -> &[Molecule] {
        &self.molecules
    }

    /// Returns the tautomers, as [`molecules`](Self::molecules) does.
    pub fn into_molecules(self) -> Vec<Molecule> {
        self.molecules
    }

    /// Returns the score of each tautomer ([`tautomer_score`]), in the
    /// order of [`molecules`](Self::molecules).
    pub fn scores(&self) -> &[i32] {
        &self.scores
    }

    /// Returns the canonical tautomer: the tautomer with the highest
    /// score. If two tautomers have the highest score, the tautomer with
    /// more stereo configurations is selected, and then the tautomer
    /// whose canonical SMILES sorts first.
    ///
    /// If the search stopped at a limit, the result is the best of the
    /// tautomers that were found. It can depend on the tautomer that the
    /// search started from.
    pub fn canonical(&self) -> &Molecule {
        &self.molecules[self.canonical]
    }

    /// Returns how the search ended. If the result is not
    /// [`TautomerSearch::Complete`], the list does not have every tautomer.
    pub fn search(&self) -> TautomerSearch {
        self.search
    }
}

/// The state of the search of [`tautomers`]. The search does not use the
/// stereo configurations, so its molecules have none.
struct Search {
    /// The tautomers that were found, by canonical SMILES.
    found: BTreeMap<String, Molecule>,
    /// The first and the last atom of each transform that was applied.
    moved: AtomMap<bool>,
    /// The bonds of each transform that was applied.
    changed: BondMap<bool>,
    /// The number of pairs of a tautomer and a transform that matches it.
    transforms: usize,
}

impl Search {
    /// Applies every transform at every match to the tautomer with the
    /// SMILES `name`, and adds the results that are new. Returns the SMILES
    /// of the new tautomers.
    ///
    /// # Errors
    ///
    /// Returns the limit that the search reached.
    fn expand(
        &mut self,
        name: &str,
        options: StandardiseOptions,
    ) -> Result<Vec<String>, TautomerSearch> {
        let current = self.found[name].clone();
        let target = Target::new(current.as_checked().expect("the hydrogen counts are known"));
        // Two maps to the same atoms can move the hydrogen in two
        // directions, so every map is tried.
        let every_map = MatchOptions {
            uniqueness: Uniqueness::Mapping,
            ..MatchOptions::default()
        };
        let mut new = Vec::new();
        for transform in COMPILED.iter() {
            let matches: Vec<Match> = transform.query.matches(&target, every_map).collect();
            if matches.is_empty() {
                continue;
            }
            self.transforms += 1;
            for found in &matches {
                if self.transforms >= options.max_transforms {
                    return Err(TautomerSearch::TransformLimit);
                }
                if self.found.len() >= options.max_tautomers {
                    return Err(TautomerSearch::TautomerLimit);
                }
                let Some(product) = transform.apply(&target, found) else {
                    continue;
                };
                let ends = [found.atoms().first(), found.atoms().last()];
                for &atom in ends.into_iter().flatten() {
                    self.moved[atom] = true;
                }
                for &bond in found.bonds() {
                    self.changed[bond] = true;
                }
                let name = smiles::write_canonical(
                    product.as_checked().expect("the hydrogen counts are known"),
                );
                if !self.found.contains_key(&name) {
                    self.found.insert(name.clone(), product);
                    new.push(name);
                }
            }
        }
        Ok(new)
    }
}

/// Returns the tautomers of `molecule`: the molecules that differ from it
/// in the position of a hydrogen and of the double bonds. This is
/// `TautomerEnumerator.Enumerate` of RDKit, with its transforms.
///
/// A transform is a pattern of a path of atoms. A hydrogen moves from the
/// first atom of the path to the last atom, and each single bond of the
/// path becomes a double bond and each double bond a single bond. For
/// example, `CC(=O)C` gives `CC(O)=C`, and `O=c1cccc[nH]1` gives
/// `Oc1ccccn1`. Some transforms state the new bond orders and change
/// charges.
///
/// The search starts from `molecule`. It applies every transform at every
/// match to every tautomer that it finds, until it finds no new tautomer.
/// The result has `molecule` itself. The search stops early at
/// [`StandardiseOptions::max_tautomers`] tautomers or
/// [`StandardiseOptions::max_transforms`] transforms, and
/// [`Tautomers::search`] then reports the limit.
///
/// Stereo: a tetrahedral centre loses its chirality in every tautomer if a
/// transform moves a hydrogen from it or to it. A double bond loses its
/// geometry in every tautomer if it is in the path of a transform. This is
/// the default of RDKit. The other configurations are kept.
///
/// There are differences from RDKit:
///
/// - RDKit tests each pattern on one Kekulé form of the tautomer. In this
///   function, an aromatic bond matches a single bond and a double bond of a pattern,
///   so the result does not depend on a Kekulé form. The result can have
///   tautomers that RDKit does not find.
/// - The patterns have aromatic and aliphatic atoms. This function uses
///   Hückel's rule for aromaticity, and RDKit uses a different model. A
///   transform can therefore apply in one toolkit and not in the other.
///
/// Plain hydrogen atoms become hydrogen counts.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn tautomers(
    molecule: &Molecule,
    options: StandardiseOptions,
) -> Result<Tautomers, UnknownHydrogens> {
    let folded = molecule.fold_hydrogens()?.into_molecule();
    let start = folded.without_stereo(|_| true, |_| true);
    let name = smiles::write_canonical(start.as_checked().expect("the hydrogen counts are known"));
    let mut search = Search {
        moved: AtomMap::new(&start, false),
        changed: BondMap::new(&start, false),
        found: BTreeMap::from([(name.clone(), start)]),
        transforms: 0,
    };

    // Each round expands the tautomers that the round before found, in the
    // order of their SMILES.
    let mut round = vec![name];
    let mut ended = TautomerSearch::Complete;
    'search: while !round.is_empty() {
        let mut next = Vec::new();
        for name in &round {
            match search.expand(name, options) {
                Ok(new) => next.extend(new),
                Err(limit) => {
                    ended = limit;
                    break 'search;
                }
            }
        }
        next.sort();
        round = next;
    }

    let mut molecules: Vec<(String, Molecule)> = search
        .found
        .values()
        .map(|tautomer| {
            let with_stereo = with_stereo_of(&folded, tautomer)
                .without_stereo(|atom| search.moved[atom], |bond| search.changed[bond]);
            let name = smiles::write_canonical(
                with_stereo
                    .as_checked()
                    .expect("the hydrogen counts are known"),
            );
            (name, with_stereo)
        })
        .collect();
    molecules.sort_by(|(a, _), (b, _)| a.cmp(b));
    let molecules: Vec<Molecule> = molecules
        .into_iter()
        .map(|(_, molecule)| molecule)
        .collect();
    let scores: Vec<i32> = molecules
        .iter()
        .map(|tautomer| tautomer_score(tautomer).expect("the hydrogen counts are known"))
        .collect();
    // Select the tautomer with the highest score. If two scores are equal,
    // select the tautomer with more stereo configurations. The tautomers
    // are in the order of their SMILES, and `rev` makes `max_by_key` return
    // the first of two equal tautomers.
    let canonical = molecules
        .iter()
        .zip(&scores)
        .map(|(tautomer, &score)| (score, stereo_count(tautomer)))
        .enumerate()
        .rev()
        .max_by_key(|&(_, key)| key)
        .map_or(0, |(index, _)| index);
    Ok(Tautomers {
        molecules,
        scores,
        canonical,
        search: ended,
    })
}

/// Returns the number of stereo configurations of `molecule`: the centres
/// and the double bonds.
fn stereo_count(molecule: &Molecule) -> usize {
    let double_bonds = molecule
        .bonds()
        .filter(|bond| bond.stereo().is_some())
        .count();
    molecule.stereocentres().len() + double_bonds
}

/// Returns the canonical tautomer of `molecule`: the tautomer with the
/// highest [`tautomer_score`]. This is `TautomerEnumerator.Canonicalize` of
/// RDKit.
///
/// The result is [`Tautomers::canonical`] of [`tautomers`], which
/// describes the search, the stereo and the selection. Use [`tautomers`]
/// to know whether the search reached a limit.
///
/// There are differences from RDKit, in addition to those of
/// [`tautomers`] and [`tautomer_score`]: if two tautomers have the same
/// score and the same number of stereo configurations, the canonical
/// SMILES of mini-mol selects one. RDKit uses its own canonical SMILES,
/// which is a different string.
///
/// The canonical tautomer of a tautomer of `molecule` is not always the
/// canonical tautomer of `molecule`. Some transforms of RDKit have no
/// reverse, so two tautomers of one molecule can have different sets of
/// tautomers.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn canonical_tautomer(
    molecule: &Molecule,
    options: StandardiseOptions,
) -> Result<Molecule, UnknownHydrogens> {
    Ok(tautomers(molecule, options)?.canonical().clone())
}

/// Returns `tautomer` with the stereo configurations of `source` that are
/// still valid. `tautomer` has the atoms and the bonds of `source` with
/// other hydrogen counts, charges and bond orders.
fn with_stereo_of(source: &Molecule, tautomer: &Molecule) -> Molecule {
    let mut builder = MoleculeBuilder::new();
    builder.append_with(
        source,
        |atom| Some(*tautomer.atom(atom.id())),
        |bond| BondEdit::Order(tautomer.bond(bond.id()).order()),
    );
    builder
        .build(Hydrogens::AsStated)
        .expect("the atoms and the bonds are those of a valid molecule")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn found(input: &str, options: StandardiseOptions) -> Tautomers {
        let molecule = smiles::parse(input).unwrap().into_molecule();
        tautomers(&molecule, options).unwrap()
    }

    fn names(input: &str) -> Vec<String> {
        found(input, StandardiseOptions::default())
            .molecules()
            .iter()
            .map(|tautomer| smiles::write_canonical(tautomer.as_checked().unwrap()))
            .collect()
    }

    #[test]
    fn every_transform_is_valid() {
        assert_eq!(COMPILED.len(), TRANSFORMS.len());
    }

    #[test]
    fn a_ketone_has_its_enol() {
        assert_eq!(names("CC(C)=O"), ["C=C(C)O", "CC(C)=O"]);
    }

    #[test]
    fn a_molecule_with_no_match_has_one_tautomer() {
        assert_eq!(names("CCO"), ["CCO"]);
        assert_eq!(names(""), [""]);
    }

    #[test]
    fn a_hydrogen_moves_between_the_nitrogens_of_an_aromatic_ring() {
        assert_eq!(names("Cc1c[nH]cn1"), ["Cc1c[nH]cn1", "Cc1cnc[nH]1"]);
    }

    #[test]
    fn a_pattern_matches_each_kekule_form() {
        // The hydrogen of the hydroxyl group can move to each of the two
        // carbons beside it. Each move needs another Kekulé form.
        let all = names("Oc1cccnc1");
        assert!(all.contains(&"O=C1C=CC=NC1".to_owned()), "{all:?}");
        assert!(all.contains(&"O=C1C=NC=CC1".to_owned()), "{all:?}");
    }

    #[test]
    fn an_atom_does_not_get_a_second_double_bond() {
        let all = names("Cc1cc(=O)n([nH]1)-c1ccccc1");
        assert_eq!(all.len(), 3, "{all:?}");
        assert!(all.iter().all(|name| !name.contains("=C=")), "{all:?}");
    }

    #[test]
    fn a_centre_that_loses_its_hydrogen_loses_its_chirality_in_every_tautomer() {
        let all = names("C[C@H](N)C(=O)C");
        assert!(all.contains(&"CC(=O)C(C)N".to_owned()), "{all:?}");
        assert!(all.iter().all(|name| !name.contains('@')), "{all:?}");
    }

    #[test]
    fn a_centre_that_no_transform_changes_keeps_its_chirality() {
        let all = names("C[C@H](F)CC(C)=O");
        assert!(all.len() > 1, "{all:?}");
        assert!(all.iter().all(|name| name.contains('@')), "{all:?}");
    }

    #[test]
    fn a_double_bond_in_a_path_loses_its_geometry_in_every_tautomer() {
        let all = names("C/C=C/C(C)=O");
        assert!(all.contains(&"CC=CC(C)=O".to_owned()), "{all:?}");
        assert!(
            all.iter().all(|name| !name.contains(['/', '\\'])),
            "{all:?}"
        );
    }

    #[test]
    fn the_search_reports_the_limit_that_it_reached() {
        let guanine = "Nc1nc2[nH]cnc2c(=O)[nH]1";
        let all = found(guanine, StandardiseOptions::default());
        assert_eq!(all.search(), TautomerSearch::Complete);
        assert_eq!(all.molecules().len(), 15);

        let few = StandardiseOptions {
            max_tautomers: 4,
            ..StandardiseOptions::default()
        };
        let some = found(guanine, few);
        assert_eq!(some.search(), TautomerSearch::TautomerLimit);
        assert_eq!(some.molecules().len(), 4);

        let few = StandardiseOptions {
            max_transforms: 2,
            ..StandardiseOptions::default()
        };
        assert_eq!(found(guanine, few).search(), TautomerSearch::TransformLimit);
    }

    #[test]
    fn the_atoms_keep_their_ids() {
        let all = found("O=c1cccc[nH]1", StandardiseOptions::default());
        assert_eq!(all.molecules().len(), 3);
        for tautomer in all.molecules() {
            let first = tautomer.atoms().next().unwrap();
            assert_eq!(first.element, mm_core::Element::Oxygen);
        }
    }
}
