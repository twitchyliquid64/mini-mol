//! Synthesis routes: the search for a way to make a molecule from the
//! molecules of a stock. See [`routes`].
//!
//! The search needs one thing from its data: the reactions that make a
//! molecule in one step. A [`StepSource`] gives them. A
//! [`ReactionLibrary`] is a step source of known reactions, and a
//! [`TransformSet`] is a step source that applies transforms in the
//! retrosynthetic direction.
//!
//! The search space is an AND-OR graph. A molecule has a route if it is
//! in the [`Stock`], or if one of its steps has a route. A step has a
//! route if each of its reactants has a route. The agents of a step need
//! no route.

use std::cell::RefCell;
use std::collections::{HashMap, HashSet};

use mm_core::{Element, Molecule, UnknownHydrogens};
use mm_parse::smiles;
use thiserror::Error;

use crate::{Reaction, ReactionLibrary, Transform, TransformError};

/// A source of the reactions that make a molecule in one step.
pub trait StepSource {
    /// Returns the reactions that have `product` as a product. The
    /// hydrogen count of each atom of `product` is known.
    fn steps(&self, product: &Molecule) -> Vec<Reaction>;
}

impl<S: StepSource + ?Sized> StepSource for &S {
    fn steps(&self, product: &Molecule) -> Vec<Reaction> {
        (**self).steps(product)
    }
}

/// The steps of the first source, then the steps of the second source.
impl<A: StepSource, B: StepSource> StepSource for (A, B) {
    fn steps(&self, product: &Molecule) -> Vec<Reaction> {
        let mut steps = self.0.steps(product);
        steps.extend(self.1.steps(product));
        steps
    }
}

/// The known reactions that have the molecule as a product.
impl StepSource for ReactionLibrary {
    fn steps(&self, product: &Molecule) -> Vec<Reaction> {
        self.making(product)
            .map(|found| found.map(|(_, reaction)| reaction.clone()).collect())
            .unwrap_or_default()
    }
}

/// The reason that a [`TransformSet`] could not be made.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum TransformSetError {
    /// A transform for the retrosynthetic direction starts from one
    /// molecule, the product of the step.
    #[error("transform {position} has {reactants} reactant templates and not one")]
    NotOneReactant { position: usize, reactants: usize },
    #[error("transform {position} cannot be reversed: {source}")]
    NotReversible {
        position: usize,
        source: TransformError,
    },
}

/// Transforms that are applied in the retrosynthetic direction: each one
/// has the product of a step as its only reactant template, and the
/// reactants of the step as its product templates.
#[derive(Debug, Clone, Default)]
pub struct TransformSet {
    transforms: Vec<Transform>,
}

impl TransformSet {
    /// Makes a set from transforms that are written in the retrosynthetic
    /// direction, as in `[C:1](=[O:2])[N:3]>>[C:1](=[O:2])O.[N:3]`.
    ///
    /// # Errors
    ///
    /// Returns [`TransformSetError::NotOneReactant`] if a transform does
    /// not have exactly one reactant template.
    pub fn retro(
        transforms: impl IntoIterator<Item = Transform>,
    ) -> Result<TransformSet, TransformSetError> {
        let transforms: Vec<Transform> = transforms.into_iter().collect();
        let wrong = transforms
            .iter()
            .enumerate()
            .find(|(_, transform)| transform.reactants().len() != 1);
        match wrong {
            Some((position, transform)) => Err(TransformSetError::NotOneReactant {
                position,
                reactants: transform.reactants().len(),
            }),
            None => Ok(TransformSet { transforms }),
        }
    }

    /// Makes a set from transforms that are written in the forward
    /// direction, as in `[C:1](=[O:2])O.[N:3]>>[C:1](=[O:2])[N:3]`. Each
    /// transform is reversed.
    ///
    /// # Errors
    ///
    /// Returns a [`TransformSetError`] if a transform cannot be reversed
    /// ([`Transform::reversed`]), or if it has more than one product
    /// template.
    pub fn forward<'a>(
        transforms: impl IntoIterator<Item = &'a Transform>,
    ) -> Result<TransformSet, TransformSetError> {
        let reversed = transforms
            .into_iter()
            .enumerate()
            .map(|(position, transform)| {
                transform
                    .reversed()
                    .map_err(|source| TransformSetError::NotReversible { position, source })
            })
            .collect::<Result<Vec<Transform>, TransformSetError>>()?;
        TransformSet::retro(reversed)
    }

    /// Returns the transforms, in the retrosynthetic direction.
    pub fn transforms(&self) -> &[Transform] {
        &self.transforms
    }
}

/// Each outcome of each transform on the molecule, as a forward reaction.
impl StepSource for TransformSet {
    fn steps(&self, product: &Molecule) -> Vec<Reaction> {
        self.transforms
            .iter()
            .flat_map(|transform| {
                transform
                    .run(&[product])
                    .expect("the transform has one reactant template and the counts are known")
                    .map(Reaction::reversed)
                    .collect::<Vec<Reaction>>()
            })
            .collect()
    }
}

/// The molecules that a route can start from.
///
/// A molecule is identified by its canonical SMILES, so the order of its
/// atoms does not matter. A stock can also include each small molecule
/// ([`Stock::with_small_molecules`]).
#[derive(Debug, Clone, Default)]
pub struct Stock {
    keys: HashSet<String>,
    /// The largest number of heavy atoms of a molecule that is in the
    /// stock without its canonical SMILES, if there is such a limit.
    small: Option<usize>,
}

impl Stock {
    /// Makes an empty stock.
    pub fn new() -> Stock {
        Stock::default()
    }

    /// Makes a stock from molecules.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if the hydrogen count of an atom of a
    /// molecule is not known.
    pub fn from_molecules<'a>(
        molecules: impl IntoIterator<Item = &'a Molecule>,
    ) -> Result<Stock, UnknownHydrogens> {
        let keys = molecules
            .into_iter()
            .map(smiles::write_canonical)
            .collect::<Result<HashSet<String>, UnknownHydrogens>>()?;
        Ok(Stock { keys, small: None })
    }

    /// Returns the stock with each molecule that has at most
    /// `heavy_atoms` atoms other than hydrogen added. Use this to treat
    /// simple reagents, such as methanol or ammonia, as available.
    ///
    /// ```
    /// use mm_parse::smiles;
    /// use mm_rxn::Stock;
    ///
    /// let stock = Stock::new().with_small_molecules(2);
    /// assert!(stock.contains(&smiles::parse("CO")?.into_molecule()));
    /// assert!(!stock.contains(&smiles::parse("CCO")?.into_molecule()));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_small_molecules(self, heavy_atoms: usize) -> Stock {
        Stock {
            small: Some(heavy_atoms),
            ..self
        }
    }

    /// Returns `true` if the stock has the molecule with the canonical
    /// SMILES `key`.
    fn has(&self, key: &str, molecule: &Molecule) -> bool {
        self.keys.contains(key)
            || self.small.is_some_and(|limit| {
                molecule
                    .atoms()
                    .filter(|atom| atom.element != Element::Hydrogen)
                    .count()
                    <= limit
            })
    }

    /// Adds `molecule`. Returns `false` if the stock already has it.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if the hydrogen count of an atom is not
    /// known.
    pub fn add(&mut self, molecule: &Molecule) -> Result<bool, UnknownHydrogens> {
        Ok(self.keys.insert(smiles::write_canonical(molecule)?))
    }

    /// Returns `true` if the stock has `molecule`. A molecule with an
    /// unknown hydrogen count is not in a stock.
    pub fn contains(&self, molecule: &Molecule) -> bool {
        smiles::write_canonical(molecule).is_ok_and(|key| self.has(&key, molecule))
    }

    /// Returns the number of molecules that were added by their SMILES.
    /// The small molecules of [`Stock::with_small_molecules`] do not
    /// count.
    pub fn len(&self) -> usize {
        self.keys.len()
    }

    /// Returns `true` if no molecules were added by their SMILES.
    pub fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }
}

/// A way to make a molecule from molecules of the stock: a tree of
/// reactions.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Route {
    /// The molecule is in the stock.
    InStock(Molecule),
    /// A reaction makes the molecule, and each reactant of the reaction
    /// has its own route.
    Made {
        product: Molecule,
        by: Reaction,
        /// The route of each reactant of `by`, in the order of the
        /// reactants.
        from: Vec<Route>,
    },
}

impl Route {
    /// Returns the molecule that the route makes.
    pub fn product(&self) -> &Molecule {
        match self {
            Route::InStock(molecule)
            | Route::Made {
                product: molecule, ..
            } => molecule,
        }
    }

    /// Returns the reactions of the route. The reaction that makes a
    /// molecule comes after the reactions that make its reactants.
    pub fn reactions(&self) -> Vec<&Reaction> {
        match self {
            Route::InStock(_) => Vec::new(),
            Route::Made { by, from, .. } => from
                .iter()
                .flat_map(Route::reactions)
                .chain(std::iter::once(by))
                .collect(),
        }
    }

    /// Returns the largest number of reactions between the product and a
    /// molecule of the stock. A molecule of the stock has the depth 0.
    pub fn depth(&self) -> usize {
        match self {
            Route::InStock(_) => 0,
            Route::Made { from, .. } => 1 + from.iter().map(Route::depth).max().unwrap_or(0),
        }
    }

    /// Returns the molecules of the stock that the route starts from, in
    /// the order of the tree. A molecule that the route uses two times is
    /// listed two times.
    pub fn starting_molecules(&self) -> Vec<&Molecule> {
        match self {
            Route::InStock(molecule) => vec![molecule],
            Route::Made { from, .. } => from.iter().flat_map(Route::starting_molecules).collect(),
        }
    }

    /// Writes the route as lines of text. Each level of the tree is
    /// indented by two more spaces.
    fn write(&self, f: &mut std::fmt::Formatter<'_>, indent: usize) -> std::fmt::Result {
        let name = key(self.product());
        match self {
            Route::InStock(_) => writeln!(f, "{:indent$}{name}  (in stock)", ""),
            Route::Made { by, from, .. } => {
                writeln!(f, "{:indent$}{name}  (made by {})", "", by.key())?;
                from.iter().try_for_each(|route| route.write(f, indent + 2))
            }
        }
    }
}

/// Writes the route as a tree: one line for each molecule, with the
/// canonical SMILES of the molecule and the reaction that makes it.
impl std::fmt::Display for Route {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.write(f, 0)
    }
}

/// The limits of [`routes`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RouteOptions {
    /// The largest [`Route::depth`] of a route.
    pub max_depth: usize,
    /// The largest number of routes to return. The search also keeps at
    /// most this number of routes for each molecule in a route.
    pub max_routes: usize,
}

impl Default for RouteOptions {
    /// A depth of 4 and 10 routes.
    fn default() -> RouteOptions {
        RouteOptions {
            max_depth: 4,
            max_routes: 10,
        }
    }
}

/// Returns the canonical SMILES of a molecule with known hydrogen counts.
fn key(molecule: &Molecule) -> String {
    smiles::write_canonical(molecule).expect("the hydrogen counts were checked")
}

/// The state of one search.
struct Search<'a, S> {
    source: &'a S,
    stock: &'a Stock,
    limit: usize,
    /// The steps of each molecule that was expanded, by canonical SMILES.
    steps: RefCell<HashMap<String, Vec<Reaction>>>,
}

impl<S: StepSource> Search<'_, S> {
    /// Returns the routes to `molecule` with a depth of at most `depth`,
    /// up to the limit. `path` has the molecules between the target and
    /// `molecule`. A route does not make a molecule from itself.
    fn solve(&self, molecule: &Molecule, depth: usize, path: &mut Vec<String>) -> Vec<Route> {
        let name = key(molecule);
        if self.stock.has(&name, molecule) {
            return vec![Route::InStock(molecule.clone())];
        }
        if depth == 0 || path.contains(&name) {
            return Vec::new();
        }
        let steps = self
            .steps
            .borrow_mut()
            .entry(name.clone())
            .or_insert_with(|| self.source.steps(molecule))
            .clone();
        path.push(name);
        let mut routes = Vec::new();
        for step in steps
            .into_iter()
            .filter(|step| !step.reactants().is_empty())
        {
            // Every combination of one route for each reactant.
            let combinations = step.reactants().iter().try_fold(
                vec![Vec::new()],
                |combinations: Vec<Vec<Route>>, reactant| {
                    let options = self.solve(reactant.molecule(), depth - 1, path);
                    let joined: Vec<Vec<Route>> = combinations
                        .iter()
                        .flat_map(|chosen| {
                            options
                                .iter()
                                .map(move |option| chosen.iter().chain([option]).cloned().collect())
                        })
                        .take(self.limit)
                        .collect();
                    (!joined.is_empty()).then_some(joined)
                },
            );
            routes.extend(combinations.into_iter().flatten().map(|from| Route::Made {
                product: molecule.clone(),
                by: step.clone(),
                from,
            }));
            if routes.len() >= self.limit {
                break;
            }
        }
        path.pop();
        routes.truncate(self.limit);
        routes
    }
}

/// Returns the routes that make `target` from the molecules of `stock`,
/// with the steps that `source` gives.
///
/// The search is a depth-first search that is repeated with a larger
/// depth limit, from 0 to `options.max_depth`. The routes are therefore in
/// ascending order of [`Route::depth`]. Routes with the same depth are in
/// the order of the steps of the source. Each route is returned one time.
/// A route does not make a molecule from itself.
///
/// The result is empty if no route with the allowed depth exists. If
/// `target` is in the stock, the only route is [`Route::InStock`].
///
/// ```
/// use mm_parse::smiles;
/// use mm_rxn::{RouteOptions, Stock, Transform, TransformSet, routes};
///
/// let amide = Transform::parse("[C:1](=[O:2])[NX3:3]>>[C:1](=[O:2])O.[N:3]")?;
/// let transforms = TransformSet::retro([amide])?;
/// let acid = smiles::parse("CC(=O)O")?.into_molecule();
/// let amine = smiles::parse("NCC")?.into_molecule();
/// let stock = Stock::from_molecules([&acid, &amine])?;
///
/// let target = smiles::parse("CC(=O)NCC")?.into_molecule();
/// let found = routes(&target, &transforms, &stock, RouteOptions::default())?;
/// assert_eq!(found.len(), 1);
/// assert_eq!(found[0].reactions()[0].key(), "CC(=O)O.CCN>>CCNC(C)=O");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the hydrogen count of an atom of
/// `target` is not known.
pub fn routes<S: StepSource>(
    target: &Molecule,
    source: &S,
    stock: &Stock,
    options: RouteOptions,
) -> Result<Vec<Route>, UnknownHydrogens> {
    target.check_hydrogens()?;
    let search = Search {
        source,
        stock,
        limit: options.max_routes,
        steps: RefCell::new(HashMap::new()),
    };
    let mut found: Vec<Route> = Vec::new();
    for depth in 0..=options.max_depth {
        let deeper: Vec<Route> = search
            .solve(target, depth, &mut Vec::new())
            .into_iter()
            .filter(|route| route.depth() == depth && !found.contains(route))
            .collect();
        found.extend(deeper);
        if found.len() >= options.max_routes {
            break;
        }
    }
    found.truncate(options.max_routes);
    Ok(found)
}
