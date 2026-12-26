//! Synthesis routes: the search for a way to make a molecule from the
//! molecules of a stock. See [`routes`].
//!
//! The search needs one thing from its data: the reactions that make a
//! molecule in one step. A [`StepSource`] gives them, each as a
//! [`RouteStep`]: the reaction and, if the source names it, a label such as
//! the name of a reaction. A [`ReactionLibrary`] is a step source of known
//! reactions, and a [`TransformSet`] is a step source that applies
//! transforms in the retrosynthetic direction. The label of each step stays
//! with the step in the [`Route`].
//!
//! The search space is an AND-OR graph. A molecule has a route if it is
//! in the [`Stock`], or if one of its steps has a route. A step has a
//! route if each of its reactants has a route. The agents of a step need
//! no route.
//!
//! A [`StepCost`] gives the [`Cost`] of each step, or says that the step is
//! not feasible. The cost of a route is the sum of the costs of its steps.
//! [`UnitCost`] gives each step the cost 1.

use std::cell::RefCell;
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::fmt;
use std::iter::Sum;
use std::ops::Add;
use std::rc::Rc;
use std::sync::Arc;

use mm_algo::components;
use mm_core::{CheckedMolecule, Element};
use mm_parse::smiles;
use thiserror::Error;

use crate::{Reaction, ReactionLibrary, Transform, TransformError};

/// One step of a route: a reaction, and the label that its source gives
/// it.
///
/// The label names the step for a reader or for a [`StepCost`], for
/// example the name of the reaction that gives the step. A source with no
/// names gives no label.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RouteStep {
    /// The reaction, in the forward direction.
    pub reaction: Reaction,
    /// The label, or `None` if the source gives no label.
    pub label: Option<Arc<str>>,
}

impl RouteStep {
    /// Returns the step of `reaction`, with no label.
    pub fn new(reaction: Reaction) -> RouteStep {
        RouteStep {
            reaction,
            label: None,
        }
    }

    /// Returns the step of `reaction`, with the label `label`.
    pub fn labelled(reaction: Reaction, label: impl Into<Arc<str>>) -> RouteStep {
        RouteStep {
            reaction,
            label: Some(label.into()),
        }
    }

    /// Returns the label, or `None` if the step has no label.
    pub fn label(&self) -> Option<&str> {
        self.label.as_deref()
    }
}

impl From<Reaction> for RouteStep {
    /// Returns the step of the reaction, with no label.
    fn from(reaction: Reaction) -> RouteStep {
        RouteStep::new(reaction)
    }
}

/// A source of the reactions that make a molecule in one step.
pub trait StepSource {
    /// Returns the steps whose reactions have `product` as a product.
    fn steps(&self, product: &CheckedMolecule) -> Vec<RouteStep>;
}

impl<S: StepSource + ?Sized> StepSource for &S {
    fn steps(&self, product: &CheckedMolecule) -> Vec<RouteStep> {
        (**self).steps(product)
    }
}

/// The steps of the first source, then the steps of the second source.
impl<A: StepSource, B: StepSource> StepSource for (A, B) {
    fn steps(&self, product: &CheckedMolecule) -> Vec<RouteStep> {
        let mut steps = self.0.steps(product);
        steps.extend(self.1.steps(product));
        steps
    }
}

/// The cost of a step or of a route: a finite number that is at least 1
/// for a step. A route of depth `d` therefore costs at least `d`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cost(f64);

impl Cost {
    /// The cost of a step that has no cost model.
    pub const ONE: Cost = Cost(1.0);

    /// The cost of a route with no steps.
    pub const ZERO: Cost = Cost(0.0);

    /// Returns the cost of a step with `value`, or `None` if `value` is not
    /// finite or is less than 1.
    pub fn of_step(value: f64) -> Option<Cost> {
        (value.is_finite() && value >= 1.0).then_some(Cost(value))
    }

    /// Returns the value of the cost.
    pub const fn value(self) -> f64 {
        self.0
    }
}

/// A cost is always finite, so equality is an equivalence relation.
impl Eq for Cost {}

impl PartialOrd for Cost {
    fn partial_cmp(&self, other: &Cost) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Cost {
    fn cmp(&self, other: &Cost) -> Ordering {
        self.0.total_cmp(&other.0)
    }
}

impl Add for Cost {
    type Output = Cost;

    fn add(self, other: Cost) -> Cost {
        Cost(self.0 + other.0)
    }
}

impl Sum for Cost {
    fn sum<I: Iterator<Item = Cost>>(costs: I) -> Cost {
        costs.fold(Cost::ZERO, Add::add)
    }
}

impl fmt::Display for Cost {
    /// Writes the value with two decimal places.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:.2}", self.0)
    }
}

/// A model of the cost of one step of a route.
pub trait StepCost {
    /// Returns the cost of `step`, or `None` if the step is not feasible.
    /// [`routes_with_cost`] does not use a step that is not feasible.
    fn cost(&self, step: &RouteStep) -> Option<Cost>;
}

impl<C: StepCost + ?Sized> StepCost for &C {
    fn cost(&self, step: &RouteStep) -> Option<Cost> {
        (**self).cost(step)
    }
}

/// The cost model that gives each step the cost [`Cost::ONE`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct UnitCost;

impl StepCost for UnitCost {
    fn cost(&self, _: &RouteStep) -> Option<Cost> {
        Some(Cost::ONE)
    }
}

/// The known reactions that have the molecule as a product.
impl StepSource for ReactionLibrary {
    fn steps(&self, product: &CheckedMolecule) -> Vec<RouteStep> {
        self.making(product)
            .map(|(_, reaction)| RouteStep::new(reaction.clone()))
            .collect()
    }
}

/// The reason that a [`TransformSet`] could not be made.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum TransformSetError {
    /// A transform for the retrosynthetic direction does not have exactly
    /// one reactant template. Such a transform starts from one molecule,
    /// the product of the step.
    #[error("transform {position} has {reactants} reactant templates and not one")]
    NotOneReactant {
        /// The position of the transform in the input.
        position: usize,
        /// The number of reactant templates of the transform.
        reactants: usize,
    },
    /// A transform in the forward direction cannot be reversed.
    #[error("transform {position} cannot be reversed: {source}")]
    NotReversible {
        /// The position of the transform in the input.
        position: usize,
        /// The reason that [`Transform::reversed`] refuses the transform.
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
    fn steps(&self, product: &CheckedMolecule) -> Vec<RouteStep> {
        self.transforms
            .iter()
            .flat_map(|transform| {
                transform
                    .run(&[product])
                    .expect("the transform has one reactant template")
                    .map(|outcome| RouteStep::new(outcome.into_reaction().reversed()))
                    .collect::<Vec<RouteStep>>()
            })
            .collect()
    }
}

/// The molecules that a route can start from.
///
/// A molecule is identified by its canonical SMILES, so the order of its
/// atoms does not matter. A stock can also include each small molecule
/// ([`Stock::with_small_molecules`]).
///
/// A salt in the stock also gives each of its components, because a
/// reaction has each ion as a separate species. For example, the stock
/// molecule `C[NH3+].[Cl-]` also gives `C[NH3+]` and `[Cl-]`.
#[derive(Debug, Clone, Default)]
pub struct Stock {
    keys: HashSet<String>,
    /// The components of the molecules of `keys` that have more than one
    /// component.
    parts: HashSet<String>,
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
    pub fn from_molecules<'a>(molecules: impl IntoIterator<Item = &'a CheckedMolecule>) -> Stock {
        let mut stock = Stock::new();
        for molecule in molecules {
            stock.add(molecule);
        }
        stock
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
    /// assert!(stock.contains(&smiles::molecule("CO")?));
    /// assert!(!stock.contains(&smiles::molecule("CCO")?));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_small_molecules(self, heavy_atoms: usize) -> Stock {
        Stock {
            small: Some(heavy_atoms),
            ..self
        }
    }

    /// Returns `true` if the stock has `molecule`, whose canonical SMILES is
    /// `key`: by its SMILES, or as a small molecule.
    fn has(&self, key: &str, molecule: &CheckedMolecule) -> bool {
        self.keys.contains(key)
            || self.parts.contains(key)
            || self.small.is_some_and(|limit| {
                molecule
                    .atoms()
                    .filter(|atom| !atom.is(Element::Hydrogen))
                    .count()
                    <= limit
            })
    }

    /// Adds `molecule` and, if it is a salt, each of its components. Returns
    /// `false` if `molecule` was already added.
    ///
    /// ```
    /// use mm_parse::smiles;
    /// use mm_rxn::Stock;
    ///
    /// let mut stock = Stock::new();
    /// assert!(stock.add(&smiles::molecule("Cl.NCc1ccccc1")?));
    /// assert!(stock.contains(&smiles::molecule("NCc1ccccc1")?));
    /// assert_eq!(stock.len(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn add(&mut self, molecule: &CheckedMolecule) -> bool {
        let components = components(molecule);
        if components.len() > 1 {
            self.parts.extend(
                components
                    .iter()
                    .map(|atoms| smiles::write_canonical(&molecule.fragment(atoms))),
            );
        }
        self.keys.insert(smiles::write_canonical(molecule))
    }

    /// Returns `true` if the stock has `molecule`.
    pub fn contains(&self, molecule: &CheckedMolecule) -> bool {
        self.has(&smiles::write_canonical(molecule), molecule)
    }

    /// Returns the number of molecules that were added by their SMILES.
    /// The small molecules of [`Stock::with_small_molecules`] and the
    /// components of a salt do not count.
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
    InStock(CheckedMolecule),
    /// A reaction makes the molecule, and each reactant of the reaction
    /// has its own route.
    Made {
        product: CheckedMolecule,
        /// The step that makes `product`, with its label.
        by: RouteStep,
        /// The cost of the step `by`.
        cost: Cost,
        /// The route of each reactant of `by`, in the order of the
        /// reactants.
        from: Vec<Route>,
    },
}

impl Route {
    /// Returns the molecule that the route makes.
    pub fn product(&self) -> &CheckedMolecule {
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
        self.steps()
            .into_iter()
            .map(|step| &step.reaction)
            .collect()
    }

    /// Returns the steps of the route, with their labels, in the order of
    /// [`reactions`](Self::reactions).
    pub fn steps(&self) -> Vec<&RouteStep> {
        match self {
            Route::InStock(_) => Vec::new(),
            Route::Made { by, from, .. } => from
                .iter()
                .flat_map(Route::steps)
                .chain(std::iter::once(by))
                .collect(),
        }
    }

    /// Returns the cost of the route: the sum of the costs of its steps. A
    /// molecule of the stock has the cost 0.
    pub fn cost(&self) -> Cost {
        match self {
            Route::InStock(_) => Cost::ZERO,
            Route::Made { cost, from, .. } => *cost + from.iter().map(Route::cost).sum(),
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
    pub fn starting_molecules(&self) -> Vec<&CheckedMolecule> {
        match self {
            Route::InStock(molecule) => vec![molecule],
            Route::Made { from, .. } => from.iter().flat_map(Route::starting_molecules).collect(),
        }
    }

    /// Writes the route as lines of text. Each level of the tree is
    /// indented by two more spaces.
    fn write(&self, f: &mut std::fmt::Formatter<'_>, indent: usize) -> std::fmt::Result {
        let name = smiles::write_canonical(self.product());
        match self {
            Route::InStock(_) => writeln!(f, "{:indent$}{name}  (in stock)", ""),
            Route::Made { by, from, .. } => {
                let label = by
                    .label()
                    .map(|label| format!("{label}: "))
                    .unwrap_or_default();
                writeln!(
                    f,
                    "{:indent$}{name}  (made by {label}{})",
                    "",
                    by.reaction.key()
                )?;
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

/// The limits of [`routes`] and [`routes_with_cost`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RouteOptions {
    /// The largest [`Route::depth`] of a route.
    pub max_depth: usize,
    /// The largest number of routes to return. The search also keeps at
    /// most this number of routes for each molecule in a route.
    pub max_routes: usize,
}

impl Default for RouteOptions {
    /// Returns the options with a largest depth of 4 and at most 10 routes.
    fn default() -> RouteOptions {
        RouteOptions {
            max_depth: 4,
            max_routes: 10,
        }
    }
}

/// The feasible steps of one molecule, each with its cost.
type Steps = Rc<[(RouteStep, Cost)]>;

/// The state of one search.
struct Search<'a, S, C> {
    source: &'a S,
    cost: &'a C,
    stock: &'a Stock,
    /// The largest number of routes that the search keeps for each
    /// molecule.
    limit: usize,
    /// The feasible steps of each molecule that was expanded, with their
    /// costs, by canonical SMILES. A list is shared, so that a recursive
    /// call can read the table while the caller uses a list.
    steps: RefCell<HashMap<String, Steps>>,
}

impl<S: StepSource, C: StepCost> Search<'_, S, C> {
    /// Returns the cheapest routes to `molecule` with a depth of at most
    /// `depth`, up to the limit, in order of cost. `path` has the molecules
    /// between the target and `molecule`. A route does not make a molecule
    /// from itself.
    fn solve(
        &self,
        molecule: &CheckedMolecule,
        depth: usize,
        path: &mut Vec<String>,
    ) -> Vec<Route> {
        let name = smiles::write_canonical(molecule);
        if self.stock.has(&name, molecule) {
            return vec![Route::InStock(molecule.clone())];
        }
        if depth == 0 || path.contains(&name) {
            return Vec::new();
        }
        let steps = Rc::clone(
            self.steps
                .borrow_mut()
                .entry(name.clone())
                .or_insert_with(|| {
                    self.source
                        .steps(molecule)
                        .into_iter()
                        .filter(|step| !step.reaction.reactants().is_empty())
                        .filter_map(|step| self.cost.cost(&step).map(|cost| (step, cost)))
                        .collect()
                }),
        );
        path.push(name);
        let mut routes = Vec::new();
        for (step, cost) in steps.iter() {
            // Every combination of one route for each reactant.
            let combinations = step.reaction.reactants().iter().try_fold(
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
                cost: *cost,
                from,
            }));
        }
        path.pop();
        // The sort is stable, so routes of equal cost stay in the order of
        // the steps of the source.
        routes.sort_by_key(Route::cost);
        routes.truncate(self.limit);
        routes
    }
}

/// Returns the routes that make `target` from the molecules of `stock`,
/// with the steps that `source` gives, each with the cost 1.
///
/// This is [`routes_with_cost`] with [`UnitCost`]. The routes are in
/// ascending order of their number of steps.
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
/// let acid = smiles::molecule("CC(=O)O")?;
/// let amine = smiles::molecule("NCC")?;
/// let stock = Stock::from_molecules([&acid, &amine]);
///
/// let target = smiles::molecule("CC(=O)NCC")?;
/// let found = routes(&target, &transforms, &stock, RouteOptions::default());
/// assert_eq!(found.len(), 1);
/// assert_eq!(found[0].reactions()[0].key(), "CC(=O)O.CCN>>CCNC(C)=O");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn routes<S: StepSource>(
    target: &CheckedMolecule,
    source: &S,
    stock: &Stock,
    options: RouteOptions,
) -> Vec<Route> {
    routes_with_cost(target, source, &UnitCost, stock, options)
}

/// Returns the cheapest routes that make `target` from the molecules of
/// `stock`, with the steps that `source` gives and the costs that `cost`
/// gives, in ascending order of [`Route::cost`].
///
/// A step that `cost` finds not feasible is not used. Routes of equal cost
/// are in ascending order of depth, then in the order of the steps of the
/// source. Each route is returned one time. A route does not make a
/// molecule from itself.
///
/// The search is a depth-first search that is repeated with a larger depth
/// limit, from 0 to `options.max_depth`. At each molecule it keeps the
/// cheapest `options.max_routes` routes. Each step costs at least 1, so a
/// route of depth `d` costs at least `d`. The search stops when it has
/// `options.max_routes` routes that cost no more than the next depth.
///
/// The result is empty if no route with the allowed depth exists. If
/// `target` is in the stock, the only route is [`Route::InStock`].
pub fn routes_with_cost<S: StepSource, C: StepCost>(
    target: &CheckedMolecule,
    source: &S,
    cost: &C,
    stock: &Stock,
    options: RouteOptions,
) -> Vec<Route> {
    let search = Search {
        source,
        cost,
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
        found.sort_by_key(Route::cost);
        found.truncate(options.max_routes);
        // A deeper route costs at least `depth + 1`.
        let bound = Cost(depth as f64 + 1.0);
        if found.len() == options.max_routes && found.iter().all(|route| route.cost() <= bound) {
            break;
        }
    }
    found
}
