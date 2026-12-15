//! Search in reactions: finds the places where a [`ReactionQuery`] occurs
//! in a [`Reaction`].
//!
//! A reaction match satisfies these rules:
//!
//! 1. Each template matches in one species of its role. A component group
//!    `(C.C)` is one template, so both of its parts match in one species.
//! 2. Two templates can match in the same species. They cannot share an
//!    atom.
//! 3. If a class is on a reactant template atom and on a product template
//!    atom, the two matched atoms have the same atom map. An atom with no
//!    atom map does not satisfy this rule.
//! 4. A class on only one side of the query constrains nothing. The classes
//!    of the agent templates are ignored.
//!
//! The search first finds every match of each template in each species of
//! its role, with the matcher of `mm-query`. It then joins the matches: it
//! takes one match for each template in turn, and backtracks when a match
//! breaks rule 2 or rule 3.

use mm_parse::smarts::{self, ReactionSmarts};
use mm_query::{Match, MatchOptions, Query, Target, Uniqueness};
use thiserror::Error;

use crate::{MapNumber, Reaction, Role};

/// A pattern to find in reactions: reactant, agent and product templates,
/// each a [`Query`].
///
/// The classes of the template atoms (`[C:1]`) state which reactant atom
/// becomes which product atom. See the [module documentation](self) for
/// the rules of a match.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReactionQuery {
    reactants: Vec<Query>,
    agents: Vec<Query>,
    products: Vec<Query>,
    /// The classes that are on a reactant template and on a product
    /// template, in ascending order.
    shared: Vec<MapNumber>,
}

/// The reason that a [`ReactionQuery`] could not be made.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum ReactionQueryError {
    #[error("two {0} template atoms have the class {1}")]
    DuplicateClass(Role, MapNumber),
}

/// The reason that a reaction SMARTS did not give a [`ReactionQuery`].
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum QueryParseError {
    #[error(transparent)]
    Smarts(#[from] smarts::Error),
    #[error(transparent)]
    Query(#[from] ReactionQueryError),
}

/// Returns the classes of the atoms of `templates`, in ascending order.
/// The class `:0` is not a class.
pub(crate) fn classes(templates: &[Query]) -> Vec<MapNumber> {
    let mut classes: Vec<MapNumber> = templates
        .iter()
        .flat_map(|template| {
            template
                .atoms()
                .filter_map(|atom| template.atom_class(atom).and_then(MapNumber::new))
        })
        .collect();
    classes.sort_unstable();
    classes
}

/// Returns the first value that occurs two times in the sorted `classes`.
pub(crate) fn duplicate(classes: &[MapNumber]) -> Option<MapNumber> {
    classes
        .windows(2)
        .find(|pair| pair[0] == pair[1])
        .map(|pair| pair[0])
}

impl ReactionQuery {
    /// Makes a reaction query from the templates of each role.
    ///
    /// # Errors
    ///
    /// Returns a [`ReactionQueryError`] if two reactant template atoms or
    /// two product template atoms have the same class.
    pub fn new(
        reactants: Vec<Query>,
        agents: Vec<Query>,
        products: Vec<Query>,
    ) -> Result<ReactionQuery, ReactionQueryError> {
        let before = classes(&reactants);
        let after = classes(&products);
        if let Some(class) = duplicate(&before) {
            return Err(ReactionQueryError::DuplicateClass(Role::Reactant, class));
        }
        if let Some(class) = duplicate(&after) {
            return Err(ReactionQueryError::DuplicateClass(Role::Product, class));
        }
        let shared = before
            .into_iter()
            .filter(|class| after.binary_search(class).is_ok())
            .collect();
        Ok(ReactionQuery {
            reactants,
            agents,
            products,
            shared,
        })
    }

    /// Parses a reaction SMARTS and makes a reaction query from it.
    ///
    /// ```
    /// use mm_rxn::{Reaction, ReactionQuery, ReactionTarget};
    ///
    /// // An alcohol carbon that becomes a bromide carbon.
    /// let query = ReactionQuery::parse("[C:1][OH]>>[C:1]Br")?;
    /// let reaction = Reaction::parse("[CH3:1][CH2:2]O.Br>>[CH3:1][CH2:2]Br.O")?;
    /// assert!(query.has_match(&ReactionTarget::new(&reaction)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns a [`QueryParseError`] if the input is not a valid reaction
    /// SMARTS, or if a class occurs two times on one side.
    pub fn parse(input: &str) -> Result<ReactionQuery, QueryParseError> {
        Ok(ReactionQuery::try_from(&smarts::parse_reaction(input)?)?)
    }

    /// Returns the reactant templates.
    pub fn reactants(&self) -> &[Query] {
        &self.reactants
    }

    /// Returns the agent templates.
    pub fn agents(&self) -> &[Query] {
        &self.agents
    }

    /// Returns the product templates.
    pub fn products(&self) -> &[Query] {
        &self.products
    }

    /// Returns the templates that have the role `role`.
    pub fn templates(&self, role: Role) -> &[Query] {
        match role {
            Role::Reactant => &self.reactants,
            Role::Agent => &self.agents,
            Role::Product => &self.products,
        }
    }

    /// Returns `true` if the query occurs in `target` at least one time.
    pub fn has_match(&self, target: &ReactionTarget<'_>) -> bool {
        self.matches(target).next().is_some()
    }

    /// Returns the occurrences of the query in `target`.
    ///
    /// Each occurrence is a different map from the template atoms to the
    /// atoms of the reaction. A symmetric template therefore gives more
    /// than one occurrence on the same atoms. A query with no templates
    /// has one occurrence in every reaction.
    ///
    /// The order of the occurrences is fixed for a query and a reaction:
    /// the first template varies slowest.
    pub fn matches(&self, target: &ReactionTarget<'_>) -> ReactionMatches {
        let levels = [Role::Reactant, Role::Product, Role::Agent]
            .into_iter()
            .flat_map(|role| {
                self.templates(role)
                    .iter()
                    .map(move |template| self.candidates(role, template, target))
            })
            .collect();
        ReactionMatches {
            levels,
            chosen: Vec::new(),
            next: 0,
            exhausted: false,
        }
    }

    /// Returns every match of `template` in the species of `target` that
    /// have the role `role`.
    fn candidates(&self, role: Role, template: &Query, target: &ReactionTarget<'_>) -> Level {
        // The template atoms that rule 3 constrains, with their classes.
        let constrained: Vec<_> = template
            .atoms()
            .filter_map(|atom| {
                let class = template.atom_class(atom).and_then(MapNumber::new)?;
                (role != Role::Agent && self.shared.binary_search(&class).is_ok())
                    .then_some((atom, class))
            })
            .collect();
        let options = MatchOptions {
            uniqueness: Uniqueness::Mapping,
            ..MatchOptions::default()
        };
        let species = target.reaction.species(role);
        let candidates = target
            .targets(role)
            .iter()
            .zip(species)
            .enumerate()
            .flat_map(|(index, (prepared, species))| {
                let constrained = &constrained;
                template
                    .matches(prepared, options)
                    .filter_map(move |found| {
                        let maps = constrained
                            .iter()
                            .map(|&(atom, class)| Some((class, species.map(found[atom])?)))
                            .collect::<Option<Vec<_>>>()?;
                        Some(Candidate {
                            species: index,
                            found,
                            maps,
                        })
                    })
            })
            .collect();
        Level { role, candidates }
    }
}

impl TryFrom<&ReactionSmarts> for ReactionQuery {
    type Error = ReactionQueryError;

    fn try_from(parsed: &ReactionSmarts) -> Result<ReactionQuery, ReactionQueryError> {
        ReactionQuery::new(
            parsed.reactants().to_vec(),
            parsed.agents().to_vec(),
            parsed.products().to_vec(),
        )
    }
}

/// A reaction prepared for search: a [`Target`] for each species.
#[derive(Debug, Clone)]
pub struct ReactionTarget<'r> {
    reaction: &'r Reaction,
    reactants: Vec<Target<'r>>,
    agents: Vec<Target<'r>>,
    products: Vec<Target<'r>>,
}

impl<'r> ReactionTarget<'r> {
    /// Prepares `reaction` for search.
    pub fn new(reaction: &'r Reaction) -> ReactionTarget<'r> {
        let targets = |role| {
            reaction
                .species(role)
                .iter()
                .map(|species| {
                    Target::new(species.molecule()).expect("a species has known hydrogen counts")
                })
                .collect()
        };
        ReactionTarget {
            reaction,
            reactants: targets(Role::Reactant),
            agents: targets(Role::Agent),
            products: targets(Role::Product),
        }
    }

    /// Returns the reaction.
    pub fn reaction(&self) -> &'r Reaction {
        self.reaction
    }

    fn targets(&self, role: Role) -> &[Target<'r>] {
        match role {
            Role::Reactant => &self.reactants,
            Role::Agent => &self.agents,
            Role::Product => &self.products,
        }
    }
}

/// The match of one template: the species that it matches in, and the
/// atom of that species for each template atom.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TemplateMatch {
    /// The position of the species in the list of its role.
    pub species: usize,
    pub found: Match,
}

/// One occurrence of a [`ReactionQuery`] in a reaction: a
/// [`TemplateMatch`] for each template.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReactionMatch {
    reactants: Vec<TemplateMatch>,
    agents: Vec<TemplateMatch>,
    products: Vec<TemplateMatch>,
}

impl ReactionMatch {
    /// Returns the match of each reactant template, in the order of the
    /// templates.
    pub fn reactants(&self) -> &[TemplateMatch] {
        &self.reactants
    }

    /// Returns the match of each agent template, in the order of the
    /// templates.
    pub fn agents(&self) -> &[TemplateMatch] {
        &self.agents
    }

    /// Returns the match of each product template, in the order of the
    /// templates.
    pub fn products(&self) -> &[TemplateMatch] {
        &self.products
    }
}

/// One match of a template, with the atom maps that rule 3 uses.
#[derive(Debug, Clone)]
struct Candidate {
    species: usize,
    found: Match,
    /// For each constrained template atom: its class and the atom map of
    /// the atom that it matches.
    maps: Vec<(MapNumber, MapNumber)>,
}

/// The matches of one template.
#[derive(Debug, Clone)]
struct Level {
    role: Role,
    candidates: Vec<Candidate>,
}

/// The iterator that [`ReactionQuery::matches`] returns.
#[derive(Debug, Clone)]
pub struct ReactionMatches {
    levels: Vec<Level>,
    /// The candidate that is selected at each level so far.
    chosen: Vec<usize>,
    /// The first candidate to try at the next level.
    next: usize,
    exhausted: bool,
}

impl ReactionMatches {
    /// Returns `true` if candidate `index` of level `depth` agrees with the
    /// candidates that are selected at the levels before it.
    fn fits(&self, depth: usize, index: usize) -> bool {
        let level = &self.levels[depth];
        let candidate = &level.candidates[index];
        self.levels.iter().zip(&self.chosen).all(|(earlier, &at)| {
            let other = &earlier.candidates[at];
            let shares_atom = earlier.role == level.role
                && other.species == candidate.species
                && candidate
                    .found
                    .atoms()
                    .iter()
                    .any(|atom| other.found.atoms().contains(atom));
            let maps_agree = candidate.maps.iter().all(|&(class, map)| {
                other
                    .maps
                    .iter()
                    .all(|&(bound, to)| bound != class || to == map)
            });
            !shares_atom && maps_agree
        })
    }

    /// Removes the last selected candidate. The search continues with the
    /// candidate after it.
    fn backtrack(&mut self) {
        match self.chosen.pop() {
            Some(index) => self.next = index + 1,
            None => self.exhausted = true,
        }
    }

    fn selected(&self, role: Role) -> Vec<TemplateMatch> {
        self.levels
            .iter()
            .zip(&self.chosen)
            .filter(|(level, _)| level.role == role)
            .map(|(level, &at)| {
                let candidate = &level.candidates[at];
                TemplateMatch {
                    species: candidate.species,
                    found: candidate.found.clone(),
                }
            })
            .collect()
    }
}

impl Iterator for ReactionMatches {
    type Item = ReactionMatch;

    fn next(&mut self) -> Option<ReactionMatch> {
        while !self.exhausted {
            let depth = self.chosen.len();
            if depth == self.levels.len() {
                let found = ReactionMatch {
                    reactants: self.selected(Role::Reactant),
                    agents: self.selected(Role::Agent),
                    products: self.selected(Role::Product),
                };
                self.backtrack();
                return Some(found);
            }
            let count = self.levels[depth].candidates.len();
            match (self.next..count).find(|&index| self.fits(depth, index)) {
                Some(index) => {
                    self.chosen.push(index);
                    self.next = 0;
                }
                None => self.backtrack(),
            }
        }
        None
    }
}
