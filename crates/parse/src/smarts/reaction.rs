//! Reaction SMARTS: `reactants>agents>products`, as in
//! `[C:1](=O)[OH].[N:2]>>[C:1](=O)[N:2]`.

use mm_query::Query;
use nom::{Parser, character::complete::char, multi::separated_list1, sequence::delimited};

use super::{End, Error, ErrorKind, Parsed, complete, fail, pattern};

/// A reaction SMARTS: the reactant, agent and product templates, each a
/// [`Query`].
///
/// Each part of the reaction is a list of components with `.` between
/// them. Each component is one template. A component group `(...)` makes
/// one template from a pattern that contains dots, as in `(C.C)`. The atom
/// classes (`[C:1]`) are the atom maps between the reactants and the
/// products, and [`Query::atom_class`] returns them.
///
/// The parser does not interpret the templates. It does not check that the
/// atom maps agree between the reactants and the products. A product
/// template is a [`Query`] because it is written in SMARTS. It is not a
/// pattern to find.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReactionSmarts {
    reactants: Vec<Query>,
    agents: Vec<Query>,
    products: Vec<Query>,
}

impl ReactionSmarts {
    /// Returns the reactant templates, in the order written.
    pub fn reactants(&self) -> &[Query] {
        &self.reactants
    }

    /// Returns the agent templates, in the order written. The agents are
    /// between the two `>`.
    pub fn agents(&self) -> &[Query] {
        &self.agents
    }

    /// Returns the product templates, in the order written.
    pub fn products(&self) -> &[Query] {
        &self.products
    }
}

/// Parses a reaction SMARTS into a [`ReactionSmarts`].
///
/// Each part of the reaction can be empty, as in `C>>`. A dot ends a
/// component also inside a branch or a ring, as in RDKit, so `C1.C1>>C` is
/// an error. Unlike RDKit, the parser also accepts component groups in the
/// agents.
///
/// ```
/// let input = "[C:1](=[O:2])[OX2H1].[NX3;H2,H1;!$(NC=O):3]>>[C:1](=[O:2])[N:3]";
/// let reaction = mm_parse::smarts::parse_reaction(input)?;
/// assert_eq!(reaction.reactants().len(), 2);
/// assert_eq!(reaction.products().len(), 1);
/// let amide = &reaction.products()[0];
/// let classes: Vec<_> = amide.atoms().map(|a| amide.atom_class(a)).collect();
/// assert_eq!(classes, [Some(1), Some(2), Some(3)]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Returns an [`struct@Error`] with the byte offset of the problem if:
///
/// - the input does not have exactly two `>`;
/// - a component is not valid SMARTS, or uses a feature that is not
///   supported;
/// - a component is empty, as in `C..C`;
/// - a component group is not closed, or contains a component group.
pub fn parse_reaction(input: &str) -> Result<ReactionSmarts, Error> {
    complete(input, reaction(input))
}

fn reaction(input: &str) -> Parsed<'_, ReactionSmarts> {
    let (rest, reactants) = side(input)?;
    let (rest, _) = arrow(rest)?;
    let (rest, agents) = side(rest)?;
    let (rest, _) = arrow(rest)?;
    let (rest, products) = side(rest)?;
    if rest.starts_with('>') {
        return fail(
            rest,
            ErrorKind::Unsupported("a reaction with more than one step"),
        );
    }
    let reaction = ReactionSmarts {
        reactants,
        agents,
        products,
    };
    Ok((rest, reaction))
}

/// Parses one `>`. At the end of the input, the reaction has fewer than
/// three parts.
fn arrow(input: &str) -> Parsed<'_, char> {
    match input.chars().next() {
        Some('>') => char('>').parse(input),
        None => fail(input, ErrorKind::ReactionParts),
        Some(_) => fail(input, ErrorKind::Syntax),
    }
}

/// Parses one part of a reaction: no components, or components with `.`
/// between them.
fn side(input: &str) -> Parsed<'_, Vec<Query>> {
    if input.is_empty() || input.starts_with('>') {
        return Ok((input, Vec::new()));
    }
    separated_list1(dot, component).parse(input)
}

/// Parses a `.` that has a component after it.
fn dot(input: &str) -> Parsed<'_, char> {
    let (rest, dot) = char('.').parse(input)?;
    match rest.chars().next() {
        None | Some('.' | '>') => fail(input, ErrorKind::MisplacedDot),
        Some(_) => Ok((rest, dot)),
    }
}

/// Parses one component: a component group `(...)`, or a pattern that
/// ends at a `.`, at a `>` or at the end of the input.
fn component(input: &str) -> Parsed<'_, Query> {
    if input.starts_with('.') {
        return fail(input, ErrorKind::MisplacedDot);
    }
    if input.starts_with('(') {
        return delimited(char('('), |i| pattern(i, End::Group), char(')')).parse(input);
    }
    pattern(input, End::Component)
}
