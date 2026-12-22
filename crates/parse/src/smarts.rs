//! SMARTS, the pattern language for substructure search: `[OX2H][CX4]` for
//! an alcohol, `c1ccccc1` for a benzene ring. The reader follows the
//! [Daylight SMARTS] specification.
//!
//! [Daylight SMARTS]: https://www.daylight.com/dayhtml/doc/theory/theory.smarts.html
//!
//! [`parse`] reads a SMARTS string into a [`Query`]. [`Query::matches`]
//! finds the query in a molecule.
//!
//! - **Atoms outside brackets.** `C`, `N`, `Cl` and the other symbols of
//!   the organic subset are aliphatic atoms of the element. `c`, `n` and the
//!   other lowercase symbols are aromatic atoms. `*` is any atom, `a` any
//!   aromatic atom and `A` any aliphatic atom. Unlike SMILES, an atom
//!   outside brackets sets no hydrogen count.
//! - **Atoms in brackets** are expressions of primitives with the operators
//!   `!` (not), `&` (and, high precedence), `,` (or) and `;` (and, low
//!   precedence). Two primitives with no operator between them have `&`
//!   between them. The primitives are in [`AtomPrimitive`]. The reader also
//!   reads three RDKit extensions: `^0` to `^3` (hybridisation), `z<n>`
//!   (the number of neighbours that are not carbon and not hydrogen), and
//!   a range of values for the counts `D`, `h`, `X`, `v`, `R`, `x` and
//!   `z`, as `D{2-3}`, `R{-1}` and `z{1-}`. An uppercase
//!   element symbol is an aliphatic atom for the organic subset (`[C]`,
//!   `[Cl]`). For the other elements it is the element only, aromatic or
//!   not, as in RDKit: `[Se]` matches the selenium of selenophene.
//! - **`H` in brackets** is the hydrogen element when it is the first
//!   primitive, after an optional isotope, and the next character is `]`,
//!   `+`, `-` or `:`, as in `[H]`, `[2H]` and `[H+]`. In all other
//!   positions it is a hydrogen count, as in `[CH3]`.
//! - **Bonds** are expressions of `-`, `=`, `#`, `:`, `~` and `@` with the
//!   same operators. A bond with no symbol is a single or aromatic bond.
//!   `/` and `\` are single bonds that also give the geometry of a double
//!   bond, as in SMILES.
//! - **Stereo.** `@` and `@@` give the chirality of an atom, and `/` and
//!   `\` give the geometry of a double bond, as in SMILES
//!   ([`crate::smiles`]). A neighbour that the pattern does not write, such
//!   as the `H` of `[C@H]` or the fourth neighbour of an atom with three,
//!   is [`QueryNeighbour::Other`]. The matcher tests the stereo only with
//!   [`Stereo::Checked`](mm_query::Stereo::Checked). A mark on an atom with
//!   fewer than three neighbours, as in `[C@@H]` alone, has no effect, as
//!   in RDKit.
//! - **Recursive SMARTS.** `$(...)` is true at an atom if the inner pattern
//!   has a match with its first atom at that atom.
//! - **Atom classes.** `[C:1]` gives the atom class 1. The class has no
//!   effect on matching.
//! - **Wildcard atoms.** `[#0]` matches a wildcard atom of the molecule
//!   (`*` in SMILES) and no atom of an element. `*` matches each atom, and
//!   also a wildcard atom.
//! - **Elements that mini-mol does not support.** A symbol in brackets or
//!   an atomic number of such an element, as `[Ho]` or `[#43]`, matches no
//!   atom, because no molecule can contain the element. RDKit's own
//!   pattern tables use such elements.
//!
//! [`parse_reaction`] reads a reaction SMARTS, `reactants>agents>products`,
//! into a [`ReactionSmarts`]: a [`Query`] for each component of each part.
//! A component group `(...)` makes one component from a pattern with dots,
//! as in `(C.C)>>CC`.
//!
//! Not supported, with an error: component grouping outside a reaction, `@?`,
//! chirality classes other than `@TH1` and `@TH2`, the quadruple bond `$`,
//! ring numbers written as `%(nnn)`, the RDKit primitive `Z`, and a range
//! on a primitive that is not in the list above, as `r{5-6}`.
//!
//! nom parses the tokens. A `Reader` builds the query from the tokens, one
//! token at a time, as the SMILES reader does. An error holds the input
//! that remains at the position of the problem. [`parse`] converts that
//! position to a byte offset.

mod reaction;

pub use reaction::{ReactionSmarts, parse_reaction};

use std::collections::HashMap;
use std::sync::Arc;

use mm_core::{Element, Geometry, Hybridisation, Winding};
use mm_query::{
    AtomPrimitive, BondPrimitive, Expr, Query, QueryAtomId, QueryBuilder, QueryError,
    QueryNeighbour,
};
use nom::{
    IResult, Parser,
    branch::alt,
    bytes::complete::tag,
    character::complete::{char, digit1, one_of, satisfy},
    combinator::{cut, opt, peek, recognize, value, verify},
    multi::many0,
    sequence::{delimited, preceded, terminated},
};
use thiserror::Error;

/// The reason that a SMARTS string could not be parsed.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("at offset {offset}: {kind}")]
pub struct Error {
    /// The byte offset in the input at which the error was found.
    pub offset: usize,
    pub kind: ErrorKind,
}

impl Error {
    /// Formats the error for display, with the SMARTS and a caret under the
    /// position of the error, as [`crate::smiles::Error::pointed`] does.
    ///
    /// ```
    /// let input = "C[C;Q]";
    /// let error = mm_parse::smarts::parse(input).unwrap_err();
    /// assert_eq!(error.pointed(input), "not SMARTS\n  C[C;Q]\n      ^");
    /// ```
    pub fn pointed(&self, input: &str) -> String {
        crate::pointed(&self.kind, self.offset, input)
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum ErrorKind {
    #[error("not SMARTS")]
    Syntax,
    #[error("the pattern has no atoms")]
    Empty,
    #[error("no supported element has atomic number {0}")]
    UnknownAtomicNumber(u32),
    #[error("the number is too large")]
    NumberTooLarge,
    #[error("{0} is not supported")]
    Unsupported(&'static str),
    #[error("a bond must join two atoms")]
    MisplacedBond,
    #[error("a ring number must follow an atom")]
    MisplacedRingNumber,
    #[error("a '.' must come between two atoms")]
    MisplacedDot,
    #[error("a branch must hold an atom")]
    EmptyBranch,
    #[error("')' closes no branch")]
    UnmatchedClose,
    #[error("branch not closed")]
    UnclosedBranch,
    #[error("'$(' not closed")]
    UnclosedRecursion,
    #[error("component group not closed")]
    UnclosedGroup,
    #[error("a reaction must have the form reactants>agents>products")]
    ReactionParts,
    #[error("']' missing")]
    UnclosedBracket,
    #[error("ring {0} not closed")]
    UnclosedRing(u8),
    #[error("ring {0} is opened and closed with different bonds")]
    RingBondConflict(u8),
    #[error("the hybridisation must be ^0, ^1, ^2 or ^3")]
    UnknownHybridisation,
    #[error("@ and @@ must apply to the whole atom, not inside ',', ';' or '!'")]
    NestedChirality,
    #[error("an atom with @ or @@ must have at most four neighbours, counting its H")]
    ChiralityNeighbours,
    #[error("/ and \\ must be the whole bond")]
    NestedDirection,
    #[error("the / and \\ marks put both of this atom's neighbours on the same side")]
    ConflictingDirections,
    #[error(transparent)]
    Query(#[from] QueryError),
}

/// Parses one SMARTS string into a [`Query`].
///
/// ```
/// let alcohol = mm_parse::smarts::parse("[OX2H][CX4]")?;
/// let glycerol = mm_parse::smiles::molecule("OCC(O)CO")?;
/// let target = mm_query::Target::new(&glycerol);
/// assert_eq!(alcohol.matches(&target, Default::default()).count(), 3);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Returns an [`struct@Error`] with the byte offset of the problem if the
/// input is not valid SMARTS or uses a feature that is not supported.
pub fn parse(input: &str) -> Result<Query, Error> {
    complete(input, pattern(input, End::Input))
}

/// Converts the result of a parser that must read all of `input` to a
/// result with a byte offset in the error.
fn complete<'a, T>(input: &'a str, result: Parsed<'a, T>) -> Result<T, Error> {
    let error = |fail: Fail<'_>| Error {
        offset: input.len() - fail.at.len(),
        kind: fail.kind,
    };
    match result {
        Ok(("", parsed)) => Ok(parsed),
        Ok((rest, _)) => Err(error(Fail::syntax(rest))),
        Err(nom::Err::Error(fail) | nom::Err::Failure(fail)) => Err(error(fail)),
        // The parsers are all `complete` parsers, which never ask for more
        // input. Treat the case as an error at the end.
        Err(nom::Err::Incomplete(_)) => Err(error(Fail::syntax(""))),
    }
}

/// An error at a position in the input. `at` is the input that remains at
/// that position.
#[derive(Debug, Clone, PartialEq)]
struct Fail<'a> {
    at: &'a str,
    kind: ErrorKind,
}

impl<'a> Fail<'a> {
    fn syntax(at: &'a str) -> Fail<'a> {
        Fail {
            at,
            kind: ErrorKind::Syntax,
        }
    }
}

impl<'a> nom::error::ParseError<&'a str> for Fail<'a> {
    fn from_error_kind(at: &'a str, _: nom::error::ErrorKind) -> Fail<'a> {
        Fail::syntax(at)
    }

    /// Keeps the innermost error, because it is the most specific.
    fn append(_: &'a str, _: nom::error::ErrorKind, other: Fail<'a>) -> Fail<'a> {
        other
    }
}

type Parsed<'a, T> = IResult<&'a str, T, Fail<'a>>;

/// Returns an error that stops the parse. `alt` does not try another
/// branch after this error.
fn fail<T>(at: &str, kind: ErrorKind) -> Parsed<'_, T> {
    Err(nom::Err::Failure(Fail { at, kind }))
}

/// Converts a recoverable error to an error that stops the parse, as
/// [`cut`] does.
fn committed<T>(result: Parsed<'_, T>) -> Parsed<'_, T> {
    result.map_err(|e| match e {
        nom::Err::Error(fail) => nom::Err::Failure(fail),
        other => other,
    })
}

/// The place where a pattern ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum End {
    /// The pattern is the whole input.
    Input,
    /// The pattern is the inside of `$(...)`. It ends at the `)` that
    /// closes no branch.
    Recursion,
    /// The pattern is the inside of a component group `(...)` in a
    /// reaction. It ends at the `)` that closes no branch.
    Group,
    /// The pattern is one component of a reaction. It ends at a `.`, at a
    /// `>` or at the end of the input.
    Component,
}

/// Parses a pattern: atoms, bonds, branches, ring closures and dots. The
/// pattern ends as `end` gives. The parser does not consume the character
/// that ends the pattern.
fn pattern(input: &str, end: End) -> Parsed<'_, Query> {
    let mut reader = Reader::default();
    let mut rest = input;
    loop {
        let closes = reader.branches.is_empty();
        match (rest.chars().next(), end) {
            (None, End::Input | End::Component) => break,
            (Some(')'), End::Recursion | End::Group) if closes => break,
            // A `.` ends the component also inside a branch. The reader
            // then reports the branch that is not closed, as RDKit does.
            (Some('.' | '>'), End::Component) => break,
            // This `]` closes the bracket of the outer atom, so the `)` of
            // the `$(` is missing.
            (None | Some(']'), End::Recursion) => {
                return fail(input, ErrorKind::UnclosedRecursion);
            }
            (None | Some('>'), End::Group) => return fail(input, ErrorKind::UnclosedGroup),
            _ => {}
        }
        let (next, token) = token(rest)?;
        reader.read(token, rest).map_err(nom::Err::Failure)?;
        rest = next;
    }
    let query = reader.finish(input).map_err(nom::Err::Failure)?;
    Ok((rest, query))
}

// Tokens.

enum Token<'a> {
    Atom(ParsedAtom),
    Bond(WrittenBond<'a>),
    Ring(u8),
    Open,
    Close,
    Dot,
}

fn token(input: &str) -> Parsed<'_, Token<'_>> {
    alt((
        atom.map(Token::Atom),
        bond.map(Token::Bond),
        ring_number.map(Token::Ring),
        char('(').map(|_| Token::Open),
        char(')').map(|_| Token::Close),
        char('.').map(|_| Token::Dot),
        quadruple_bond,
    ))
    .parse(input)
}

/// Rejects the quadruple bond `$`.
fn quadruple_bond(input: &str) -> Parsed<'_, Token<'_>> {
    char('$').parse(input)?;
    fail(input, ErrorKind::Unsupported("the quadruple bond $"))
}

/// Parses a ring number: `1`, or `%12` for two digits.
fn ring_number(input: &str) -> Parsed<'_, u8> {
    if input.starts_with("%(") {
        return fail(
            input,
            ErrorKind::Unsupported("a ring number written as %(n)"),
        );
    }
    alt((
        preceded(char('%'), cut(recognize((digit, digit))))
            .map(|n: &str| n.parse().expect("two digits are a number from 0 to 99")),
        digit.map(|c| c as u8 - b'0'),
    ))
    .parse(input)
}

fn digit(input: &str) -> Parsed<'_, char> {
    satisfy(|c| c.is_ascii_digit()).parse(input)
}

/// Parses a decimal number that fits in `T`.
fn number<T: TryFrom<u32>>(input: &str) -> Parsed<'_, T> {
    let (rest, digits) = digit1.parse(input)?;
    match digits.parse::<u32>().ok().and_then(|n| T::try_from(n).ok()) {
        Some(n) => Ok((rest, n)),
        None => fail(input, ErrorKind::NumberTooLarge),
    }
}

// Bonds.

/// A bond as written: its expression, its direction mark, its text and its
/// position. The reader compares the texts of the two ends of a ring
/// closure.
#[derive(Debug, Clone)]
struct WrittenBond<'a> {
    expr: Expr<BondPrimitive>,
    direction: Option<Direction>,
    text: &'a str,
    at: &'a str,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Direction {
    Up,
    Down,
}

impl Direction {
    fn reversed(self) -> Direction {
        match self {
            Direction::Up => Direction::Down,
            Direction::Down => Direction::Up,
        }
    }
}

/// Parses a bond: `/` or `\` alone, or a bond expression.
fn bond(input: &str) -> Parsed<'_, WrittenBond<'_>> {
    let directed = alt((
        value(Direction::Up, char('/')),
        value(Direction::Down, char('\\')),
    ));
    let (rest, direction) = opt(directed).parse(input)?;
    let (rest, expr) = match direction {
        Some(_) if rest.starts_with(['/', '\\', '!', '&', ',', ';']) => {
            return fail(rest, ErrorKind::NestedDirection);
        }
        Some(_) => (rest, BondPrimitive::Single.into()),
        None => {
            let (rest, items) = expression(input, bond_operand, Vec::new())?;
            let (expr, _) = split_chirality(items, input)?;
            (rest, expr)
        }
    };
    let text = &input[..input.len() - rest.len()];
    Ok((
        rest,
        WrittenBond {
            expr,
            direction,
            text,
            at: input,
        },
    ))
}

/// Parses one operand of a bond expression.
fn bond_operand(input: &str) -> Parsed<'_, Expr<Item<BondPrimitive>>> {
    if input.starts_with(['/', '\\']) {
        return fail(input, ErrorKind::NestedDirection);
    }
    alt((
        value(BondPrimitive::Single, char('-')),
        value(BondPrimitive::Double, char('=')),
        value(BondPrimitive::Triple, char('#')),
        value(BondPrimitive::Aromatic, char(':')),
        value(BondPrimitive::Any, char('~')),
        value(BondPrimitive::Ring, char('@')),
    ))
    .map(|p| Expr::Primitive(Item::Primitive(p)))
    .parse(input)
}

// Expressions, for atoms and bonds.

/// One operand of an expression: a primitive, or the chirality of an atom.
/// The chirality is not a primitive.
#[derive(Debug, Clone, PartialEq)]
enum Item<P> {
    Primitive(P),
    Chirality(Winding),
}

/// A parser of one operand of an expression. For an element symbol, the
/// operand is an expression of two primitives, the element and its
/// aromaticity, so that `!c` and `[c,n]` apply to the two together.
type Operand<P> = for<'a> fn(&'a str) -> Parsed<'a, Expr<Item<P>>>;

/// Parses an expression with the operators `!`, `&`, `,` and `;`. `;` has
/// the lowest precedence, then `,`, then `&`. Two operands with no
/// operator between them have `&` between them. `head` holds operands that
/// are already parsed. They start the first `&` group.
fn expression<'a, P>(
    input: &'a str,
    operand: Operand<P>,
    head: Vec<Expr<Item<P>>>,
) -> Parsed<'a, Expr<Item<P>>> {
    let (rest, first) = any_of(input, operand, head)?;
    let (rest, more) = many0(preceded(
        char(';'),
        cut(|i: &'a str| any_of(i, operand, Vec::new())),
    ))
    .parse(rest)?;
    Ok((rest, joined(first, more, Expr::And)))
}

/// Parses operands joined by `,`.
fn any_of<'a, P>(
    input: &'a str,
    operand: Operand<P>,
    head: Vec<Expr<Item<P>>>,
) -> Parsed<'a, Expr<Item<P>>> {
    let (rest, first) = all_of(input, operand, head)?;
    let (rest, more) = many0(preceded(
        char(','),
        cut(|i: &'a str| all_of(i, operand, Vec::new())),
    ))
    .parse(rest)?;
    Ok((rest, joined(first, more, Expr::Or)))
}

/// Parses operands joined by `&` or by no operator.
fn all_of<'a, P>(
    input: &'a str,
    operand: Operand<P>,
    head: Vec<Expr<Item<P>>>,
) -> Parsed<'a, Expr<Item<P>>> {
    let not = |i: &'a str| negated(i, operand);
    let (rest, head) = if head.is_empty() {
        let (rest, first) = not(input)?;
        (rest, vec![first])
    } else {
        (input, head)
    };
    let (rest, more) = many0(alt((preceded(char('&'), cut(not)), not))).parse(rest)?;
    let mut all = head.into_iter().chain(more);
    let first = all.next().expect("the head is not empty");
    Ok((rest, joined(first, all.collect(), Expr::And)))
}

/// Parses an operand with any number of `!` before it.
fn negated<P>(input: &str, operand: Operand<P>) -> Parsed<'_, Expr<Item<P>>> {
    match input.strip_prefix('!') {
        Some(rest) => committed(negated(rest, operand)).map(|(rest, e)| (rest, e.negated())),
        None => operand(input),
    }
}

/// Returns `first` alone if `more` is empty, or all of them joined by
/// `join`.
fn joined<P>(first: Expr<P>, more: Vec<Expr<P>>, join: fn(Vec<Expr<P>>) -> Expr<P>) -> Expr<P> {
    if more.is_empty() {
        first
    } else {
        join(std::iter::once(first).chain(more).collect())
    }
}

/// Removes the chirality from an expression. The chirality must be an
/// operand of the top-level `&` group. `at` is the start of the
/// expression, for the error.
fn split_chirality<'a, P>(
    expr: Expr<Item<P>>,
    at: &'a str,
) -> Result<(Expr<P>, Option<Winding>), nom::Err<Fail<'a>>> {
    let nested = || {
        nom::Err::Failure(Fail {
            at,
            kind: ErrorKind::NestedChirality,
        })
    };
    let top = match expr {
        Expr::And(items) => items,
        other => vec![other],
    };
    let (marks, rest): (Vec<_>, Vec<_>) = top
        .into_iter()
        .partition(|item| matches!(item, Expr::Primitive(Item::Chirality(_))));
    let chirality = match marks.as_slice() {
        [] => None,
        [Expr::Primitive(Item::Chirality(winding))] => Some(*winding),
        _ => return Err(nested()),
    };
    let kept: Vec<Expr<P>> = rest
        .into_iter()
        .map(without_chirality)
        .collect::<Option<_>>()
        .ok_or_else(nested)?;
    let expr = match <[Expr<P>; 1]>::try_from(kept) {
        Ok([only]) => only,
        Err(all) => Expr::And(all),
    };
    Ok((expr, chirality))
}

/// Converts an expression that has no chirality. Returns `None` if it has
/// one.
fn without_chirality<P>(expr: Expr<Item<P>>) -> Option<Expr<P>> {
    let all = |items: Vec<Expr<Item<P>>>| {
        items
            .into_iter()
            .map(without_chirality)
            .collect::<Option<Vec<_>>>()
    };
    Some(match expr {
        Expr::Primitive(Item::Primitive(p)) => Expr::Primitive(p),
        Expr::Primitive(Item::Chirality(_)) => return None,
        Expr::Not(inner) => without_chirality(*inner)?.negated(),
        Expr::And(items) => Expr::And(all(items)?),
        Expr::Or(items) => Expr::Or(all(items)?),
    })
}

// Atoms.

struct ParsedAtom {
    expr: Expr<AtomPrimitive>,
    class: Option<u32>,
    chirality: Option<Winding>,
    /// Whether the top-level `&` group has `H` or `H1`. `@` and `@@` count
    /// that hydrogen as a neighbour.
    one_hydrogen: bool,
}

impl From<Expr<AtomPrimitive>> for ParsedAtom {
    fn from(expr: Expr<AtomPrimitive>) -> ParsedAtom {
        ParsedAtom {
            expr,
            class: None,
            chirality: None,
            one_hydrogen: false,
        }
    }
}

/// Parses an atom, with or without brackets.
fn atom(input: &str) -> Parsed<'_, ParsedAtom> {
    alt((
        bracket_atom,
        value(AtomPrimitive::Any, char('*')).map(|p| Expr::from(p).into()),
        value(AtomPrimitive::Aromatic, char('a')).map(|p| Expr::from(p).into()),
        value(AtomPrimitive::Aliphatic, char('A')).map(|p| Expr::from(p).into()),
        alt((tag("Cl"), tag("Br"), recognize(one_of("BCNOPSFI"))))
            .map(|symbol| element_expr(symbol, false).into()),
        recognize(one_of("bcnops")).map(|symbol| element_expr(symbol, true).into()),
    ))
    .parse(input)
}

/// Returns the expression of an element symbol: the element, and aromatic
/// or aliphatic.
fn element_expr(symbol: &str, aromatic: bool) -> Expr<AtomPrimitive> {
    let mut chars = symbol.chars();
    let first = chars.next().expect("symbols are not empty");
    let element =
        Element::from_symbol(&format!("{}{}", first.to_ascii_uppercase(), chars.as_str()))
            .expect("the caller passes a known symbol");
    let kind = if aromatic {
        AtomPrimitive::Aromatic
    } else {
        AtomPrimitive::Aliphatic
    };
    Expr::And(vec![AtomPrimitive::Element(element).into(), kind.into()])
}

/// Returns the expression of an uppercase element symbol in brackets. A
/// symbol of the organic subset (B, C, N, O, P, S, F, Cl, Br, I) is the
/// aliphatic atom of the element. Any other symbol is the element alone,
/// aromatic or not, as in RDKit: `[Se]` also matches the selenium of
/// selenophene.
fn bracket_symbol(symbol: &str) -> Expr<AtomPrimitive> {
    const ORGANIC: &[&str] = &["B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I"];
    if ORGANIC.contains(&symbol) {
        element_expr(symbol, false)
    } else {
        let element = Element::from_symbol(symbol).expect("the caller passes a known symbol");
        AtomPrimitive::Element(element).into()
    }
}

/// Parses a bracket atom: `[CH2]`, `[c,n;!R]`, `[$(C=O):1]`.
fn bracket_atom(input: &str) -> Parsed<'_, ParsedAtom> {
    let (inside, _) = char('[').parse(input)?;
    let (rest, head) = hydrogen_head(inside)?;
    let (rest, items) = match head {
        // A bracket with only the hydrogen element, as `[H]` or `[2H]`.
        Some(head) if rest.starts_with([']', ':']) => {
            let mut all = head.into_iter();
            let first = all.next().expect("the head has the hydrogen");
            (rest, joined(first, all.collect(), Expr::And))
        }
        head => committed(expression(rest, atom_operand, head.unwrap_or_default()))?,
    };
    let (expr, chirality) = split_chirality(items, input)?;
    let (rest, class) = opt(preceded(char(':'), cut(number::<u32>))).parse(rest)?;
    let (rest, _) = close_bracket(rest)?;
    let one = Expr::Primitive(AtomPrimitive::TotalHydrogens(1));
    let one_hydrogen = match &expr {
        Expr::And(items) => items.contains(&one),
        other => *other == one,
    };
    Ok((
        rest,
        ParsedAtom {
            expr,
            class,
            chirality,
            one_hydrogen,
        },
    ))
}

fn close_bracket(input: &str) -> Parsed<'_, char> {
    if input.is_empty() {
        return fail(input, ErrorKind::UnclosedBracket);
    }
    cut(char(']')).parse(input)
}

/// Parses the hydrogen element at the start of a bracket, with an optional
/// isotope before it: the `2H` of `[2H]`. A `]`, `+`, `-` or `:` must come
/// after the `H`. Returns `None` if the bracket does not start in this
/// way.
fn hydrogen_head(input: &str) -> Parsed<'_, Option<Vec<Expr<Item<AtomPrimitive>>>>> {
    let item = |p| Expr::Primitive(Item::Primitive(p));
    opt((
        opt(number::<u16>),
        terminated(char('H'), peek(one_of("]+-:"))),
    ))
    .map(|found| {
        found.map(|(isotope, _)| {
            isotope
                .map(|n| item(AtomPrimitive::Isotope(n)))
                .into_iter()
                .chain([item(AtomPrimitive::Element(Element::Hydrogen))])
                .collect()
        })
    })
    .parse(input)
}

/// Parses one operand of a bracket atom.
fn atom_operand(input: &str) -> Parsed<'_, Expr<Item<AtomPrimitive>>> {
    let primitive = |p: AtomPrimitive| Expr::Primitive(Item::Primitive(p));
    let (rest, expr) = alt((
        value(primitive(AtomPrimitive::Any), char('*')),
        atomic_number.map(items),
        number::<u16>.map(|n| primitive(AtomPrimitive::Isotope(n))),
        recursive.map(|q| primitive(AtomPrimitive::Recursive(Arc::new(q)))),
        chirality.map(|w| Expr::Primitive(Item::Chirality(w))),
        charge.map(|c| primitive(AtomPrimitive::Charge(c))),
        hybridisation.map(|h| primitive(AtomPrimitive::Hybridisation(h))),
        two_letter_symbol.map(items),
        ranged,
        rdkit_z,
        count.map(primitive),
        one_letter_symbol.map(items),
    ))
    .parse(input)?;
    if rest.starts_with('{') {
        return fail(rest, ErrorKind::Unsupported("a range on this primitive"));
    }
    Ok((rest, expr))
}

/// Converts an expression of primitives to an expression of items.
fn items(expr: Expr<AtomPrimitive>) -> Expr<Item<AtomPrimitive>> {
    match expr {
        Expr::Primitive(p) => Expr::Primitive(Item::Primitive(p)),
        Expr::Not(inner) => items(*inner).negated(),
        Expr::And(all) => Expr::And(all.into_iter().map(items).collect()),
        Expr::Or(any) => Expr::Or(any.into_iter().map(items).collect()),
    }
}

/// Parses `#` and an atomic number: `#6`. The atomic number 0 is that of
/// a wildcard atom.
///
/// The atomic number of an element that mini-mol does not support, such
/// as 43 (technetium), gives an expression that no atom matches. No
/// molecule can contain such an element.
fn atomic_number(input: &str) -> Parsed<'_, Expr<AtomPrimitive>> {
    let (rest, n) = preceded(char('#'), cut(number::<u32>)).parse(input)?;
    match Element::ALL
        .iter()
        .find(|e| u32::from(e.atomic_number()) == n)
    {
        Some(&element) => Ok((rest, AtomPrimitive::Element(element).into())),
        None if n == 0 => Ok((rest, AtomPrimitive::Wildcard.into())),
        None if (1..=LAST_ELEMENT).contains(&n) => Ok((rest, no_atom())),
        None => fail(input, ErrorKind::UnknownAtomicNumber(n)),
    }
}

/// The atomic number of the last element that IUPAC names (oganesson).
const LAST_ELEMENT: u32 = 118;

/// The symbols of the elements that IUPAC names and that mini-mol does not
/// support ([`Element`]): technetium, the lanthanides, and the elements
/// after bismuth.
const UNSUPPORTED_SYMBOLS: &[&str] = &[
    "Tc", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
    "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es",
    "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc",
    "Lv", "Ts", "Og",
];

/// Returns an expression that no atom matches: an `Or` with no operands.
/// It is the expression of an element that mini-mol does not support.
fn no_atom() -> Expr<AtomPrimitive> {
    Expr::Or(Vec::new())
}

/// Parses a recursive pattern: `$(C=O)`.
fn recursive(input: &str) -> Parsed<'_, Query> {
    let (rest, _) = tag("$(").parse(input)?;
    let (rest, query) = committed(pattern(rest, End::Recursion))?;
    let (rest, _) = char(')').parse(rest)?;
    Ok((rest, query))
}

/// Parses `@`, `@@`, `@TH1` or `@TH2`.
fn chirality(input: &str) -> Parsed<'_, Winding> {
    let (rest, _) = char('@').parse(input)?;
    if rest.starts_with('?') {
        return fail(input, ErrorKind::Unsupported("@?"));
    }
    let known = alt((
        value(Winding::Clockwise, char('@')),
        value(Winding::Anticlockwise, tag("TH1")),
        value(Winding::Clockwise, tag("TH2")),
    ));
    let (rest, winding) = opt(known).parse(rest)?;
    if ["TH", "AL", "SP", "TB", "OH"]
        .iter()
        .any(|class| rest.starts_with(class))
    {
        return fail(
            input,
            ErrorKind::Unsupported("a chirality class other than @TH1 and @TH2"),
        );
    }
    Ok((rest, winding.unwrap_or(Winding::Anticlockwise)))
}

/// Parses a charge: `+`, `++`, `+2`, `-`, `--`, `-3`.
fn charge(input: &str) -> Parsed<'_, i8> {
    let (rest, sign) = one_of("+-").parse(input)?;
    let (rest, magnitude) = match opt(number::<i8>).parse(rest)? {
        (rest, Some(n)) => (rest, n),
        (rest, None) => {
            let (rest, repeats) = many0(char(sign)).parse(rest)?;
            match i8::try_from(repeats.len() + 1) {
                Ok(n) => (rest, n),
                Err(_) => return fail(input, ErrorKind::NumberTooLarge),
            }
        }
    };
    Ok((rest, if sign == '-' { -magnitude } else { magnitude }))
}

/// Parses `^0` to `^3`, the RDKit hybridisation primitive.
fn hybridisation(input: &str) -> Parsed<'_, Hybridisation> {
    let (rest, _) = char('^').parse(input)?;
    match opt(number::<u32>).parse(rest)? {
        (rest, Some(0)) => Ok((rest, Hybridisation::S)),
        (rest, Some(1)) => Ok((rest, Hybridisation::Sp)),
        (rest, Some(2)) => Ok((rest, Hybridisation::Sp2)),
        (rest, Some(3)) => Ok((rest, Hybridisation::Sp3)),
        _ => fail(input, ErrorKind::UnknownHybridisation),
    }
}

/// Parses the RDKit primitive `z`, the number of neighbours that are not
/// carbon and not hydrogen: `z2`. With no number, `z` matches an atom that
/// has at least one such neighbour. Rejects the RDKit primitive `Z`. The
/// caller tries the element symbols first, so `Zn` and `Zr` are elements.
fn rdkit_z(input: &str) -> Parsed<'_, Expr<Item<AtomPrimitive>>> {
    let primitive = |n| Expr::Primitive(Item::Primitive(AtomPrimitive::HeteroNeighbours(n)));
    let (rest, letter) = one_of("zZ").parse(input)?;
    if letter == 'Z' {
        return fail(input, ErrorKind::Unsupported("the RDKit primitive Z"));
    }
    let (rest, n) = opt(number::<u8>).parse(rest)?;
    Ok((rest, n.map_or_else(|| primitive(0).negated(), primitive)))
}

/// Parses a count with a range of values, an extension of RDKit: `D{2-3}`,
/// `R{-1}` (at most 1) and `z{1-}` (at least 1). The letters are `D`, `h`,
/// `X`, `v`, `R`, `x` and `z`.
fn ranged(input: &str) -> Parsed<'_, Expr<Item<AtomPrimitive>>> {
    let (rest, letter) = terminated(one_of("DhXvRxz"), peek(char('{'))).parse(input)?;
    let (after, (low, high)) = cut(delimited(
        char('{'),
        (opt(number::<u8>), preceded(char('-'), opt(number::<u8>))),
        char('}'),
    ))
    .parse(rest)?;
    let primitive = |n: u8| {
        Expr::Primitive(Item::Primitive(match letter {
            'D' => AtomPrimitive::Degree(n),
            'h' => AtomPrimitive::ImplicitHydrogens(n),
            'X' => AtomPrimitive::Connectivity(n),
            'v' => AtomPrimitive::Valence(n),
            'R' => AtomPrimitive::RingCount(n),
            'x' => AtomPrimitive::RingBonds(n),
            'z' => AtomPrimitive::HeteroNeighbours(n),
            _ => unreachable!("one_of gives only these letters"),
        }))
    };
    let expr = match (low, high) {
        (low, Some(high)) => Expr::Or((low.unwrap_or(0)..=high).map(primitive).collect()),
        // A range with no upper limit excludes the values below the lower
        // limit.
        (Some(low), None) => Expr::Or((0..low).map(primitive).collect()).negated(),
        (None, None) => return fail(rest, ErrorKind::Syntax),
    };
    Ok((after, expr))
}

/// Parses an element symbol of two letters: `Cl`, `Hg`, or the aromatic
/// `se`, `as` and `te`. Two letters take precedence over one, so `[Sc]` is
/// scandium. The symbol of an element that mini-mol does not support, such
/// as `Ho`, gives an expression that no atom matches.
fn two_letter_symbol(input: &str) -> Parsed<'_, Expr<AtomPrimitive>> {
    alt((
        alt((tag("se"), tag("as"), tag("te"))).map(|s| element_expr(s, true)),
        verify(
            recognize((
                satisfy(|c| c.is_ascii_uppercase()),
                satisfy(|c| c.is_ascii_lowercase()),
            )),
            |s: &str| Element::from_symbol(s).is_some(),
        )
        .map(bracket_symbol),
        verify(
            recognize((
                satisfy(|c| c.is_ascii_uppercase()),
                satisfy(|c| c.is_ascii_lowercase()),
            )),
            |s: &str| UNSUPPORTED_SYMBOLS.contains(&s),
        )
        .map(|_| no_atom()),
    ))
    .parse(input)
}

/// Parses an element symbol of one letter: `C`, or the aromatic `c`.
fn one_letter_symbol(input: &str) -> Parsed<'_, Expr<AtomPrimitive>> {
    alt((
        recognize(one_of("bcnops")).map(|s| element_expr(s, true)),
        verify(recognize(satisfy(|c| c.is_ascii_uppercase())), |s: &str| {
            Element::from_symbol(s).is_some()
        })
        .map(bracket_symbol),
        value(no_atom(), char('U')),
    ))
    .parse(input)
}

/// Parses a primitive of one letter and an optional number: `H2`, `D`,
/// `X4`, `v3`, `h0`, `R`, `R2`, `r5`, `x2`, `a`, `A`.
fn count(input: &str) -> Parsed<'_, AtomPrimitive> {
    let (rest, letter) = one_of("HhDXvRrxaA").parse(input)?;
    let (rest, n) = opt(number::<u32>).parse(rest)?;
    let primitive = match (letter, n) {
        ('a', None) => AtomPrimitive::Aromatic,
        ('A', None) => AtomPrimitive::Aliphatic,
        ('a' | 'A', Some(_)) => return fail(rest, ErrorKind::Syntax),
        ('R' | 'r' | 'x', None) => AtomPrimitive::InRing,
        // `r0` matches an atom that is not in a ring.
        ('r', Some(0)) => AtomPrimitive::RingCount(0),
        ('r', Some(size)) => AtomPrimitive::SmallestRing(size),
        (letter, n) => {
            let Ok(n) = u8::try_from(n.unwrap_or(1)) else {
                return fail(input, ErrorKind::NumberTooLarge);
            };
            match letter {
                'H' => AtomPrimitive::TotalHydrogens(n),
                'h' => AtomPrimitive::ImplicitHydrogens(n),
                'D' => AtomPrimitive::Degree(n),
                'X' => AtomPrimitive::Connectivity(n),
                'v' => AtomPrimitive::Valence(n),
                'R' => AtomPrimitive::RingCount(n),
                'x' => AtomPrimitive::RingBonds(n),
                _ => unreachable!("one_of gives only these letters"),
            }
        }
    };
    Ok((rest, primitive))
}

// The structure: atoms, bonds, branches, ring closures and dots.

/// What the reader records about an atom in addition to its expression.
struct WrittenAtom<'a> {
    id: QueryAtomId,
    at: &'a str,
    /// The atoms bonded to this atom, in the order written. `None` is a
    /// ring that is not closed yet.
    neighbours: Vec<Option<QueryAtomId>>,
    /// Whether the atom was written bonded to the atom before it. That atom
    /// is then its first neighbour.
    reached: bool,
    chirality: Option<Winding>,
    one_hydrogen: bool,
}

/// An open ring closure: the atom, the bond written at the digit, the
/// position of the digit, and the index of the ring among the neighbours
/// of the atom.
struct OpenRing<'a> {
    atom: QueryAtomId,
    bond: Option<WrittenBond<'a>>,
    at: &'a str,
    place: usize,
}

/// An open branch: the atom that the branch returns to, the number of
/// atoms when the branch opened, and the position of the `(`.
struct Branch<'a> {
    root: QueryAtomId,
    atoms: usize,
    at: &'a str,
}

/// Builds the query from the tokens, one token at a time.
#[derive(Default)]
struct Reader<'a> {
    builder: QueryBuilder,
    atoms: Vec<WrittenAtom<'a>>,
    /// The atom that the next atom bonds to.
    previous: Option<QueryAtomId>,
    /// A bond that has no second atom yet.
    pending: Option<WrittenBond<'a>>,
    branches: Vec<Branch<'a>>,
    rings: HashMap<u8, OpenRing<'a>>,
    /// The bonds with a direction mark, from the first atom to the second.
    directions: Vec<(QueryAtomId, QueryAtomId, Direction)>,
    /// The bonds written as `=` alone. `/` and `\` can give these bonds a
    /// geometry.
    doubles: Vec<(QueryAtomId, QueryAtomId)>,
}

impl<'a> Reader<'a> {
    /// Adds `token` to the query. `at` is the position of the token.
    fn read(&mut self, token: Token<'a>, at: &'a str) -> Result<(), Fail<'a>> {
        let fail = |kind| Err(Fail { at, kind });
        match token {
            Token::Atom(parsed) => {
                let id = self.builder.add_atom(parsed.expr);
                if let Some(class) = parsed.class {
                    self.builder
                        .set_class(id, class)
                        .expect("the atom was just added");
                }
                self.atoms.push(WrittenAtom {
                    id,
                    at,
                    neighbours: Vec::new(),
                    reached: self.previous.is_some(),
                    chirality: parsed.chirality,
                    one_hydrogen: parsed.one_hydrogen,
                });
                if let Some(previous) = self.previous {
                    let bond = self.pending.take();
                    self.link((previous, id), bond, at)?;
                    self.atoms[id.index()].neighbours.push(Some(previous));
                    self.atoms[previous.index()].neighbours.push(Some(id));
                }
                self.previous = Some(id);
            }
            Token::Bond(bond) => {
                if self.previous.is_none() || self.pending.is_some() {
                    return fail(ErrorKind::MisplacedBond);
                }
                self.pending = Some(bond);
            }
            Token::Ring(number) => {
                let Some(atom) = self.previous else {
                    return fail(ErrorKind::MisplacedRingNumber);
                };
                let bond = self.pending.take();
                match self.rings.remove(&number) {
                    None => {
                        let place = self.atoms[atom.index()].neighbours.len();
                        self.atoms[atom.index()].neighbours.push(None);
                        let open = OpenRing {
                            atom,
                            bond,
                            at,
                            place,
                        };
                        self.rings.insert(number, open);
                    }
                    Some(open) => self.close_ring(number, open, (atom, bond), at)?,
                }
            }
            Token::Open => {
                // A branch with no atom before it is component grouping, as in
                // `(C).(C)`. Only a reaction can have component groups, and
                // a group cannot contain a group.
                let Some(root) = self.previous else {
                    return fail(ErrorKind::Unsupported(
                        "component grouping, except around one component of a reaction",
                    ));
                };
                if let Some(bond) = &self.pending {
                    return Err(misplaced_bond(bond.at));
                }
                self.branches.push(Branch {
                    root,
                    atoms: self.atoms.len(),
                    at,
                });
            }
            Token::Close => {
                let Some(branch) = self.branches.pop() else {
                    return fail(ErrorKind::UnmatchedClose);
                };
                if let Some(bond) = &self.pending {
                    return Err(misplaced_bond(bond.at));
                }
                if self.atoms.len() == branch.atoms {
                    return fail(ErrorKind::EmptyBranch);
                }
                self.previous = Some(branch.root);
            }
            Token::Dot => {
                if self.previous.is_none() || self.pending.is_some() {
                    return fail(ErrorKind::MisplacedDot);
                }
                self.previous = None;
            }
        }
        Ok(())
    }

    /// Closes ring `number`, which `open` opened, at `atom`. `bond` is the
    /// bond written at the closing digit.
    fn close_ring(
        &mut self,
        number: u8,
        open: OpenRing<'a>,
        (atom, bond): (QueryAtomId, Option<WrittenBond<'a>>),
        at: &'a str,
    ) -> Result<(), Fail<'a>> {
        let plain = |b: &Option<WrittenBond<'a>>| b.clone().filter(|b| b.direction.is_none());
        if let (Some(a), Some(b)) = (plain(&open.bond), plain(&bond))
            && a.text != b.text
        {
            return Err(Fail {
                at,
                kind: ErrorKind::RingBondConflict(number),
            });
        }
        // A direction applies from the atom that it is written on. The
        // bond starts at the atom that opened the ring, so a mark at the
        // closing digit is reversed.
        let reversed = bond.clone().map(|mut b| {
            b.direction = b.direction.map(Direction::reversed);
            b
        });
        let written = plain(&open.bond)
            .or(plain(&bond))
            .or(open.bond)
            .or(reversed);
        self.link((open.atom, atom), written, at)?;
        self.atoms[open.atom.index()].neighbours[open.place] = Some(atom);
        self.atoms[atom.index()].neighbours.push(Some(open.atom));
        Ok(())
    }

    /// Adds the bond between `a` and `b` as written. With nothing written,
    /// the bond is single or aromatic.
    fn link(
        &mut self,
        (a, b): (QueryAtomId, QueryAtomId),
        written: Option<WrittenBond<'a>>,
        at: &'a str,
    ) -> Result<(), Fail<'a>> {
        let expr = written
            .as_ref()
            .map_or_else(BondPrimitive::unwritten, |w| w.expr.clone());
        if expr == Expr::Primitive(BondPrimitive::Double) {
            self.doubles.push((a, b));
        }
        if let Some(direction) = written.as_ref().and_then(|w| w.direction) {
            self.directions.push((a, b, direction));
        }
        self.builder
            .add_bond(a, b, expr)
            .map_err(|e| Fail { at, kind: e.into() })?;
        Ok(())
    }

    /// Checks that nothing is open, and returns the query. `start` is the
    /// start of the pattern.
    fn finish(mut self, start: &'a str) -> Result<Query, Fail<'a>> {
        if let Some(bond) = &self.pending {
            return Err(misplaced_bond(bond.at));
        }
        if let Some(branch) = self.branches.last() {
            return Err(Fail {
                at: branch.at,
                kind: ErrorKind::UnclosedBranch,
            });
        }
        // Report the ring that opened first. This ring has the longest
        // remaining input, because its position is the earliest.
        if let Some((&number, open)) = self.rings.iter().max_by_key(|(_, r)| r.at.len()) {
            return Err(Fail {
                at: open.at,
                kind: ErrorKind::UnclosedRing(number),
            });
        }
        if self.atoms.is_empty() {
            return Err(Fail {
                at: start,
                kind: ErrorKind::Empty,
            });
        }
        self.centres()?;
        self.double_bonds()?;
        Ok(self.builder.build())
    }

    /// Sets the chirality of each atom written with `@` or `@@`.
    fn centres(&mut self) -> Result<(), Fail<'a>> {
        for atom in &self.atoms {
            let Some(winding) = atom.chirality else {
                continue;
            };
            let fail = || Fail {
                at: atom.at,
                kind: ErrorKind::ChiralityNeighbours,
            };
            let mut neighbours: Vec<QueryNeighbour> = atom
                .neighbours
                .iter()
                .map(|n| QueryNeighbour::Atom(n.expect("every ring is closed")))
                .collect();
            match (neighbours.len(), atom.one_hydrogen) {
                // With fewer than three neighbours, the mark cannot select a
                // configuration. RDKit also accepts the mark and ignores it.
                (0..=2, _) => continue,
                (4, false) => {}
                // Put the hydrogen, or the fourth neighbour that is not
                // written, at the position of the atom itself: after the
                // previous atom, if there is one.
                (3, _) => neighbours.insert(usize::from(atom.reached), QueryNeighbour::Other),
                _ => return Err(fail()),
            }
            let neighbours: [QueryNeighbour; 4] = neighbours.try_into().map_err(|_| fail())?;
            self.builder
                .set_chirality(atom.id, neighbours, winding)
                .map_err(|e| Fail {
                    at: atom.at,
                    kind: e.into(),
                })?;
        }
        Ok(())
    }

    /// Sets the geometry of each `=` bond that has a `/` or `\` neighbour
    /// at both ends, as the SMILES reader does.
    fn double_bonds(&mut self) -> Result<(), Fail<'a>> {
        if self.directions.is_empty() {
            return Ok(());
        }
        // For each marked bond, in both directions, the map records
        // whether the second atom is above the first.
        let above: HashMap<(QueryAtomId, QueryAtomId), bool> = self
            .directions
            .iter()
            .flat_map(|&(a, b, d)| [((a, b), d == Direction::Up), ((b, a), d == Direction::Down)])
            .collect();
        let atoms = &self.atoms;
        // Finds a marked neighbour of `end` that is not `other`, and whether
        // it is above `end`.
        let marked = |end: QueryAtomId, other: QueryAtomId| {
            let mut found: Option<(QueryAtomId, bool)> = None;
            for n in atoms[end.index()].neighbours.iter().flatten() {
                let Some(&side) = above.get(&(end, *n)).filter(|_| *n != other) else {
                    continue;
                };
                if found.is_some_and(|(_, earlier)| earlier == side) {
                    return Err(Fail {
                        at: atoms[end.index()].at,
                        kind: ErrorKind::ConflictingDirections,
                    });
                }
                found.get_or_insert((*n, side));
            }
            Ok(found)
        };
        for &(a, b) in &self.doubles {
            // A bond with no marked neighbour at one end has no stereo,
            // and the marks at its other end are not checked, as in the
            // SMILES reader.
            let ((beside_a, a_above), (beside_b, b_above)) =
                match (marked(a, b).transpose(), marked(b, a).transpose()) {
                    (Some(a_end), Some(b_end)) => (a_end?, b_end?),
                    _ => continue,
                };
            let geometry = if a_above == b_above {
                Geometry::Cis
            } else {
                Geometry::Trans
            };
            self.builder
                .set_double_bond((a, beside_a), (b, beside_b), geometry)
                .map_err(|e| Fail {
                    at: atoms[a.index()].at,
                    kind: e.into(),
                })?;
        }
        Ok(())
    }
}

fn misplaced_bond(at: &str) -> Fail<'_> {
    Fail {
        at,
        kind: ErrorKind::MisplacedBond,
    }
}
