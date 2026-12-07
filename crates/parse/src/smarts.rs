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
//!   between them. The primitives are in [`AtomPrimitive`]. The RDKit
//!   extension `^0` to `^3` (hybridisation) is also read.
//! - **`H` in brackets** is the hydrogen element when it is the first
//!   primitive, after an optional isotope, and the next character is `]`,
//!   `+`, `-` or `:`, as in `[H]`, `[2H]` and `[H+]`. In every other place
//!   it is a hydrogen count, as in `[CH3]`.
//! - **Bonds** are expressions of `-`, `=`, `#`, `:`, `~` and `@` with the
//!   same operators. A bond with no symbol is a single or aromatic bond.
//!   `/` and `\` are single bonds that also give the geometry of a double
//!   bond, as in SMILES.
//! - **Stereo.** `@` and `@@` give the chirality of an atom, and `/` and
//!   `\` the geometry of a double bond, as in SMILES
//!   ([`crate::smiles`]). The neighbour that the query does not write, the
//!   `H` of `[C@H]` or the fourth neighbour of an atom with three, is
//!   [`QueryNeighbour::Other`]. The stereo is tested only with
//!   [`Stereo::Checked`](mm_query::Stereo::Checked). A mark on an atom with
//!   fewer than three neighbours, as in `[C@@H]` alone, has no effect, as
//!   in RDKit.
//! - **Recursive SMARTS.** `$(...)` holds at an atom if the inner pattern
//!   has a match with its first atom at that atom.
//! - **Atom classes.** `[C:1]` gives the atom class 1. The class has no
//!   effect on matching.
//!
//! Not supported, with an error: component grouping (`(C).(C)`), `@?`,
//! chirality classes other than `@TH1` and `@TH2`, the quadruple bond `$`,
//! ring numbers written as `%(nnn)`, and the RDKit extensions other than
//! `^` (`z`, `Z` and ranges such as `D{2-3}`).

use std::collections::HashMap;
use std::sync::Arc;

use mm_core::{Element, Geometry, Hybridisation, Winding};
use mm_query::{
    AtomPrimitive, BondPrimitive, Expr, Query, QueryAtomId, QueryBuilder, QueryError,
    QueryNeighbour,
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
        // An offset past the end, or inside a character, points to the end.
        let before = input.get(..self.offset).unwrap_or(input);
        let column = before.chars().count();
        format!("{}\n  {input}\n  {}^", self.kind, " ".repeat(column))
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
    #[error("a branch must follow an atom")]
    MisplacedBranch,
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
/// let glycerol = mm_parse::smiles::parse("OCC(O)CO")?.into_molecule();
/// let target = mm_query::Target::new(&glycerol)?;
/// assert_eq!(alcohol.matches(&target, Default::default()).count(), 3);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Returns an [`struct@Error`] with the byte offset of the problem if the
/// input is not valid SMARTS or uses a feature that is not supported.
pub fn parse(input: &str) -> Result<Query, Error> {
    let mut cursor = Cursor { input, pos: 0 };
    let query = pattern(&mut cursor, false)?;
    match cursor.peek() {
        None => Ok(query),
        Some(_) => Err(cursor.error(ErrorKind::Syntax)),
    }
}

/// A position in the input.
struct Cursor<'a> {
    input: &'a str,
    pos: usize,
}

impl Cursor<'_> {
    fn peek(&self) -> Option<char> {
        self.input[self.pos..].chars().next()
    }

    fn peek_second(&self) -> Option<char> {
        self.input[self.pos..].chars().nth(1)
    }

    fn rest(&self) -> &str {
        &self.input[self.pos..]
    }

    fn bump(&mut self) -> Option<char> {
        let c = self.peek()?;
        self.pos += c.len_utf8();
        Some(c)
    }

    /// Consumes `c` if it is the next character.
    fn eat(&mut self, c: char) -> bool {
        let found = self.peek() == Some(c);
        if found {
            self.pos += c.len_utf8();
        }
        found
    }

    /// Consumes `prefix` if the input continues with it.
    fn eat_str(&mut self, prefix: &str) -> bool {
        let found = self.rest().starts_with(prefix);
        if found {
            self.pos += prefix.len();
        }
        found
    }

    fn error(&self, kind: ErrorKind) -> Error {
        Error {
            offset: self.pos,
            kind,
        }
    }

    /// Reads a decimal number, if the next character is a digit.
    fn number(&mut self) -> Result<Option<u32>, Error> {
        let start = self.pos;
        let digits = self.rest().chars().take_while(char::is_ascii_digit).count();
        if digits == 0 {
            return Ok(None);
        }
        self.pos += digits;
        self.input[start..self.pos]
            .parse()
            .map(Some)
            .map_err(|_| Error {
                offset: start,
                kind: ErrorKind::NumberTooLarge,
            })
    }

    /// Reads a number that must fit in `T`.
    fn small<T: TryFrom<u32>>(&mut self, start: usize) -> Result<Option<T>, Error> {
        self.number()?
            .map(|n| {
                T::try_from(n).map_err(|_| Error {
                    offset: start,
                    kind: ErrorKind::NumberTooLarge,
                })
            })
            .transpose()
    }
}

// The structure: atoms, bonds, branches, ring closures and dots.

/// A bond as written: its expression, its direction mark, and its text,
/// which tells whether the two ends of a ring closure agree.
#[derive(Debug, Clone)]
struct WrittenBond<'a> {
    expr: Expr<BondPrimitive>,
    direction: Option<Direction>,
    text: &'a str,
    offset: usize,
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

/// An open ring closure: the atom, the bond written there, the offset of
/// the digit, and the index of the ring among the neighbours of the atom.
struct OpenRing<'a> {
    atom: QueryAtomId,
    bond: Option<WrittenBond<'a>>,
    offset: usize,
    place: usize,
}

/// What the reader knows about an atom beyond its expression.
struct WrittenAtom {
    id: QueryAtomId,
    offset: usize,
    /// The atoms bonded to this atom, in the order written. `None` is a
    /// ring that is not closed yet.
    neighbours: Vec<Option<QueryAtomId>>,
    /// Whether the atom was written bonded to the atom before it. That atom
    /// is then its first neighbour.
    reached: bool,
    chirality: Option<Winding>,
    /// Whether the atom has `H` or `H1` in its top-level conjunction, which
    /// `@` and `@@` count as a neighbour.
    one_hydrogen: bool,
}

/// Reads a pattern: atoms joined by bonds, branches, ring closures and
/// dots. A `nested` pattern is the inside of `$(...)`: it ends at the `)`
/// that closes no branch.
fn pattern(cursor: &mut Cursor<'_>, nested: bool) -> Result<Query, Error> {
    let start = cursor.pos;
    let mut builder = QueryBuilder::new();
    let mut atoms: Vec<WrittenAtom> = Vec::new();
    let mut previous: Option<QueryAtomId> = None;
    let mut pending: Option<WrittenBond<'_>> = None;
    // Open branches: the atom each returns to, the atom count when it
    // opened, and its offset.
    let mut branches: Vec<(QueryAtomId, usize, usize)> = Vec::new();
    let mut rings: HashMap<u8, OpenRing<'_>> = HashMap::new();
    // Bonds with a direction mark, from the first atom to the second.
    let mut directions: Vec<(QueryAtomId, QueryAtomId, Direction)> = Vec::new();
    // Bonds written as a single `=`, which `/` and `\` can give a geometry.
    let mut doubles: Vec<(QueryAtomId, QueryAtomId)> = Vec::new();

    loop {
        let offset = cursor.pos;
        let Some(c) = cursor.peek() else {
            if nested {
                return Err(Error {
                    offset: start,
                    kind: ErrorKind::UnclosedRecursion,
                });
            }
            break;
        };
        match c {
            '(' => {
                cursor.bump();
                // A branch with no atom before it groups components.
                let Some(atom) = previous else {
                    return Err(Error {
                        offset,
                        kind: ErrorKind::Unsupported("component grouping"),
                    });
                };
                if let Some(bond) = &pending {
                    return Err(misplaced_bond(bond.offset));
                }
                branches.push((atom, atoms.len(), offset));
            }
            ')' => {
                let Some((root, count, _)) = branches.pop() else {
                    if nested {
                        break;
                    }
                    return Err(cursor.error(ErrorKind::UnmatchedClose));
                };
                cursor.bump();
                if let Some(bond) = &pending {
                    return Err(misplaced_bond(bond.offset));
                }
                if atoms.len() == count {
                    return Err(Error {
                        offset,
                        kind: ErrorKind::EmptyBranch,
                    });
                }
                previous = Some(root);
            }
            '.' => {
                cursor.bump();
                if previous.is_none() || pending.is_some() {
                    return Err(Error {
                        offset,
                        kind: ErrorKind::MisplacedDot,
                    });
                }
                previous = None;
            }
            '0'..='9' | '%' => {
                let number = ring_number(cursor)?;
                let Some(atom) = previous else {
                    return Err(Error {
                        offset,
                        kind: ErrorKind::MisplacedRingNumber,
                    });
                };
                let bond = pending.take();
                match rings.remove(&number) {
                    None => {
                        let place = atoms[atom.index()].neighbours.len();
                        atoms[atom.index()].neighbours.push(None);
                        rings.insert(
                            number,
                            OpenRing {
                                atom,
                                bond,
                                offset,
                                place,
                            },
                        );
                    }
                    Some(open) => {
                        let at_close = bond;
                        if let (Some(a), Some(b)) = (plain(&open.bond), plain(&at_close))
                            && a.text != b.text
                        {
                            return Err(Error {
                                offset,
                                kind: ErrorKind::RingBondConflict(number),
                            });
                        }
                        // A direction applies from the atom it is written
                        // on. The bond starts at the atom that opened the
                        // ring, so a mark at the closing digit is reversed.
                        let reversed = at_close.clone().map(|mut b| {
                            b.direction = b.direction.map(Direction::reversed);
                            b
                        });
                        let written = plain(&open.bond)
                            .or(plain(&at_close))
                            .or(open.bond)
                            .or(reversed);
                        let opened = open.atom;
                        link(
                            &mut builder,
                            (opened, atom),
                            written,
                            offset,
                            &mut directions,
                            &mut doubles,
                        )?;
                        atoms[opened.index()].neighbours[open.place] = Some(atom);
                        atoms[atom.index()].neighbours.push(Some(opened));
                    }
                }
            }
            '-' | '=' | '#' | ':' | '~' | '@' | '/' | '\\' | '!' => {
                if previous.is_none() || pending.is_some() {
                    return Err(cursor.error(ErrorKind::MisplacedBond));
                }
                pending = Some(bond(cursor)?);
            }
            '$' => return Err(cursor.error(ErrorKind::Unsupported("the quadruple bond $"))),
            // The bracket of the outer atom ends before the `)`.
            ']' if nested => {
                return Err(Error {
                    offset: start,
                    kind: ErrorKind::UnclosedRecursion,
                });
            }
            _ => {
                let parsed = atom(cursor)?;
                let id = builder.add_atom(parsed.expr);
                if let Some(class) = parsed.class {
                    builder
                        .set_class(id, class)
                        .expect("the atom was just added");
                }
                atoms.push(WrittenAtom {
                    id,
                    offset,
                    neighbours: Vec::new(),
                    reached: previous.is_some(),
                    chirality: parsed.chirality,
                    one_hydrogen: parsed.one_hydrogen,
                });
                if let Some(prev) = previous {
                    link(
                        &mut builder,
                        (prev, id),
                        pending.take(),
                        offset,
                        &mut directions,
                        &mut doubles,
                    )?;
                    atoms[id.index()].neighbours.push(Some(prev));
                    atoms[prev.index()].neighbours.push(Some(id));
                }
                previous = Some(id);
            }
        }
    }

    if let Some(bond) = pending {
        return Err(misplaced_bond(bond.offset));
    }
    if let Some(&(_, _, at)) = branches.last() {
        return Err(Error {
            offset: at,
            kind: ErrorKind::UnclosedBranch,
        });
    }
    if let Some((&number, open)) = rings.iter().min_by_key(|(_, r)| r.offset) {
        return Err(Error {
            offset: open.offset,
            kind: ErrorKind::UnclosedRing(number),
        });
    }
    if atoms.is_empty() {
        return Err(Error {
            offset: start,
            kind: ErrorKind::Empty,
        });
    }
    centres(&mut builder, &atoms)?;
    double_bonds(&mut builder, &atoms, &directions, &doubles)?;
    Ok(builder.build())
}

/// Returns the bond written at one end of a ring closure if it has no
/// direction mark.
fn plain<'a>(bond: &Option<WrittenBond<'a>>) -> Option<WrittenBond<'a>> {
    bond.clone().filter(|b| b.direction.is_none())
}

/// Adds the bond between `a` and `b` as written. With nothing written, the
/// bond is single or aromatic.
fn link(
    builder: &mut QueryBuilder,
    (a, b): (QueryAtomId, QueryAtomId),
    written: Option<WrittenBond<'_>>,
    offset: usize,
    directions: &mut Vec<(QueryAtomId, QueryAtomId, Direction)>,
    doubles: &mut Vec<(QueryAtomId, QueryAtomId)>,
) -> Result<(), Error> {
    let expr = written
        .as_ref()
        .map_or_else(BondPrimitive::unwritten, |w| w.expr.clone());
    if expr == Expr::Primitive(BondPrimitive::Double) {
        doubles.push((a, b));
    }
    if let Some(direction) = written.as_ref().and_then(|w| w.direction) {
        directions.push((a, b, direction));
    }
    builder.add_bond(a, b, expr).map_err(|e| Error {
        offset,
        kind: e.into(),
    })?;
    Ok(())
}

fn misplaced_bond(offset: usize) -> Error {
    Error {
        offset,
        kind: ErrorKind::MisplacedBond,
    }
}

/// Reads a ring number: `1`, or `%12` for two digits.
fn ring_number(cursor: &mut Cursor<'_>) -> Result<u8, Error> {
    let offset = cursor.pos;
    if cursor.eat('%') {
        if cursor.peek() == Some('(') {
            return Err(cursor.error(ErrorKind::Unsupported("a ring number written as %(n)")));
        }
        let digits: String = cursor.rest().chars().take(2).collect();
        if digits.len() != 2 || !digits.chars().all(|c| c.is_ascii_digit()) {
            return Err(Error {
                offset,
                kind: ErrorKind::Syntax,
            });
        }
        cursor.pos += 2;
        return Ok(digits.parse().expect("two digits"));
    }
    let digit = cursor.bump().expect("the caller saw a digit");
    Ok(digit as u8 - b'0')
}

/// Sets the chirality of each atom written with `@` or `@@`.
fn centres(builder: &mut QueryBuilder, atoms: &[WrittenAtom]) -> Result<(), Error> {
    for atom in atoms {
        let Some(winding) = atom.chirality else {
            continue;
        };
        let fail = || Error {
            offset: atom.offset,
            kind: ErrorKind::ChiralityNeighbours,
        };
        let mut neighbours: Vec<QueryNeighbour> = atom
            .neighbours
            .iter()
            .map(|n| QueryNeighbour::Atom(n.expect("every ring is closed")))
            .collect();
        match (neighbours.len(), atom.one_hydrogen) {
            // With fewer than three neighbours, the mark cannot select a
            // configuration. RDKit also accepts it and ignores it.
            (0..=2, _) => continue,
            (4, false) => {}
            // The hydrogen, or the fourth neighbour that is not written,
            // takes the position of the atom itself: after the previous
            // atom, if there is one.
            (3, _) => neighbours.insert(usize::from(atom.reached), QueryNeighbour::Other),
            _ => return Err(fail()),
        }
        let neighbours: [QueryNeighbour; 4] = neighbours.try_into().map_err(|_| fail())?;
        builder
            .set_chirality(atom.id, neighbours, winding).map_err(|e| Error {
            offset: atom.offset,
            kind: e.into(),
        })?;
    }
    Ok(())
}

/// Sets the geometry of each `=` bond that has a `/` or `\` neighbour at
/// both ends, as the SMILES reader does.
fn double_bonds(
    builder: &mut QueryBuilder,
    atoms: &[WrittenAtom],
    directions: &[(QueryAtomId, QueryAtomId, Direction)],
    doubles: &[(QueryAtomId, QueryAtomId)],
) -> Result<(), Error> {
    if directions.is_empty() {
        return Ok(());
    }
    // For each marked bond, in both directions: whether the second atom is
    // above the first.
    let above: HashMap<(QueryAtomId, QueryAtomId), bool> = directions
        .iter()
        .flat_map(|&(a, b, d)| [((a, b), d == Direction::Up), ((b, a), d == Direction::Down)])
        .collect();
    // Finds a marked neighbour of `end` that is not `other`, and whether it
    // is above `end`.
    let marked = |end: QueryAtomId, other: QueryAtomId| {
        let mut found: Option<(QueryAtomId, bool)> = None;
        for n in atoms[end.index()].neighbours.iter().flatten() {
            let Some(&side) = above.get(&(end, *n)).filter(|_| *n != other) else {
                continue;
            };
            if found.is_some_and(|(_, earlier)| earlier == side) {
                return Err(Error {
                    offset: atoms[end.index()].offset,
                    kind: ErrorKind::ConflictingDirections,
                });
            }
            found.get_or_insert((*n, side));
        }
        Ok(found)
    };
    for &(a, b) in doubles {
        let (Some((beside_a, a_above)), Some((beside_b, b_above))) = (marked(a, b)?, marked(b, a)?)
        else {
            continue;
        };
        let geometry = if a_above == b_above {
            Geometry::Cis
        } else {
            Geometry::Trans
        };
        builder
            .set_double_bond((a, beside_a), (b, beside_b), geometry)
            .map_err(|e| Error {
                offset: atoms[a.index()].offset,
                kind: e.into(),
            })?;
    }
    Ok(())
}

// Bonds.

/// Reads a bond expression.
fn bond<'a>(cursor: &mut Cursor<'a>) -> Result<WrittenBond<'a>, Error> {
    let offset = cursor.pos;
    let direction = match cursor.peek() {
        Some('/') => Some(Direction::Up),
        Some('\\') => Some(Direction::Down),
        _ => None,
    };
    let expr = if direction.is_some() {
        cursor.bump();
        BondPrimitive::Single.into()
    } else {
        expression(cursor, bond_primitive, is_bond_primitive_start)?
    };
    if direction.is_some() && matches!(cursor.peek(), Some('/' | '\\' | '!' | '&' | ',' | ';')) {
        return Err(cursor.error(ErrorKind::NestedDirection));
    }
    Ok(WrittenBond {
        expr,
        direction,
        text: &cursor.input[offset..cursor.pos],
        offset,
    })
}

fn is_bond_primitive_start(c: char) -> bool {
    matches!(c, '-' | '=' | '#' | ':' | '~' | '@' | '!')
}

fn bond_primitive(cursor: &mut Cursor<'_>) -> Result<Expr<Item<BondPrimitive>>, Error> {
    let primitive = match cursor.peek() {
        Some('-') => BondPrimitive::Single,
        Some('=') => BondPrimitive::Double,
        Some('#') => BondPrimitive::Triple,
        Some(':') => BondPrimitive::Aromatic,
        Some('~') => BondPrimitive::Any,
        Some('@') => BondPrimitive::Ring,
        Some('/' | '\\') => return Err(cursor.error(ErrorKind::NestedDirection)),
        _ => return Err(cursor.error(ErrorKind::Syntax)),
    };
    cursor.bump();
    Ok(Expr::Primitive(Item::Primitive(primitive)))
}

// Expressions, for atoms and bonds.

/// Reads one operand of an expression. An element symbol is an
/// expression of two primitives, the element and its aromaticity, so that
/// `!c` and `[c,n]` apply to both together.
type Reader<P> = fn(&mut Cursor<'_>) -> Result<Expr<Item<P>>, Error>;

/// One operand of an expression: a primitive, or a mark that is not a
/// primitive (the chirality of an atom).
#[derive(Debug, Clone, PartialEq)]
enum Item<P> {
    Primitive(P),
    Chirality(Winding),
}

/// Reads an expression with the operators `!`, `&`, `,` and `;`. `starts`
/// tells whether a character can start a primitive, which gives the
/// implicit `&`.
fn expression<P>(
    cursor: &mut Cursor<'_>,
    primitive: Reader<P>,
    starts: fn(char) -> bool,
) -> Result<Expr<P>, Error> {
    let items = expression_items(cursor, primitive, starts)?;
    let (expr, chirality) = split_chirality(items, cursor.pos)?;
    match chirality {
        None => Ok(expr),
        Some(_) => Err(cursor.error(ErrorKind::Syntax)),
    }
}

/// Reads an expression and keeps the chirality marks in it.
fn expression_items<P>(
    cursor: &mut Cursor<'_>,
    primitive: Reader<P>,
    starts: fn(char) -> bool,
) -> Result<Expr<Item<P>>, Error> {
    // `;` binds most loosely, then `,`, then `&` and no operator.
    let mut low = Vec::new();
    loop {
        let mut or = Vec::new();
        loop {
            let mut and = Vec::new();
            loop {
                and.push(unary(cursor, primitive)?);
                if cursor.eat('&') {
                    continue;
                }
                if cursor.peek().is_some_and(starts) {
                    continue;
                }
                break;
            }
            or.push(flatten(and, Expr::And));
            if !cursor.eat(',') {
                break;
            }
        }
        low.push(flatten(or, Expr::Or));
        if !cursor.eat(';') {
            break;
        }
    }
    Ok(flatten(low, Expr::And))
}

fn unary<P>(cursor: &mut Cursor<'_>, primitive: Reader<P>) -> Result<Expr<Item<P>>, Error> {
    if cursor.eat('!') {
        return Ok(unary(cursor, primitive)?.negated());
    }
    primitive(cursor)
}

/// Returns the one operand, or the operands joined by `join`.
fn flatten<P>(mut items: Vec<Expr<P>>, join: fn(Vec<Expr<P>>) -> Expr<P>) -> Expr<P> {
    if items.len() == 1 {
        items.pop().expect("one item")
    } else {
        join(items)
    }
}

/// Removes the chirality marks from an expression. A mark is allowed only
/// as an operand of the top-level conjunction.
fn split_chirality<P>(
    expr: Expr<Item<P>>,
    offset: usize,
) -> Result<(Expr<P>, Option<Winding>), Error> {
    let nested = || Error {
        offset,
        kind: ErrorKind::NestedChirality,
    };
    let top = match expr {
        Expr::And(items) => items,
        other => vec![other],
    };
    let mut chirality = None;
    let mut kept = Vec::new();
    for item in top {
        match item {
            Expr::Primitive(Item::Chirality(w)) => {
                if chirality.replace(w).is_some() {
                    return Err(nested());
                }
            }
            other => kept.push(strip(other).ok_or_else(nested)?),
        }
    }
    let expr = match kept.len() {
        0 => Expr::And(Vec::new()),
        _ => flatten(kept, Expr::And),
    };
    Ok((expr, chirality))
}

/// Converts an expression with no chirality marks. Returns `None` if it has
/// one.
fn strip<P>(expr: Expr<Item<P>>) -> Option<Expr<P>> {
    Some(match expr {
        Expr::Primitive(Item::Primitive(p)) => Expr::Primitive(p),
        Expr::Primitive(Item::Chirality(_)) => return None,
        Expr::Not(inner) => strip(*inner)?.negated(),
        Expr::And(items) => Expr::And(items.into_iter().map(strip).collect::<Option<_>>()?),
        Expr::Or(items) => Expr::Or(items.into_iter().map(strip).collect::<Option<_>>()?),
    })
}

// Atoms.

struct ParsedAtom {
    expr: Expr<AtomPrimitive>,
    class: Option<u32>,
    chirality: Option<Winding>,
    one_hydrogen: bool,
}

/// Reads an atom, with or without brackets.
fn atom(cursor: &mut Cursor<'_>) -> Result<ParsedAtom, Error> {
    if cursor.peek() == Some('[') {
        return bracket_atom(cursor);
    }
    let offset = cursor.pos;
    let expr = if cursor.eat('*') {
        AtomPrimitive::Any.into()
    } else if cursor.eat('a') {
        AtomPrimitive::Aromatic.into()
    } else if cursor.eat('A') {
        AtomPrimitive::Aliphatic.into()
    } else if let Some(symbol) = ["Cl", "Br", "B", "C", "N", "O", "P", "S", "F", "I"]
        .into_iter()
        .find(|s| cursor.rest().starts_with(s))
    {
        cursor.pos += symbol.len();
        element_expr(symbol, false)
    } else if let Some(symbol) = ["b", "c", "n", "o", "p", "s"]
        .into_iter()
        .find(|s| cursor.rest().starts_with(s))
    {
        cursor.pos += symbol.len();
        element_expr(symbol, true)
    } else {
        return Err(Error {
            offset,
            kind: ErrorKind::Syntax,
        });
    };
    Ok(ParsedAtom {
        expr,
        class: None,
        chirality: None,
        one_hydrogen: false,
    })
}

/// Returns the expression of an element symbol: the element, and aromatic
/// or aliphatic.
fn element_expr(symbol: &str, aromatic: bool) -> Expr<AtomPrimitive> {
    let mut chars = symbol.chars();
    let first = chars.next().expect("symbols are not empty");
    let element = Element::from_symbol(&format!("{}{}", first.to_ascii_uppercase(), chars.as_str()))
        .expect("the caller passes a known symbol");
    let kind = if aromatic {
        AtomPrimitive::Aromatic
    } else {
        AtomPrimitive::Aliphatic
    };
    Expr::And(vec![AtomPrimitive::Element(element).into(), kind.into()])
}

/// Reads a bracket atom: `[CH2]`, `[c,n;!R]`, `[$(C=O):1]`.
fn bracket_atom(cursor: &mut Cursor<'_>) -> Result<ParsedAtom, Error> {
    let open = cursor.pos;
    cursor.bump();
    if cursor.peek() == Some(']') {
        return Err(cursor.error(ErrorKind::Syntax));
    }
    let items = expression_items(cursor, atom_primitive, is_atom_primitive_start)?;
    let (expr, chirality) = split_chirality(items, open)?;
    let class = if cursor.eat(':') {
        let at = cursor.pos;
        Some(cursor.number()?.ok_or(Error {
            offset: at,
            kind: ErrorKind::Syntax,
        })?)
    } else {
        None
    };
    if !cursor.eat(']') {
        let kind = if cursor.peek().is_none() {
            ErrorKind::UnclosedBracket
        } else {
            ErrorKind::Syntax
        };
        return Err(cursor.error(kind));
    }
    let one_hydrogen = expr
        .conjuncts()
        .any(|p| *p == AtomPrimitive::TotalHydrogens(1));
    Ok(ParsedAtom {
        expr,
        class,
        chirality,
        one_hydrogen,
    })
}

fn is_atom_primitive_start(c: char) -> bool {
    c.is_ascii_alphanumeric() || matches!(c, '*' | '#' | '$' | '@' | '+' | '-' | '^' | '!')
}

/// Reads one primitive of a bracket atom.
fn atom_primitive(cursor: &mut Cursor<'_>) -> Result<Expr<Item<AtomPrimitive>>, Error> {
    let offset = cursor.pos;
    let fail = |kind| Error { offset, kind };
    let Some(c) = cursor.peek() else {
        return Err(fail(ErrorKind::UnclosedBracket));
    };
    let primitive = match c {
        '*' => {
            cursor.bump();
            AtomPrimitive::Any
        }
        '#' => {
            cursor.bump();
            let number = cursor.number()?.ok_or_else(|| cursor.error(ErrorKind::Syntax))?;
            let element = Element::ALL
                .iter()
                .find(|e| u32::from(e.atomic_number()) == number)
                .ok_or(fail(ErrorKind::UnknownAtomicNumber(number)))?;
            AtomPrimitive::Element(*element)
        }
        '0'..='9' => AtomPrimitive::Isotope(cursor.small::<u16>(offset)?.expect("a digit")),
        '$' => {
            cursor.bump();
            if !cursor.eat('(') {
                return Err(cursor.error(ErrorKind::Syntax));
            }
            let inner = pattern(cursor, true)?;
            cursor.eat(')');
            AtomPrimitive::Recursive(Arc::new(inner))
        }
        '@' => {
            cursor.bump();
            let winding = if cursor.eat('@') {
                Winding::Clockwise
            } else if cursor.eat_str("TH1") {
                Winding::Anticlockwise
            } else if cursor.eat_str("TH2") {
                Winding::Clockwise
            } else if cursor.peek() == Some('?') {
                return Err(fail(ErrorKind::Unsupported("@?")));
            } else if ["TH", "AL", "SP", "TB", "OH"]
                .iter()
                .any(|class| cursor.rest().starts_with(class))
            {
                return Err(fail(ErrorKind::Unsupported(
                    "a chirality class other than @TH1 and @TH2",
                )));
            } else {
                Winding::Anticlockwise
            };
            return Ok(Expr::Primitive(Item::Chirality(winding)));
        }
        '+' | '-' => AtomPrimitive::Charge(charge(cursor, offset)?),
        '^' => {
            cursor.bump();
            let hybridisation = match cursor.number()? {
                Some(0) => Hybridisation::S,
                Some(1) => Hybridisation::Sp,
                Some(2) => Hybridisation::Sp2,
                Some(3) => Hybridisation::Sp3,
                _ => return Err(fail(ErrorKind::UnknownHybridisation)),
            };
            AtomPrimitive::Hybridisation(hybridisation)
        }
        'z' | 'Z' => return Err(fail(ErrorKind::Unsupported("the RDKit primitives z and Z"))),
        _ if c.is_ascii_alphabetic() => return letter_primitive(cursor),
        _ => return Err(fail(ErrorKind::Syntax)),
    };
    no_range(cursor)?;
    Ok(Expr::Primitive(Item::Primitive(primitive)))
}

/// Rejects a range after a primitive, an RDKit extension.
fn no_range(cursor: &Cursor<'_>) -> Result<(), Error> {
    match cursor.peek() {
        Some('{') => Err(cursor.error(ErrorKind::Unsupported("a range such as {2-3}"))),
        _ => Ok(()),
    }
}

/// Returns whether the next `H` is the hydrogen element: an `H` followed by
/// `]`, `+`, `-` or `:`.
fn hydrogen_element(cursor: &Cursor<'_>) -> bool {
    cursor.peek() == Some('H') && matches!(cursor.peek_second(), Some(']' | '+' | '-' | ':'))
}

/// Reads a primitive that starts with a letter: an element symbol, or one
/// of `H`, `D`, `X`, `R`, `a`, `A`, `h`, `r`, `v`, `x`.
fn letter_primitive(cursor: &mut Cursor<'_>) -> Result<Expr<Item<AtomPrimitive>>, Error> {
    let offset = cursor.pos;
    let fail = |kind| Error { offset, kind };
    // The first primitive in the brackets, after an optional isotope.
    let at_start = cursor.input[..offset]
        .trim_end_matches(|c: char| c.is_ascii_digit())
        .ends_with('[');
    if at_start && hydrogen_element(cursor) {
        cursor.bump();
        return Ok(Expr::Primitive(Item::Primitive(AtomPrimitive::Element(
            Element::Hydrogen,
        ))));
    }

    // An element symbol takes precedence, two letters before one.
    let rest = cursor.rest();
    let two: String = rest.chars().take(2).collect();
    let first = rest.chars().next().expect("a letter");
    let aromatic_two = ["se", "as", "te"].contains(&two.as_str());
    let element_two = two.len() == 2
        && first.is_ascii_uppercase()
        && two.chars().nth(1).is_some_and(|c| c.is_ascii_lowercase())
        && Element::from_symbol(&two).is_some();
    if aromatic_two || element_two {
        cursor.pos += 2;
        return Ok(items(element_expr(&two, aromatic_two)));
    }
    let one = first.to_string();
    let counted = |cursor: &mut Cursor<'_>, default: u8| -> Result<u8, Error> {
        Ok(cursor.small::<u8>(offset)?.unwrap_or(default))
    };
    let primitive = match first {
        'H' => {
            cursor.bump();
            AtomPrimitive::TotalHydrogens(counted(cursor, 1)?)
        }
        'h' => {
            cursor.bump();
            AtomPrimitive::ImplicitHydrogens(counted(cursor, 1)?)
        }
        'D' => {
            cursor.bump();
            AtomPrimitive::Degree(counted(cursor, 1)?)
        }
        'X' => {
            cursor.bump();
            AtomPrimitive::Connectivity(counted(cursor, 1)?)
        }
        'v' => {
            cursor.bump();
            AtomPrimitive::Valence(counted(cursor, 1)?)
        }
        'R' => {
            cursor.bump();
            cursor
                .small::<u8>(offset)?
                .map_or(AtomPrimitive::InRing, AtomPrimitive::RingCount)
        }
        'x' => {
            cursor.bump();
            cursor
                .small::<u8>(offset)?
                .map_or(AtomPrimitive::InRing, AtomPrimitive::RingBonds)
        }
        'r' => {
            cursor.bump();
            match cursor.number()? {
                None => AtomPrimitive::InRing,
                // `r0` is an atom in no ring.
                Some(0) => AtomPrimitive::RingCount(0),
                Some(size) => AtomPrimitive::SmallestRing(size),
            }
        }
        'a' => {
            cursor.bump();
            AtomPrimitive::Aromatic
        }
        'A' => {
            cursor.bump();
            AtomPrimitive::Aliphatic
        }
        'b' | 'c' | 'n' | 'o' | 'p' | 's' => {
            cursor.bump();
            return Ok(items(element_expr(&one, true)));
        }
        _ if first.is_ascii_uppercase() && Element::from_symbol(&one).is_some() => {
            cursor.bump();
            return Ok(items(element_expr(&one, false)));
        }
        _ => return Err(fail(ErrorKind::Syntax)),
    };
    no_range(cursor)?;
    Ok(Expr::Primitive(Item::Primitive(primitive)))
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

/// Reads a charge: `+`, `++`, `+2`, `-`, `--`, `-3`.
fn charge(cursor: &mut Cursor<'_>, offset: usize) -> Result<i8, Error> {
    let sign = cursor.bump().expect("the caller saw a sign");
    let magnitude = match cursor.small::<i8>(offset)? {
        Some(n) => n,
        None => {
            let mut n: i8 = 1;
            while cursor.eat(sign) {
                n = n.checked_add(1).ok_or(Error {
                    offset,
                    kind: ErrorKind::NumberTooLarge,
                })?;
            }
            n
        }
    };
    Ok(if sign == '-' { -magnitude } else { magnitude })
}
