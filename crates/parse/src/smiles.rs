//! SMILES, the line notation for molecules: `CCO` for ethanol, `c1ccccc1`
//! for benzene. The parser follows the [OpenSMILES] specification.
//!
//! [OpenSMILES]: http://opensmiles.org/opensmiles.html
//!
//! [`parse`] parses a SMILES string into a [`Smiles`]. A [`Smiles`] has the
//! [`Molecule`] that the string describes, and details of how the string was
//! written, which are not part of the molecule.
//!
//! - **Hydrogens.** Atoms of the organic subset (`B C N O P S F Cl Br I` and
//!   their aromatic forms) have implicit hydrogens. The parser infers the
//!   counts, so every atom of the molecule has a known hydrogen count. A
//!   bracket atom specifies its own count: `[CH4]`, or `[C]` for none.
//! - **Aromaticity.** Lowercase atoms are connected by aromatic bonds. The
//!   molecule stores them in a Kekulé form ([`mm_core::kekule`]), with
//!   [`Bond::is_stated_aromatic`](mm_core::Bond::is_stated_aromatic) set on each bond.
//!   Only ring bonds can be aromatic: the bond between the rings of biphenyl
//!   in `c1ccccc1c1ccccc1` is single. The parser rejects a lowercase atom
//!   that is not in an aromatic ring, such as a single `c`.
//! - **Notation.** The [`Smiles`] keeps the ring-closure digits, the atom
//!   classes (`[CH3:1]`) and the title after the SMILES. The order in which
//!   the atoms are written is their [`AtomId`] order.
//! - **Stereo.** Chirality (`@`, `@@`) and bond directions (`/`, `\`) are
//!   converted to the stereo representation of the molecule
//!   ([`mm_core::stereo`]), which does not depend on the order in which the
//!   SMILES was written. See the section below. The [`Smiles`] also keeps
//!   the marks as written.
//!
//! - **Wildcards.** `*` is a wildcard atom
//!   ([`AtomKind::Wildcard`](mm_core::AtomKind::Wildcard)): an atom of no
//!   stated element, such as an attachment point. Its hydrogen count is
//!   never inferred: `*` has no hydrogens, and `[*H2]` has two. `[1*]` is a
//!   wildcard with the isotope label 1, and `[*:1]` is a wildcard with the
//!   atom class 1. A wildcard is never aromatic, and a bond to a
//!   wildcard with no symbol is a single bond, as in `*c1ccccc1` and
//!   `c1ccc2c(c1)*CC2`. The parser rejects a ring that has a Kekulé form
//!   only if the wildcard has a double bond, such as `c1cc*cc1`. RDKit
//!   reads this ring as aromatic.
//!
//! Not supported: an aromatic wildcard, the quadruple bond `$`, and ring
//! numbers above 99 (`%(123)`).
//!
//! [`write()`] does the reverse: it writes a [`Molecule`] as a SMILES
//! string. [`write_canonical`] writes the canonical SMILES: one string for
//! each molecule, independently of the order of its atoms.
//! [`write_with_classes`] also writes atom classes.
//!
//! [`parse_reaction`] parses a reaction SMILES, `reactants>agents>products`,
//! into a [`ReactionSmiles`].
//!
//! # Stereo
//!
//! `@` and `@@` specify the direction of the neighbours of an atom,
//! anticlockwise or clockwise, as seen from the first neighbour. The
//! neighbours are in the order in which they are written: the atom written
//! before this atom, then its hydrogen (`[C@@H]`) or lone pair, then its
//! ring-closure digits in order, then its branches and the atom after it.
//! The mark becomes a [`Tetrahedral`](mm_core::Tetrahedral) on an atom with
//! four neighbours (one of which can be a hydrogen), or with three
//! neighbours and a lone pair. The lone pair is accepted only for elements
//! of the nitrogen and sulfur groups, as in the sulfoxide `C[S@](=O)CC`.
//! `@TH1` and `@TH2` are read as `@` and `@@`. On any other atom, the mark is
//! not interpreted. The other extended forms (`@AL1`, `@SP1`, `@TB1`,
//! `@OH1`) are also not interpreted, because a molecule cannot represent
//! them.
//!
//! `/` and `\` specify the side of a double bond that a neighbour is on. In
//! `F/C=C/F` the fluorines are on opposite sides, and in `F/C=C\F` they are
//! on the same side. A double bond that has a marked neighbour at each end
//! gets a [`BondStereo`](mm_core::BondStereo). A double bond with a mark at
//! one end only gets none. A mark on a ring-closure digit is relative to the
//! atom that the digit is written on. Marks that put both neighbours of one
//! end on the same side are rejected if the other end has a marked
//! neighbour. If it has none, the marks can belong to another double bond,
//! as at the C=O of `O=C(/C=C/C)/C=C/C`.
//!
//! The parser reads the structure (branches, ring closures, `.`) with an
//! explicit stack and not by recursion, so deeply nested branches cannot
//! overflow the call stack.

mod reaction;
mod write;

use std::collections::HashMap;

use mm_core::{
    AromaticOrder, Atom, AtomId, AtomMap, BondError, BondId, BondMap, BondOrder, BuildError,
    CheckedMolecule, Element, Geometry, Hydrogens, KekuleError, Molecule, MoleculeBuilder,
    Neighbour, Winding,
};
use nom::{
    IResult, Parser,
    branch::alt,
    bytes::complete::{tag, take_while_m_n},
    character::complete::{
        char, digit1, one_of, satisfy, u8 as number_u8, u16 as number_u16, u32 as number_u32,
    },
    combinator::{cut, opt, recognize, value},
    multi::many1_count,
    sequence::{pair, preceded},
};
use thiserror::Error;

pub use reaction::{ReactionSmiles, parse_reaction};
pub use write::{write, write_canonical, write_with_classes};

/// A molecule parsed from SMILES, with details of how the SMILES was written.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Smiles {
    molecule: CheckedMolecule,
    name: Option<String>,
    atoms: AtomMap<Written>,
    directions: BondMap<Option<Direction>>,
    ring_closures: Vec<RingClosure>,
}

/// The details written for one atom that are not part of the atom itself.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Written {
    offset: usize,
    class: Option<u32>,
    chirality: Option<Chirality>,
}

impl Smiles {
    /// Returns the molecule. Every atom has a known hydrogen count.
    pub fn molecule(&self) -> &CheckedMolecule {
        &self.molecule
    }

    /// Returns the molecule and discards the details of the notation.
    pub fn into_molecule(self) -> Molecule {
        self.molecule.into_molecule()
    }

    /// Returns the molecule, with its check of the hydrogen counts, and
    /// discards the details of the notation.
    pub fn into_checked(self) -> CheckedMolecule {
        self.molecule
    }

    /// Returns the title written after the SMILES, separated from it by
    /// whitespace, as in `CCO ethanol`.
    pub fn name(&self) -> Option<&str> {
        self.name.as_deref()
    }

    /// Returns the byte offset in the SMILES at which atom `id` was written.
    ///
    /// # Panics
    ///
    /// Panics if `id` is not an atom of this molecule. The other methods that
    /// take an id panic in the same way.
    pub fn offset(&self, id: AtomId) -> usize {
        self.atoms[id].offset
    }

    /// Returns the class of the atom, as in `[CH3:1]`.
    pub fn atom_class(&self, id: AtomId) -> Option<u32> {
        self.atoms[id].class
    }

    /// Returns the chirality of the atom, as written. The stereo that it
    /// gives the molecule is on the atom:
    /// [`AtomRef::stereo`](mm_core::AtomRef::stereo).
    pub fn chirality(&self, id: AtomId) -> Option<&Chirality> {
        self.atoms[id].chirality.as_ref()
    }

    /// Returns the direction written on bond `id`, `/` or `\`.
    ///
    /// The direction is relative to the first atom of the bond
    /// ([`Bond::atoms`](mm_core::Bond::atoms)), which is the atom written
    /// first. For a ring closure, that is the atom that opened the ring, so a
    /// mark written at the closing digit is returned reversed. The stereo that
    /// the marks give the molecule is on its double bonds:
    /// [`Bond::stereo`](mm_core::Bond::stereo).
    pub fn direction(&self, id: BondId) -> Option<Direction> {
        self.directions[id]
    }

    /// Returns the bonds written as ring closures, in the order in which they
    /// were closed.
    pub fn ring_closures(&self) -> &[RingClosure] {
        &self.ring_closures
    }
}

/// The chirality of an atom, as written.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum Chirality {
    /// `@`: the neighbours after the first are in anticlockwise order.
    Anticlockwise,
    /// `@@`: the neighbours after the first are in clockwise order.
    Clockwise,
    /// One of the extended forms, as written: `@TH1`, `@SP2`, `@OH15`.
    Extended(String),
}

/// A bond direction, which specifies double-bond geometry: `F/C=C/F` is
/// trans.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Direction {
    /// `/`
    Up,
    /// `\`
    Down,
}

/// A bond written as a ring closure: the two `1` digits of `C1CCCCC1`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct RingClosure {
    /// The ring number, from 0 to 99.
    pub number: u8,
    pub bond: BondId,
}

/// The reason that a SMILES string could not be parsed.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("at offset {offset}: {kind}")]
pub struct Error {
    /// The byte offset in the input at which the error was found.
    pub offset: usize,
    pub kind: ErrorKind,
}

impl Error {
    /// Formats the error for display, with the SMILES and a caret under the
    /// position of the error:
    ///
    /// ```
    /// let input = "CC(C";
    /// let error = mm_parse::smiles::parse(input).unwrap_err();
    /// assert_eq!(error.pointed(input), "branch not closed\n  CC(C\n    ^");
    /// ```
    ///
    /// `input` must be the string that was given to [`parse`]. The caret is
    /// positioned by characters and not by bytes, so it is also correct after
    /// non-ASCII text.
    pub fn pointed(&self, input: &str) -> String {
        crate::pointed(&self.kind, self.offset, input)
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum ErrorKind {
    #[error("not SMILES")]
    Syntax,
    #[error("a reaction SMILES has exactly two '>'")]
    ReactionParts,
    #[error("unknown element {0:?}")]
    UnknownElement(String),
    #[error(
        "no arrangement of single and double bonds fits the aromatic atoms beside this wildcard atom, which cannot be aromatic"
    )]
    AromaticWildcard,
    #[error("the quadruple bond $ is not supported")]
    QuadrupleBond,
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
    #[error("ring {0} not closed")]
    UnclosedRing(u8),
    #[error("ring {0} is opened and closed with different bonds")]
    RingBondConflict(u8),
    #[error("an aromatic atom must be on an aromatic ring")]
    AromaticAtomWithoutRing,
    #[error("the / and \\ marks put both of this atom's neighbours on the same side")]
    ConflictingDirections,
    #[error(transparent)]
    Bond(#[from] BondError),
    #[error(transparent)]
    Kekule(#[from] KekuleError),
}

/// Parses one SMILES string and returns the molecule only. See [`parse`].
///
/// # Errors
///
/// Returns an [`struct@Error`] in the same cases as [`parse`].
///
/// # Examples
///
/// ```
/// use mm_parse::smiles;
///
/// let ethanol = smiles::molecule("OCC")?;
/// assert_eq!(ethanol.len(), 3);
/// assert_eq!(smiles::write_canonical(&ethanol), "CCO");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn molecule(input: &str) -> Result<CheckedMolecule, Error> {
    parse(input).map(Smiles::into_checked)
}

/// Parses one SMILES string. The text after the first whitespace is its
/// title ([`Smiles::name`]), as in the lines of a `.smi` file.
///
/// # Errors
///
/// Returns an [`struct@Error`] with the byte offset of the problem if the
/// input is not valid SMILES, uses a feature that is not supported, or
/// describes a molecule that cannot be built.
pub fn parse(input: &str) -> Result<Smiles, Error> {
    let end = input.find(char::is_whitespace).unwrap_or(input.len());
    let (text, title) = input.split_at(end);
    let name = Some(title.trim())
        .filter(|t| !t.is_empty())
        .map(str::to_owned);

    let mut reader = Reader::default();
    let mut rest = text;
    while !rest.is_empty() {
        let offset = text.len() - rest.len();
        let (next, token) = token(rest).map_err(|e| {
            let at = match &e {
                nom::Err::Error(e) | nom::Err::Failure(e) => text.len() - e.input.len(),
                nom::Err::Incomplete(_) => text.len(),
            };
            Error {
                offset: at,
                kind: ErrorKind::Syntax,
            }
        })?;
        reader.read(token, offset)?;
        rest = next;
    }
    reader.finish(name)
}

// Tokenizer, written with nom.

#[derive(Debug, Clone, PartialEq)]
enum Token<'a> {
    Atom(AtomToken<'a>),
    Bond(char),
    Ring(u8),
    Open,
    Close,
    Dot,
}

#[derive(Debug, Clone, PartialEq)]
struct AtomToken<'a> {
    /// The symbol as written: `C`, `Cl`, `c`, `se`, `*`.
    symbol: &'a str,
    /// `None` for an atom of the organic subset, written without brackets.
    bracket: Option<Bracket>,
}

#[derive(Debug, Clone, PartialEq)]
struct Bracket {
    isotope: Option<u16>,
    chirality: Option<Chirality>,
    hydrogens: u8,
    charge: i8,
    class: Option<u32>,
}

fn token(input: &str) -> IResult<&str, Token<'_>> {
    alt((
        bracket_atom.map(Token::Atom),
        organic_atom.map(Token::Atom),
        one_of("-=#$:/\\").map(Token::Bond),
        ring_number.map(Token::Ring),
        value(Token::Open, char('(')),
        value(Token::Close, char(')')),
        value(Token::Dot, char('.')),
    ))
    .parse(input)
}

/// Parses an atom written without brackets: `Cl`, `C`, `c`, `*`.
fn organic_atom(input: &str) -> IResult<&str, AtomToken<'_>> {
    alt((
        tag("Cl"),
        tag("Br"),
        recognize(one_of("BCNOSPFI")),
        recognize(one_of("bcnops")),
        tag("*"),
    ))
    .map(|symbol| AtomToken {
        symbol,
        bracket: None,
    })
    .parse(input)
}

/// Parses a bracket atom: `[13CH4]`, `[nH]`, `[Fe+2]`, `[C@@H:3]`.
fn bracket_atom(input: &str) -> IResult<&str, AtomToken<'_>> {
    let (input, _) = char('[').parse(input)?;
    let (input, (isotope, symbol, chirality, hydrogens, charge, class, _)) = cut((
        opt(number_u16),
        bracket_symbol,
        opt(chirality),
        opt(preceded(char('H'), opt(number_u8)).map(|n| n.unwrap_or(1))),
        opt(charge),
        opt(preceded(char(':'), number_u32)),
        char(']'),
    ))
    .parse(input)?;
    Ok((
        input,
        AtomToken {
            symbol,
            bracket: Some(Bracket {
                isotope,
                chirality,
                hydrogens: hydrogens.unwrap_or(0),
                charge: charge.unwrap_or(0),
                class,
            }),
        },
    ))
}

/// Parses any element symbol, or an aromatic symbol: `se`, `as` and the
/// lowercase organic subset. It consumes a lowercase letter after an
/// uppercase one, because nothing after the symbol in a bracket starts with
/// a lowercase letter.
fn bracket_symbol(input: &str) -> IResult<&str, &str> {
    alt((
        tag("se"),
        tag("as"),
        recognize(one_of("bcnops")),
        tag("*"),
        recognize(pair(
            satisfy(|c| c.is_ascii_uppercase()),
            opt(satisfy(|c| c.is_ascii_lowercase())),
        )),
    ))
    .parse(input)
}

fn chirality(input: &str) -> IResult<&str, Chirality> {
    recognize(pair(
        alt((tag("@@"), tag("@"))),
        opt(pair(
            alt((tag("TH"), tag("AL"), tag("SP"), tag("TB"), tag("OH"))),
            digit1,
        )),
    ))
    .map(|written: &str| match written {
        "@" => Chirality::Anticlockwise,
        "@@" => Chirality::Clockwise,
        _ => Chirality::Extended(written.to_owned()),
    })
    .parse(input)
}

/// Parses a charge: `+`, `++`, `+2`, `-`, `--`, `-3`.
fn charge(input: &str) -> IResult<&str, i8> {
    let magnitude = |sign: char| {
        alt((
            preceded(char(sign), number_u8),
            many1_count(char(sign)).map(|n| u8::try_from(n).unwrap_or(u8::MAX)),
        ))
    };
    alt((
        magnitude('+').map_opt(|n| i8::try_from(n).ok()),
        magnitude('-').map_opt(|n| i8::try_from(n).ok().map(|n: i8| -n)),
    ))
    .parse(input)
}

/// Parses a ring number: `1`, or `%12` for two digits.
fn ring_number(input: &str) -> IResult<&str, u8> {
    alt((
        preceded(
            char('%'),
            take_while_m_n(2, 2, |c: char| c.is_ascii_digit()),
        )
        .map_res(str::parse),
        satisfy(|c| c.is_ascii_digit()).map(|c| c as u8 - b'0'),
    ))
    .parse(input)
}

// Builds the structure from the tokens, one token at a time.

/// A bond as written: an order, or aromatic with no order given.
#[derive(Debug, Clone, Copy)]
enum Link {
    Order(BondOrder),
    Aromatic,
}

#[derive(Default)]
struct Reader {
    /// The atoms, with every bond as a single bond. This is sufficient to
    /// reject an invalid bond at the position where it is written, and to
    /// find the ring bonds.
    skeleton: MoleculeBuilder,
    atoms: Vec<Written>,
    /// Each atom as written, and `true` if it was written in lowercase.
    atom_values: Vec<(Atom, bool)>,
    /// Every bond, as written.
    links: Vec<(AtomId, AtomId, Link)>,
    /// The atom that the next atom bonds to.
    previous: Option<AtomId>,
    /// A bond symbol that has no second atom yet, and its offset.
    bond: Option<(char, usize)>,
    /// Open branches: the atom that each returns to, the atom count when it
    /// opened, and its offset.
    branches: Vec<(AtomId, usize, usize)>,
    /// For each atom, its neighbours in the order written. `@` and `@@` are
    /// relative to this order. `None` is a placeholder for a ring that is
    /// not yet closed.
    neighbours: Vec<Vec<Option<AtomId>>>,
    /// For each atom, `true` if it was written bonded to the atom before it.
    /// That atom is then the first of its `neighbours`.
    reached: Vec<bool>,
    /// Open rings: the atom, the bond symbol written there, its offset, and
    /// the index of the ring among the `neighbours` of the atom.
    rings: HashMap<u8, (AtomId, Option<char>, usize, usize)>,
    directions: Vec<(AtomId, AtomId, Direction)>,
    closures: Vec<(u8, AtomId, AtomId)>,
}

impl Reader {
    fn read(&mut self, token: Token<'_>, offset: usize) -> Result<(), Error> {
        let fail = |kind| Err(Error { offset, kind });
        match token {
            Token::Atom(atom) => {
                let atom = self.atom(atom, offset)?;
                if let Some(previous) = self.previous {
                    let bond = self.bond.take().map(|(symbol, _)| symbol);
                    self.link(previous, atom, bond, offset)?;
                    self.neighbours[atom.index()].push(Some(previous));
                    self.neighbours[previous.index()].push(Some(atom));
                }
                self.previous = Some(atom);
            }
            Token::Bond(symbol) => {
                if symbol == '$' {
                    return fail(ErrorKind::QuadrupleBond);
                }
                if self.previous.is_none() || self.bond.is_some() {
                    return fail(ErrorKind::MisplacedBond);
                }
                self.bond = Some((symbol, offset));
            }
            Token::Ring(number) => {
                let Some(atom) = self.previous else {
                    return fail(ErrorKind::MisplacedRingNumber);
                };
                let bond = self.bond.take().map(|(symbol, _)| symbol);
                match self.rings.remove(&number) {
                    None => {
                        let place = self.neighbours[atom.index()].len();
                        self.neighbours[atom.index()].push(None);
                        self.rings.insert(number, (atom, bond, offset, place));
                    }
                    Some((opened, at_open, _, place)) => {
                        let order = |s: Option<char>| s.filter(|s| !matches!(s, '/' | '\\'));
                        if let (Some(a), Some(b)) = (order(at_open), order(bond))
                            && a != b
                        {
                            return fail(ErrorKind::RingBondConflict(number));
                        }
                        // A direction applies from the atom it is written on.
                        // The bond starts at the atom that opened the ring.
                        let turned = bond.map(|s| if s == '/' { '\\' } else { '/' });
                        let symbol = order(at_open).or(order(bond)).or(at_open).or(turned);
                        self.link(opened, atom, symbol, offset)?;
                        self.neighbours[opened.index()][place] = Some(atom);
                        self.neighbours[atom.index()].push(Some(opened));
                        self.closures.push((number, opened, atom));
                    }
                }
            }
            Token::Open => {
                let Some(atom) = self.previous else {
                    return fail(ErrorKind::MisplacedBranch);
                };
                if let Some((_, at)) = self.bond {
                    return Err(misplaced_bond(at));
                }
                self.branches.push((atom, self.atoms.len(), offset));
            }
            Token::Close => {
                let Some((root, count, _)) = self.branches.pop() else {
                    return fail(ErrorKind::UnmatchedClose);
                };
                if let Some((_, at)) = self.bond {
                    return Err(misplaced_bond(at));
                }
                if self.atoms.len() == count {
                    return fail(ErrorKind::EmptyBranch);
                }
                self.previous = Some(root);
            }
            Token::Dot => {
                if self.previous.is_none() || self.bond.is_some() {
                    return fail(ErrorKind::MisplacedDot);
                }
                self.previous = None;
            }
        }
        Ok(())
    }

    fn atom(&mut self, token: AtomToken<'_>, offset: usize) -> Result<AtomId, Error> {
        let fail = |kind| Error { offset, kind };
        let symbol = token.symbol;
        let mut chars = symbol.chars();
        let first = chars.next().expect("symbols are not empty");
        // A wildcard without brackets has no hydrogens.
        let mut atom = if symbol == "*" {
            Atom::wildcard()
        } else {
            Element::from_symbol(&format!("{}{}", first.to_ascii_uppercase(), chars.as_str()))
                .map(Atom::new)
                .ok_or_else(|| fail(ErrorKind::UnknownElement(symbol.to_owned())))?
        };
        let mut written = Written {
            offset,
            class: None,
            chirality: None,
        };
        if let Some(bracket) = token.bracket {
            atom.isotope = bracket.isotope;
            atom.hydrogens = Some(bracket.hydrogens);
            atom.charge = bracket.charge;
            written.class = bracket.class;
            written.chirality = bracket.chirality;
        }
        self.atoms.push(written);
        self.neighbours.push(Vec::new());
        self.reached.push(self.previous.is_some());
        self.atom_values.push((atom, first.is_ascii_lowercase()));
        Ok(self.skeleton.add_atom(atom))
    }

    /// Bonds `a` to `b` as `symbol` specifies. With no symbol, or with only a
    /// direction, the bond is aromatic between two aromatic atoms and single
    /// otherwise. If an aromatic bond is not in a ring, the parser later
    /// changes it to a single bond. An example is the bond between the rings
    /// of biphenyl in `c1ccccc1c1ccccc1`.
    fn link(
        &mut self,
        a: AtomId,
        b: AtomId,
        symbol: Option<char>,
        offset: usize,
    ) -> Result<(), Error> {
        let both_aromatic = self.atom_values[a.index()].1 && self.atom_values[b.index()].1;
        let link = match symbol {
            Some('-') => Link::Order(BondOrder::Single),
            Some('=') => Link::Order(BondOrder::Double),
            Some('#') => Link::Order(BondOrder::Triple),
            Some(':') => Link::Aromatic,
            _ if both_aromatic => Link::Aromatic,
            _ => Link::Order(BondOrder::Single),
        };
        self.skeleton
            .add_bond(a, b, BondOrder::Single)
            .map_err(|e| Error {
                offset,
                kind: e.into(),
            })?;
        self.links.push((a, b, link));
        match symbol {
            Some('/') => self.directions.push((a, b, Direction::Up)),
            Some('\\') => self.directions.push((a, b, Direction::Down)),
            _ => {}
        }
        Ok(())
    }

    fn finish(mut self, name: Option<String>) -> Result<Smiles, Error> {
        if let Some((_, at)) = self.bond {
            return Err(misplaced_bond(at));
        }
        if let Some(&(_, _, at)) = self.branches.last() {
            return Err(Error {
                offset: at,
                kind: ErrorKind::UnclosedBranch,
            });
        }
        if let Some((&number, &(_, _, at, _))) = self.rings.iter().min_by_key(|(_, r)| r.2) {
            return Err(Error {
                offset: at,
                kind: ErrorKind::UnclosedRing(number),
            });
        }

        let skeleton = std::mem::take(&mut self.skeleton)
            .build(Hydrogens::AsStated)
            .expect("single bonds always have a Kekulé form");
        let on_ring = |a, b| {
            let bond = skeleton.bond_between(a, b).expect("bonded when read");
            bond.is_in_ring()
        };
        let mut builder = MoleculeBuilder::new();
        let mut aromatic_bonds = vec![false; self.atom_values.len()];
        let ids: Vec<AtomId> = self
            .atom_values
            .iter()
            .map(|&(atom, _)| builder.add_atom(atom))
            .collect();
        for &(a, b, link) in &self.links {
            match link {
                Link::Aromatic if on_ring(a, b) => {
                    builder
                        .add_aromatic_bond(a, b, AromaticOrder::Open)
                        .expect("checked on the skeleton");
                    aromatic_bonds[a.index()] = true;
                    aromatic_bonds[b.index()] = true;
                }
                Link::Aromatic => builder
                    .add_bond(a, b, BondOrder::Single)
                    .expect("checked on the skeleton"),
                Link::Order(order) => builder
                    .add_bond(a, b, order)
                    .expect("checked on the skeleton"),
            }
        }
        let unbonded = self
            .atom_values
            .iter()
            .zip(&aromatic_bonds)
            .position(|(&(_, lower), &bonded)| lower && !bonded);
        if let Some(i) = unbonded {
            return Err(Error {
                offset: self.atoms[i].offset,
                kind: ErrorKind::AromaticAtomWithoutRing,
            });
        }

        self.tetrahedral_centres(&ids, &mut builder);
        self.double_bond_geometries(&mut builder)?;

        let molecule = match builder.build(Hydrogens::Infer) {
            // An organic subset atom gets an inferred count, and a bracket
            // atom states its count. Every count is therefore known.
            Ok(molecule) => molecule
                .checked()
                .expect("SMILES gives a hydrogen count for each atom"),
            Err(BuildError::Kekule(e)) => {
                return Err(match self.wildcard_beside(e.atom, &on_ring) {
                    Some(wildcard) => Error {
                        offset: self.atoms[wildcard.index()].offset,
                        kind: ErrorKind::AromaticWildcard,
                    },
                    None => Error {
                        offset: self.atoms[e.atom.index()].offset,
                        kind: e.into(),
                    },
                });
            }
            Err(BuildError::Stereo(e)) => unreachable!("stereo is set once every bond is in: {e}"),
        };

        let bond = |a, b| {
            let bond = molecule.bond_between(a, b).expect("bonded when read");
            bond.id()
        };
        let mut directions = BondMap::new(&molecule, None);
        for &(a, b, direction) in &self.directions {
            directions[bond(a, b)] = Some(direction);
        }
        let ring_closures = self
            .closures
            .iter()
            .map(|&(number, a, b)| RingClosure {
                number,
                bond: bond(a, b),
            })
            .collect();
        Ok(Smiles {
            molecule,
            name,
            atoms: self.atoms.into(),
            directions,
            ring_closures,
        })
    }
}

impl Reader {
    /// Returns the first wildcard that is bonded to the group of aromatic
    /// atoms of `start`. The group is each atom that aromatic ring bonds
    /// connect to `start`. `on_ring` returns `true` for a ring bond.
    ///
    /// The group has no Kekulé form. RDKit gives such a group a Kekulé
    /// form with a double bond to the wildcard. The parser does not, so
    /// the error names the wildcard.
    fn wildcard_beside(
        &self,
        start: AtomId,
        on_ring: &impl Fn(AtomId, AtomId) -> bool,
    ) -> Option<AtomId> {
        let mut group = vec![start];
        let mut next = 0;
        while let Some(&atom) = group.get(next) {
            next += 1;
            for &(a, b, link) in &self.links {
                let other = match (a == atom, b == atom) {
                    (true, _) => b,
                    (_, true) => a,
                    _ => continue,
                };
                if matches!(link, Link::Aromatic) && on_ring(a, b) && !group.contains(&other) {
                    group.push(other);
                }
            }
        }
        let is_wildcard = |id: AtomId| self.atom_values[id.index()].0.is_wildcard();
        self.links
            .iter()
            .flat_map(|&(a, b, _)| [(a, b), (b, a)])
            .filter(|&(wildcard, other)| is_wildcard(wildcard) && group.contains(&other))
            .map(|(wildcard, _)| wildcard)
            .min()
    }

    /// Sets on the builder the tetrahedral stereo of each atom written with
    /// `@` or `@@` that has four neighbours, counting one hydrogen or one
    /// lone pair.
    fn tetrahedral_centres(&self, ids: &[AtomId], builder: &mut MoleculeBuilder) {
        for (i, written) in self.atoms.iter().enumerate() {
            let winding = match &written.chirality {
                Some(Chirality::Anticlockwise) => Winding::Anticlockwise,
                Some(Chirality::Clockwise) => Winding::Clockwise,
                Some(Chirality::Extended(form)) if form == "@TH1" => Winding::Anticlockwise,
                Some(Chirality::Extended(form)) if form == "@TH2" => Winding::Clockwise,
                _ => continue,
            };
            let atom = self.atom_values[i].0;
            let mut neighbours: Vec<Neighbour> = self.neighbours[i]
                .iter()
                .map(|n| Neighbour::Atom(n.expect("every ring is closed")))
                .collect();
            let has_lone_pair = atom
                .element()
                .is_some_and(Element::can_have_lone_pair_centre);
            let unwritten = match (neighbours.len(), atom.hydrogens) {
                (4, Some(0)) => None,
                (3, Some(1)) => Some(Neighbour::Hydrogen),
                (3, Some(0)) if has_lone_pair => Some(Neighbour::LonePair),
                _ => continue,
            };
            if let Some(unwritten) = unwritten {
                // The implicit neighbour takes the position of the atom
                // itself: after the previous atom, if there is one.
                neighbours.insert(usize::from(self.reached[i]), unwritten);
            }
            let neighbours: [Neighbour; 4] = neighbours.try_into().expect("four, counted above");
            builder
                .set_tetrahedral(ids[i], neighbours, winding)
                .expect("the atom's own neighbours");
        }
    }

    /// Sets on the builder the geometry of each double bond that has a `/`
    /// or `\` neighbour at both ends.
    fn double_bond_geometries(&self, builder: &mut MoleculeBuilder) -> Result<(), Error> {
        // For each marked bond, in both directions: whether the second atom
        // is above the first.
        let mut above: HashMap<(AtomId, AtomId), bool> = HashMap::new();
        for &(a, b, direction) in &self.directions {
            above.insert((a, b), direction == Direction::Up);
            above.insert((b, a), direction == Direction::Down);
        }
        if above.is_empty() {
            return Ok(());
        }
        // Finds a marked neighbour of `end` that is not on the double bond,
        // and whether it is above `end`.
        let marked = |end: AtomId, other: AtomId| {
            let mut found: Option<(AtomId, bool)> = None;
            for n in self.neighbours[end.index()].iter().flatten() {
                let Some(&side) = above.get(&(end, *n)).filter(|_| *n != other) else {
                    continue;
                };
                if found.is_some_and(|(_, earlier)| earlier == side) {
                    return Err(Error {
                        offset: self.atoms[end.index()].offset,
                        kind: ErrorKind::ConflictingDirections,
                    });
                }
                found.get_or_insert((*n, side));
            }
            Ok(found)
        };
        for &(a, b, link) in &self.links {
            if !matches!(link, Link::Order(BondOrder::Double)) {
                continue;
            }
            // A bond with no marked neighbour at one end has no stereo.
            // The marks at its other end can then belong to another double
            // bond, as at the C=O of dibenzylideneacetone, so they are not
            // checked.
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
            // This fails only if an end has too many neighbours to be
            // planar. Then the marks have no meaning.
            let _ = builder.set_bond_stereo((a, beside_a), (b, beside_b), geometry);
        }
        Ok(())
    }
}

fn misplaced_bond(offset: usize) -> Error {
    Error {
        offset,
        kind: ErrorKind::MisplacedBond,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bracket(input: &str) -> Bracket {
        bracket_atom(input).unwrap().1.bracket.unwrap()
    }

    #[test]
    fn charges() {
        for (written, expected) in [
            ("+", 1),
            ("++", 2),
            ("+3", 3),
            ("-", -1),
            ("--", -2),
            ("-2", -2),
        ] {
            assert_eq!(charge(written), Ok(("", expected)), "{written}");
        }
    }

    #[test]
    fn bracket_atoms() {
        let b = bracket("[13CH4]");
        assert_eq!((b.isotope, b.hydrogens, b.charge), (Some(13), 4, 0));
        let b = bracket("[C@@H:12]");
        assert_eq!(b.chirality, Some(Chirality::Clockwise));
        assert_eq!((b.hydrogens, b.class), (1, Some(12)));
        let b = bracket("[Fe+2]");
        assert_eq!((b.hydrogens, b.charge), (0, 2));
        assert_eq!(
            bracket("[C@TH2]").chirality,
            Some(Chirality::Extended("@TH2".into()))
        );
        assert_eq!(bracket_atom("[se]").unwrap().1.symbol, "se");
        assert_eq!(bracket_atom("[Sc]").unwrap().1.symbol, "Sc");
        assert_eq!(bracket_atom("[Hg]").unwrap().1.symbol, "Hg");
        assert!(bracket_atom("[C").is_err());
    }

    #[test]
    fn organic_atoms_take_the_longest_symbol() {
        assert_eq!(
            organic_atom("Clc").unwrap(),
            (
                "c",
                AtomToken {
                    symbol: "Cl",
                    bracket: None
                }
            )
        );
        assert_eq!(organic_atom("Sc").unwrap().0, "c");
        assert!(organic_atom("Xe").is_err());
    }

    #[test]
    fn ring_numbers() {
        assert_eq!(ring_number("1C"), Ok(("C", 1)));
        assert_eq!(ring_number("%12"), Ok(("", 12)));
        assert!(ring_number("%1").is_err());
    }
}
