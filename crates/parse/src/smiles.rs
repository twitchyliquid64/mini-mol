//! SMILES, the line notation for molecules: `CCO` for ethanol, `c1ccccc1`
//! for benzene. Read as the [OpenSMILES] specification describes.
//!
//! [OpenSMILES]: http://opensmiles.org/opensmiles.html
//!
//! A SMILES string is read into a [`Smiles`]: the [`Molecule`] it describes,
//! plus how it was written, which is not part of the molecule.
//!
//! - **Hydrogens.** Atoms of the organic subset (`B C N O P S F Cl Br I` and
//!   their aromatic forms) leave their hydrogens to be inferred, and they
//!   are, so every atom of the molecule has a known count. A bracket atom
//!   states its own: `[CH4]`, or `[C]` for none.
//! - **Aromaticity.** Lowercase atoms are joined by aromatic bonds, which
//!   the molecule holds in a Kekulé form ([`mm_core::kekule`]), each bond
//!   flagged [`Bond::is_aromatic`](mm_core::Bond::is_aromatic). Only bonds
//!   on rings can be aromatic: biphenyl's middle bond in `c1ccccc1c1ccccc1`
//!   is single. A lowercase atom on no aromatic ring, such as a lone `c`,
//!   is refused.
//! - **How it was written.** Ring-closure digits, atom classes (`[CH3:1]`)
//!   and the title after the SMILES are kept on the [`Smiles`], as is the
//!   order atoms were written in, which is their [`AtomId`] order.
//! - **Stereo.** Chirality (`@`, `@@`) and bond directions (`/`, `\`) are
//!   turned into the molecule's own stereo ([`mm_core::stereo`]), which does
//!   not depend on the order the SMILES was written in; see below. The
//!   marks themselves are also kept as written, on the [`Smiles`].
//!
//! Not read: the wildcard atom `*` (a molecule has no unknown element), the
//! quadruple bond `$`, and ring numbers above 99 (`%(123)`).
//!
//! [`write()`] goes the other way, from a [`Molecule`] to a SMILES string.
//!
//! # Stereo
//!
//! `@` and `@@` say which way an atom's neighbours run, anticlockwise or
//! clockwise, seen from the first of them, in the order they are written.
//! That order is: the atom written before it, then its hydrogen (`[C@@H]`)
//! or lone pair, then its ring-closure digits as written, then its branches
//! and the atom after it. It becomes a [`Tetrahedral`](mm_core::Tetrahedral)
//! on an atom with four neighbours, counting one hydrogen, or with three
//! and a lone pair (nitrogen's and sulfur's groups only, as in a sulfoxide
//! `C[S@](=O)CC`). `@TH1` and `@TH2` are read as `@` and `@@`. On any other
//! atom the mark is left uninterpreted, as are the other extended forms
//! (`@AL1`, `@SP1`, `@TB1`, `@OH1`), which a molecule cannot hold.
//!
//! `/` and `\` say which side of a double bond a neighbour is on: in
//! `F/C=C/F` the fluorines are on opposite sides, in `F/C=C\F` the same
//! side. A double bond with a marked neighbour at each end gets a
//! [`BondStereo`](mm_core::BondStereo); with a mark at one end only, none.
//! A mark on a ring-closure digit reads from the atom the digit is on.
//! Marks that put both neighbours of one end on the same side are refused.
//!
//! The structure (branches, ring closures, `.`) is read with an explicit
//! stack rather than by recursion, so deeply nested branches cannot
//! overflow the stack.

mod write;

use std::collections::HashMap;

use mm_core::{
    AromaticOrder, Atom, AtomId, AtomMap, BondError, BondId, BondMap, BondOrder, BuildError,
    Element, Geometry, Hydrogens, KekuleError, Molecule, MoleculeBuilder, Neighbour, Winding,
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

pub use write::write;

/// A molecule read from SMILES, with how it was written.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Smiles {
    molecule: Molecule,
    name: Option<String>,
    atoms: AtomMap<Written>,
    directions: BondMap<Option<Direction>>,
    ring_closures: Vec<RingClosure>,
}

/// What was written about one atom beyond the atom itself.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Written {
    offset: usize,
    class: Option<u32>,
    chirality: Option<Chirality>,
}

impl Smiles {
    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    pub fn into_molecule(self) -> Molecule {
        self.molecule
    }

    /// The title written after the SMILES, separated by whitespace, as in
    /// `CCO ethanol`.
    pub fn name(&self) -> Option<&str> {
        self.name.as_deref()
    }

    /// Where atom `id` was written: its byte offset in the SMILES.
    ///
    /// # Panics
    ///
    /// If `id` is not an atom of this molecule; so for the others.
    pub fn offset(&self, id: AtomId) -> usize {
        self.atoms[id].offset
    }

    /// The atom's class, as in `[CH3:1]`.
    pub fn atom_class(&self, id: AtomId) -> Option<u32> {
        self.atoms[id].class
    }

    /// The atom's chirality, as written. What it means for the molecule is
    /// on the atom: [`AtomRef::stereo`](mm_core::AtomRef::stereo).
    pub fn chirality(&self, id: AtomId) -> Option<&Chirality> {
        self.atoms[id].chirality.as_ref()
    }

    /// The direction written on bond `id`, `/` or `\`. It reads from the
    /// bond's first atom ([`Bond::atoms`](mm_core::Bond::atoms)), which is the
    /// one written first; for a ring closure, the atom that opened it, so a
    /// mark written where the ring closes is given turned round. What the
    /// marks mean for the molecule is on its double bonds:
    /// [`Bond::stereo`](mm_core::Bond::stereo).
    pub fn direction(&self, id: BondId) -> Option<Direction> {
        self.directions[id]
    }

    /// The bonds written as ring closures, in the order they were closed.
    pub fn ring_closures(&self) -> &[RingClosure] {
        &self.ring_closures
    }
}

/// An atom's chirality as written.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum Chirality {
    /// `@`: the neighbours after the first run anticlockwise.
    Anticlockwise,
    /// `@@`: clockwise.
    Clockwise,
    /// One of the extended forms, as written: `@TH1`, `@SP2`, `@OH15`.
    Extended(String),
}

/// A bond direction, for double-bond geometry: `F/C=C/F` is trans.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Direction {
    /// `/`
    Up,
    /// `\`
    Down,
}

/// A bond written as a ring closure: the `1`s of `C1CCCCC1`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct RingClosure {
    /// The ring number, 0 through 99.
    pub number: u8,
    pub bond: BondId,
}

/// Why a SMILES string could not be read.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("at offset {offset}: {kind}")]
pub struct Error {
    /// The byte offset in the input the problem was found at.
    pub offset: usize,
    pub kind: ErrorKind,
}

impl Error {
    /// The error for someone to read, with the SMILES it is in and a mark
    /// under where it was found:
    ///
    /// ```
    /// let input = "CC(C";
    /// let error = mm_parse::smiles::parse(input).unwrap_err();
    /// assert_eq!(error.pointed(input), "branch not closed\n  CC(C\n    ^");
    /// ```
    ///
    /// `input` is what was given to [`parse`]. The mark is placed by
    /// characters, not bytes, so it sits right under a title that is not
    /// ASCII.
    pub fn pointed(&self, input: &str) -> String {
        // An offset off the end, or inside a character, marks the end.
        let before = input.get(..self.offset).unwrap_or(input);
        let column = before.chars().count();
        format!("{}\n  {input}\n  {}^", self.kind, " ".repeat(column))
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum ErrorKind {
    #[error("not SMILES")]
    Syntax,
    #[error("unknown element {0:?}")]
    UnknownElement(String),
    #[error("the wildcard atom * is not supported")]
    Wildcard,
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

/// Reads one SMILES string. Anything after the first whitespace is its
/// title ([`Smiles::name`]), as in a `.smi` file's lines.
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

// The tokens, read with nom.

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
    /// As written: `C`, `Cl`, `c`, `se`, `*`.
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

/// `Cl`, `C`, `c`, `*`: an atom written without brackets.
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

/// `[13CH4]`, `[nH]`, `[Fe+2]`, `[C@@H:3]`.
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

/// Any element symbol, or an aromatic one: `se`, `as` and the lowercase
/// organic subset. Every letter is taken: nothing after the symbol in a
/// bracket starts with a lowercase letter.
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

/// `+`, `++`, `+2`, `-`, `--`, `-3`.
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

/// `1`, or `%12` for two digits.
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

// The structure, read token by token.

/// A bond as written: an order, or aromatic with the order left open.
#[derive(Debug, Clone, Copy)]
enum Link {
    Order(BondOrder),
    Aromatic,
}

#[derive(Default)]
struct Reader {
    /// The atoms, and every bond as single: enough to refuse a bad bond
    /// where it is written, and to find which bonds are on rings.
    skeleton: MoleculeBuilder,
    atoms: Vec<Written>,
    /// Each atom as written, and whether it was written lowercase.
    atom_values: Vec<(Atom, bool)>,
    /// Every bond, as written.
    links: Vec<(AtomId, AtomId, Link)>,
    /// The atom the next one bonds to.
    previous: Option<AtomId>,
    /// A bond symbol waiting for its second atom, and where it was.
    bond: Option<(char, usize)>,
    /// Open branches: the atom each returns to, the atom count when it
    /// opened, and where it opened.
    branches: Vec<(AtomId, usize, usize)>,
    /// For each atom, its neighbours in the order written, which `@` and
    /// `@@` count round. `None` holds the place of a ring not yet closed.
    neighbours: Vec<Vec<Option<AtomId>>>,
    /// For each atom, whether it was written bonded to the atom before it,
    /// which is then the first of its `neighbours`.
    reached: Vec<bool>,
    /// Open rings: the atom, the bond symbol written there, where, and the
    /// ring's place among the atom's `neighbours`.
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
                        // A direction reads from the atom it is written on;
                        // the bond runs from the atom that opened the ring.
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
        if symbol == "*" {
            return Err(fail(ErrorKind::Wildcard));
        }
        let mut chars = symbol.chars();
        let first = chars.next().expect("symbols are not empty");
        let element =
            Element::from_symbol(&format!("{}{}", first.to_ascii_uppercase(), chars.as_str()))
                .ok_or_else(|| fail(ErrorKind::UnknownElement(symbol.to_owned())))?;

        let mut atom = Atom::new(element);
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

    /// Bonds `a` to `b` as `symbol` says. With no symbol, or only a
    /// direction, the bond is aromatic between two aromatic atoms and
    /// single otherwise; an aromatic bond that turns out to be on no ring,
    /// as between biphenyl's rings in `c1ccccc1c1ccccc1`, is made single.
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
            Ok(molecule) => molecule,
            Err(BuildError::Kekule(e)) => {
                return Err(Error {
                    offset: self.atoms[e.atom.index()].offset,
                    kind: e.into(),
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
    /// Gives the builder the handedness of each atom written with `@` or
    /// `@@` that has four neighbours to be handed.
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
            let has_lone_pair = matches!(atom.element.group().number(), 15 | 16);
            let unwritten = match (neighbours.len(), atom.hydrogens) {
                (4, Some(0)) => None,
                (3, Some(1)) => Some(Neighbour::Hydrogen),
                (3, Some(0)) if has_lone_pair => Some(Neighbour::LonePair),
                _ => continue,
            };
            if let Some(unwritten) = unwritten {
                // It counts where the atom itself is written: after the
                // atom before it, if this one was reached from another.
                neighbours.insert(usize::from(self.reached[i]), unwritten);
            }
            let neighbours: [Neighbour; 4] = neighbours.try_into().expect("four, counted above");
            builder
                .set_tetrahedral(ids[i], neighbours, winding)
                .expect("the atom's own neighbours");
        }
    }

    /// Gives the builder the geometry of each double bond with a `/` or
    /// `\` neighbour at both ends.
    fn double_bond_geometries(&self, builder: &mut MoleculeBuilder) -> Result<(), Error> {
        // Whether the second atom is above the first, for both ways round
        // each marked bond.
        let mut above: HashMap<(AtomId, AtomId), bool> = HashMap::new();
        for &(a, b, direction) in &self.directions {
            above.insert((a, b), direction == Direction::Up);
            above.insert((b, a), direction == Direction::Down);
        }
        if above.is_empty() {
            return Ok(());
        }
        // A marked neighbour of `end` off the double bond, and whether it
        // is above `end`.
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
            let (Some((beside_a, a_above)), Some((beside_b, b_above))) =
                (marked(a, b)?, marked(b, a)?)
            else {
                continue;
            };
            let geometry = if a_above == b_above {
                Geometry::Cis
            } else {
                Geometry::Trans
            };
            // Refused only for an end with too many neighbours to be
            // planar, where the marks mean nothing.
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
