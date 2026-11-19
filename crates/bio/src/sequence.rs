//! Sequences of DNA, RNA and protein, and translating the one into the
//! other.
//!
//! None of this looks at a molecule. A [`NucleicSequence`] or an
//! [`AminoSequence`] is read from a string, made from the bases or amino
//! acids themselves, or read off a chain found in a molecule
//! ([`NucleicAcid::sequence`](crate::NucleicAcid::sequence),
//! [`Peptide::sequence`](crate::Peptide::sequence)). Going the other way,
//! [`build`](crate::build) makes the molecule a sequence spells.

use std::fmt;
use std::str::FromStr;

use crate::{AminoAcid, Nucleobase};

/// Which nucleic acid a sequence is of.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum NucleicKind {
    Dna,
    Rna,
}

/// The bases of one strand, 5′ to 3′. A base that is not known is `None`,
/// written `N`.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct NucleicSequence {
    kind: NucleicKind,
    bases: Vec<Option<Nucleobase>>,
}

/// Why a string is not a sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SequenceError {
    /// A letter that is not one of `ACGTUN`, and where it is.
    NotABase(char, usize),
    /// A letter that is not the code of one of the twenty amino acids or
    /// `X`, and where it is.
    NotAnAminoAcid(char, usize),
    /// Both `T` and `U`, so neither DNA nor RNA.
    ThymineAndUracil,
}

impl fmt::Display for SequenceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SequenceError::NotABase(letter, at) => {
                write!(
                    f,
                    "'{letter}' at position {at} is not one of A, C, G, T, U or N"
                )
            }
            SequenceError::NotAnAminoAcid(letter, at) => {
                write!(
                    f,
                    "'{letter}' at position {at} is not the letter of an amino acid, or X"
                )
            }
            SequenceError::ThymineAndUracil => {
                write!(f, "a sequence has T or U, not both")
            }
        }
    }
}

impl std::error::Error for SequenceError {}

impl NucleicSequence {
    pub fn new(
        kind: NucleicKind,
        bases: impl IntoIterator<Item = Option<Nucleobase>>,
    ) -> NucleicSequence {
        NucleicSequence {
            kind,
            bases: bases.into_iter().collect(),
        }
    }

    pub fn kind(&self) -> NucleicKind {
        self.kind
    }

    pub fn bases(&self) -> &[Option<Nucleobase>] {
        &self.bases
    }

    pub fn len(&self) -> usize {
        self.bases.len()
    }

    pub fn is_empty(&self) -> bool {
        self.bases.is_empty()
    }

    /// The base that pairs with each base, in the same order, so read 3′
    /// to 5′. A pairs with T in DNA and U in RNA.
    pub fn complement(&self) -> NucleicSequence {
        let for_a = match self.kind {
            NucleicKind::Dna => Nucleobase::T,
            NucleicKind::Rna => Nucleobase::U,
        };
        let pair = |base| match base {
            Nucleobase::A => for_a,
            Nucleobase::T | Nucleobase::U => Nucleobase::A,
            Nucleobase::C => Nucleobase::G,
            Nucleobase::G => Nucleobase::C,
        };
        NucleicSequence::new(self.kind, self.bases.iter().map(|base| base.map(pair)))
    }

    /// The other strand of the double helix, 5′ to 3′.
    pub fn reverse_complement(&self) -> NucleicSequence {
        let mut other = self.complement();
        other.bases.reverse();
        other
    }

    /// The same sequence as RNA: each T becomes U. This is transcription
    /// read off the coding strand.
    pub fn to_rna(&self) -> NucleicSequence {
        self.with(NucleicKind::Rna, Nucleobase::T, Nucleobase::U)
    }

    /// The same sequence as DNA: each U becomes T.
    pub fn to_dna(&self) -> NucleicSequence {
        self.with(NucleicKind::Dna, Nucleobase::U, Nucleobase::T)
    }

    fn with(&self, kind: NucleicKind, from: Nucleobase, to: Nucleobase) -> NucleicSequence {
        let swap = |base| if base == from { to } else { base };
        NucleicSequence::new(kind, self.bases.iter().map(|base| base.map(swap)))
    }

    /// What this codes for: the meaning of each three bases from the
    /// start, T and U read alike. Stop codons are read and passed, so a
    /// [`Translation`] may hold several; one or two bases left at the end
    /// are dropped.
    ///
    /// For another reading frame, translate the sequence from
    /// [`skip`](Self::skip), or its [`reverse_complement`](Self::reverse_complement).
    pub fn translate(&self, table: &CodonTable) -> Translation {
        let codons = self.bases.as_chunks::<3>().0.iter();
        Translation {
            codons: codons
                .map(|codon| match *codon {
                    [Some(a), Some(b), Some(c)] => Some(table.codon([a, b, c])),
                    _ => None,
                })
                .collect(),
        }
    }

    /// The sequence without its first `n` bases.
    pub fn skip(&self, n: usize) -> NucleicSequence {
        NucleicSequence::new(self.kind, self.bases.iter().skip(n).copied())
    }
}

/// Written as letters, `N` for a base not known: `GATTACA`.
impl fmt::Display for NucleicSequence {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let letters: String = self
            .bases
            .iter()
            .map(|base| base.map_or('N', Nucleobase::letter))
            .collect();
        f.pad(&letters)
    }
}

/// Read from letters in either case. RNA if it has a `U`, otherwise DNA.
impl FromStr for NucleicSequence {
    type Err = SequenceError;

    fn from_str(s: &str) -> Result<NucleicSequence, SequenceError> {
        let bases = s
            .chars()
            .enumerate()
            .map(|(at, letter)| match Nucleobase::from_letter(letter) {
                Some(base) => Ok(Some(base)),
                None if letter.eq_ignore_ascii_case(&'N') => Ok(None),
                None => Err(SequenceError::NotABase(letter, at)),
            })
            .collect::<Result<Vec<_>, _>>()?;
        let has = |base| bases.contains(&Some(base));
        let kind = match (has(Nucleobase::T), has(Nucleobase::U)) {
            (true, true) => return Err(SequenceError::ThymineAndUracil),
            (false, true) => NucleicKind::Rna,
            _ => NucleicKind::Dna,
        };
        Ok(NucleicSequence { kind, bases })
    }
}

impl NucleicSequence {
    /// A sequence of bases all known.
    pub fn of(kind: NucleicKind, bases: impl IntoIterator<Item = Nucleobase>) -> NucleicSequence {
        NucleicSequence::new(kind, bases.into_iter().map(Some))
    }
}

/// The amino acids of a protein or peptide, N terminus to C terminus. One
/// that is not known, or not one of the twenty, is `None`, written `X`.
///
/// ```
/// use mm_bio::AminoAcid::{Ala, Gly, Val};
/// use mm_bio::sequence::AminoSequence;
///
/// let typed = AminoSequence::from([Gly, Ala, Val]);
/// let read: AminoSequence = "GAV".parse().unwrap();
/// assert_eq!(typed, read);
/// assert_eq!(typed, "GAV");
/// assert_eq!(typed.to_string(), "GAV");
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Hash, Default)]
pub struct AminoSequence {
    residues: Vec<Option<AminoAcid>>,
}

impl AminoSequence {
    pub fn new(residues: impl IntoIterator<Item = Option<AminoAcid>>) -> AminoSequence {
        AminoSequence {
            residues: residues.into_iter().collect(),
        }
    }

    /// Each residue's amino acid, `None` for one not known.
    pub fn residues(&self) -> &[Option<AminoAcid>] {
        &self.residues
    }

    pub fn len(&self) -> usize {
        self.residues.len()
    }

    pub fn is_empty(&self) -> bool {
        self.residues.is_empty()
    }
}

impl FromIterator<AminoAcid> for AminoSequence {
    fn from_iter<I: IntoIterator<Item = AminoAcid>>(residues: I) -> AminoSequence {
        AminoSequence::new(residues.into_iter().map(Some))
    }
}

impl FromIterator<Option<AminoAcid>> for AminoSequence {
    fn from_iter<I: IntoIterator<Item = Option<AminoAcid>>>(residues: I) -> AminoSequence {
        AminoSequence::new(residues)
    }
}

impl From<&[AminoAcid]> for AminoSequence {
    fn from(residues: &[AminoAcid]) -> AminoSequence {
        residues.iter().copied().collect()
    }
}

impl<const N: usize> From<[AminoAcid; N]> for AminoSequence {
    fn from(residues: [AminoAcid; N]) -> AminoSequence {
        residues.into_iter().collect()
    }
}

impl From<Vec<AminoAcid>> for AminoSequence {
    fn from(residues: Vec<AminoAcid>) -> AminoSequence {
        residues.into_iter().collect()
    }
}

/// Written in one-letter codes, `X` for a residue not known: `GAVX`.
impl fmt::Display for AminoSequence {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let letters: String = self
            .residues
            .iter()
            .map(|residue| residue.map_or('X', AminoAcid::letter))
            .collect();
        f.pad(&letters)
    }
}

/// Read from one-letter codes in either case, `X` for a residue not known.
impl FromStr for AminoSequence {
    type Err = SequenceError;

    fn from_str(s: &str) -> Result<AminoSequence, SequenceError> {
        s.chars()
            .enumerate()
            .map(|(at, letter)| match AminoAcid::from_letter(letter) {
                Some(amino_acid) => Ok(Some(amino_acid)),
                None if letter.eq_ignore_ascii_case(&'X') => Ok(None),
                None => Err(SequenceError::NotAnAminoAcid(letter, at)),
            })
            .collect()
    }
}

/// A sequence is equal to its letters as [written](AminoSequence#impl-Display-for-AminoSequence).
impl PartialEq<str> for AminoSequence {
    fn eq(&self, letters: &str) -> bool {
        let written = self.residues.iter();
        written
            .map(|r| r.map_or('X', AminoAcid::letter))
            .eq(letters.chars())
    }
}

impl PartialEq<&str> for AminoSequence {
    fn eq(&self, letters: &&str) -> bool {
        self == *letters
    }
}

impl PartialEq<String> for AminoSequence {
    fn eq(&self, letters: &String) -> bool {
        self == letters.as_str()
    }
}

/// What a codon means.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Codon {
    AminoAcid(AminoAcid),
    Stop,
}

/// A sequence of bases read three at a time: what each codon means, or
/// `None` for one with a base not known.
///
/// ```
/// use mm_bio::AminoAcid::{Ala, Met};
/// use mm_bio::sequence::{AminoSequence, Codon, CodonTable, NucleicSequence};
///
/// let dna: NucleicSequence = "ATGGCCTAAGCC".parse().unwrap();
/// let read = dna.translate(&CodonTable::STANDARD);
/// assert_eq!(read.codons()[2], Some(Codon::Stop));
/// assert_eq!(read.stop(), Some(2));
/// assert_eq!(read.protein(), AminoSequence::from([Met, Ala]));
/// assert_eq!(read, "MA*A");
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Translation {
    codons: Vec<Option<Codon>>,
}

impl Translation {
    /// What each codon means, in order.
    pub fn codons(&self) -> &[Option<Codon>] {
        &self.codons
    }

    /// Which codon is the first stop, counted from 0, if there is one.
    pub fn stop(&self) -> Option<usize> {
        self.codons.iter().position(|c| *c == Some(Codon::Stop))
    }

    /// The protein made by reading from the first codon to the first
    /// stop, or to the end if there is none. A codon with a base not
    /// known is a residue not known.
    pub fn protein(&self) -> AminoSequence {
        let read = self.codons.iter().map_while(|codon| match codon {
            Some(Codon::AminoAcid(amino_acid)) => Some(Some(*amino_acid)),
            Some(Codon::Stop) => None,
            None => Some(None),
        });
        read.collect()
    }

    fn letters(&self) -> impl Iterator<Item = char> + '_ {
        self.codons.iter().map(|codon| match codon {
            Some(Codon::AminoAcid(amino_acid)) => amino_acid.letter(),
            Some(Codon::Stop) => '*',
            None => 'X',
        })
    }
}

/// Written in one-letter codes, with `*` for a stop codon and `X` for a
/// codon with a base not known: `MA*`.
impl fmt::Display for Translation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.pad(&self.letters().collect::<String>())
    }
}

/// A translation is equal to its letters as [written](Translation#impl-Display-for-Translation).
impl PartialEq<str> for Translation {
    fn eq(&self, letters: &str) -> bool {
        self.letters().eq(letters.chars())
    }
}

impl PartialEq<&str> for Translation {
    fn eq(&self, letters: &&str) -> bool {
        self == *letters
    }
}

/// A genetic code: what each of the 64 codons means.
///
/// Nearly all life uses [`CodonTable::STANDARD`]. Mitochondria and a few
/// organisms differ in a handful of codons; NCBI numbers the known codes,
/// and [`CodonTable::from_ncbi`] reads the form it publishes them in.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct CodonTable {
    /// A letter or `*` for each codon, in NCBI's order: TTT, TTC, TTA,
    /// TTG, TCT, ... GGG.
    meanings: [u8; 64],
}

impl CodonTable {
    /// The standard genetic code: NCBI translation table 1.
    pub const STANDARD: CodonTable = CodonTable {
        meanings: *b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    };

    /// The code of vertebrate mitochondria: NCBI translation table 2. UGA
    /// is tryptophan, AUA methionine, and AGA and AGG stop.
    pub const VERTEBRATE_MITOCHONDRIAL: CodonTable = CodonTable {
        meanings: *b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
    };

    /// A code from the 64 letters NCBI lists it as: the amino acid for each
    /// codon, or `*` for stop, with the codons in the order TTT, TTC, TTA,
    /// TTG, TCT and on to GGG. `None` if `meanings` is not that.
    pub fn from_ncbi(meanings: &str) -> Option<CodonTable> {
        let meanings: [u8; 64] = meanings.as_bytes().try_into().ok()?;
        meanings
            .iter()
            .all(|&m| m == b'*' || AminoAcid::from_letter(m as char).is_some())
            .then_some(CodonTable { meanings })
    }

    /// What `codon` means. T and U read alike.
    pub fn codon(&self, codon: [Nucleobase; 3]) -> Codon {
        let index = codon.iter().fold(0, |index, base| {
            index * 4
                + match base {
                    Nucleobase::T | Nucleobase::U => 0,
                    Nucleobase::C => 1,
                    Nucleobase::A => 2,
                    Nucleobase::G => 3,
                }
        });
        match AminoAcid::from_letter(self.meanings[index] as char) {
            Some(amino_acid) => Codon::AminoAcid(amino_acid),
            None => Codon::Stop,
        }
    }
}
