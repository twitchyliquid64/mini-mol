//! Sequences of DNA, RNA and protein, and the translation of a nucleic
//! acid sequence into protein.
//!
//! This module does not use a molecule. A [`NucleicSequence`] or an
//! [`AminoSequence`] is parsed from a string, built from bases or amino
//! acids, or taken from a chain found in a molecule
//! ([`NucleicAcid::sequence`](crate::NucleicAcid::sequence),
//! [`Peptide::sequence`](crate::Peptide::sequence)). In the other
//! direction, [`build`](crate::build) builds the molecule for a sequence.

use std::fmt;
use std::str::FromStr;

use crate::{AminoAcid, Nucleobase};

/// The kind of nucleic acid of a sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum NucleicKind {
    Dna,
    Rna,
}

/// The bases of one strand, 5′ to 3′. An unknown base is `None` and is
/// written `N`.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct NucleicSequence {
    kind: NucleicKind,
    bases: Vec<Option<Nucleobase>>,
}

/// The reason a string is not a sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SequenceError {
    /// A letter that is not one of `ACGTUN`, and its index in the string,
    /// counted from 0.
    NotABase(char, usize),
    /// A letter that is not the one-letter code of one of the twenty amino
    /// acids or `X`, and its index in the string, counted from 0.
    NotAnAminoAcid(char, usize),
    /// The string has both `T` and `U`, so it is neither DNA nor RNA.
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

    /// Returns the base that pairs with each base, in the same order. The
    /// result therefore reads 3′ to 5′. A pairs with T in DNA and with U
    /// in RNA.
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

    /// Returns the other strand of the double helix, 5′ to 3′.
    pub fn reverse_complement(&self) -> NucleicSequence {
        let mut other = self.complement();
        other.bases.reverse();
        other
    }

    /// Returns the same sequence as RNA: each T becomes U. This is the
    /// transcript of the coding strand.
    pub fn to_rna(&self) -> NucleicSequence {
        self.with(NucleicKind::Rna, Nucleobase::T, Nucleobase::U)
    }

    /// Returns the same sequence as DNA: each U becomes T.
    pub fn to_dna(&self) -> NucleicSequence {
        self.with(NucleicKind::Dna, Nucleobase::U, Nucleobase::T)
    }

    fn with(&self, kind: NucleicKind, from: Nucleobase, to: Nucleobase) -> NucleicSequence {
        let swap = |base| if base == from { to } else { base };
        NucleicSequence::new(kind, self.bases.iter().map(|base| base.map(swap)))
    }

    /// Translates the sequence, three bases at a time from the start. T
    /// and U are equivalent. Translation continues past stop codons, so a
    /// [`Translation`] can contain several. One or two bases left over at
    /// the end are ignored.
    ///
    /// For another reading frame, translate the result of
    /// [`skip`](Self::skip) or of
    /// [`reverse_complement`](Self::reverse_complement).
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

    /// Returns the sequence without its first `n` bases.
    pub fn skip(&self, n: usize) -> NucleicSequence {
        NucleicSequence::new(self.kind, self.bases.iter().skip(n).copied())
    }
}

/// Writes the sequence as letters, with `N` for an unknown base:
/// `GATTACA`.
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

/// Parses a sequence from letters in either case. The sequence is RNA if
/// it has a `U`, otherwise DNA.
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
    /// Creates a sequence in which every base is known.
    pub fn of(kind: NucleicKind, bases: impl IntoIterator<Item = Nucleobase>) -> NucleicSequence {
        NucleicSequence::new(kind, bases.into_iter().map(Some))
    }
}

/// The amino acids of a protein or peptide, N terminus to C terminus. A
/// residue that is unknown, or not one of the twenty, is `None` and is
/// written `X`.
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

    /// Returns the amino acid of each residue, or `None` for an unknown
    /// residue.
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

/// Writes the sequence in one-letter codes, with `X` for an unknown
/// residue: `GAVX`.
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

/// Parses a sequence from one-letter codes in either case, with `X` for an
/// unknown residue.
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

/// The meaning of a codon.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Codon {
    AminoAcid(AminoAcid),
    Stop,
}

/// The translation of a sequence of bases, codon by codon: the meaning of
/// each codon, or `None` for a codon with an unknown base.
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
    /// Returns the meaning of each codon, in order.
    pub fn codons(&self) -> &[Option<Codon>] {
        &self.codons
    }

    /// Returns the index of the first stop codon, counted from 0, if there
    /// is one.
    pub fn stop(&self) -> Option<usize> {
        self.codons.iter().position(|c| *c == Some(Codon::Stop))
    }

    /// Returns the protein from the first codon to the first stop codon,
    /// or to the end if there is no stop codon. A codon with an unknown
    /// base gives an unknown residue.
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

/// Writes the translation in one-letter codes, with `*` for a stop codon
/// and `X` for a codon with an unknown base: `MA*`.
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

/// A genetic code: the meaning of each of the 64 codons.
///
/// Almost all organisms use [`CodonTable::STANDARD`]. Mitochondria and a
/// few organisms differ in a small number of codons. NCBI numbers the
/// known codes, and [`CodonTable::from_ncbi`] parses the format in which
/// NCBI publishes them.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct CodonTable {
    /// A one-letter code or `*` for each codon, in the NCBI order: TTT,
    /// TTC, TTA, TTG, TCT, ... GGG.
    meanings: [u8; 64],
}

impl CodonTable {
    /// The standard genetic code: NCBI translation table 1.
    pub const STANDARD: CodonTable = CodonTable {
        meanings: *b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    };

    /// The code of vertebrate mitochondria: NCBI translation table 2. UGA
    /// codes for tryptophan and AUA for methionine. AGA and AGG are stop
    /// codons.
    pub const VERTEBRATE_MITOCHONDRIAL: CodonTable = CodonTable {
        meanings: *b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
    };

    /// Creates a code from the 64 letters of the NCBI format: the
    /// one-letter code of the amino acid for each codon, or `*` for a stop
    /// codon. The codons are in the order TTT, TTC, TTA, TTG, TCT, ...
    /// GGG. Returns `None` if `meanings` does not have this format.
    pub fn from_ncbi(meanings: &str) -> Option<CodonTable> {
        let meanings: [u8; 64] = meanings.as_bytes().try_into().ok()?;
        meanings
            .iter()
            .all(|&m| m == b'*' || AminoAcid::from_letter(m as char).is_some())
            .then_some(CodonTable { meanings })
    }

    /// Returns the meaning of `codon`. T and U are equivalent.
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
