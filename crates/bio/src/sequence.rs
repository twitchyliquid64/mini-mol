//! DNA and RNA sequences as text, and translating them into protein.
//!
//! None of this looks at a molecule: a [`NucleicSequence`] is read from a
//! string, or from the nucleotides
//! [`NucleicAcid::sequence`](crate::NucleicAcid::sequence) found.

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

    /// The protein this codes for, in one-letter codes: one for each three
    /// bases from the start, T and U read alike. A stop codon is `*` and
    /// translation carries on past it; a codon with a base not known is
    /// `X`; one or two bases left at the end are dropped.
    ///
    /// For another reading frame, translate the sequence from
    /// [`skip`](Self::skip), or its [`reverse_complement`](Self::reverse_complement).
    pub fn translate(&self, table: &CodonTable) -> String {
        self.bases
            .as_chunks::<3>()
            .0
            .iter()
            .map(|codon| match *codon {
                [Some(a), Some(b), Some(c)] => match table.codon([a, b, c]) {
                    Codon::AminoAcid(amino_acid) => amino_acid.letter(),
                    Codon::Stop => '*',
                },
                _ => 'X',
            })
            .collect()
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

/// What a codon means.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Codon {
    AminoAcid(AminoAcid),
    Stop,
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
