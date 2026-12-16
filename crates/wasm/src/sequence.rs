//! Sequences for the web page: [`describe()`](crate::describe) reads a
//! peptide, DNA or RNA sequence after a prefix, builds its molecule and
//! describes the SMILES of that molecule.
//!
//! A sequence needs a prefix because most sequences are also valid SMILES.
//! For example, `CCC` is propane and also three cysteines. The prefixes are
//! `peptide:`, `cyclo:` (a cyclic peptide), `dna:` and `rna:`, in either
//! case. A title can follow the sequence after a space, as after SMILES.

use mm_bio::build::{self, BuildError, Ends, NucleicOptions, PeptideOptions};
use mm_bio::sequence::{AminoSequence, NucleicKind, NucleicSequence, SequenceError};
use mm_core::CheckedMolecule;
use mm_parse::smiles;

use crate::Json;
use crate::report::parse_error;

/// The kind of molecule that a sequence builds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Peptide,
    CyclicPeptide,
    Nucleic(NucleicKind),
}

/// Each prefix and the kind of sequence that follows it.
const PREFIXES: [(&str, Kind); 4] = [
    ("peptide:", Kind::Peptide),
    ("cyclo:", Kind::CyclicPeptide),
    ("dna:", Kind::Nucleic(NucleicKind::Dna)),
    ("rna:", Kind::Nucleic(NucleicKind::Rna)),
];

/// A sequence input: the kind of sequence, and the input without its
/// prefix.
pub(crate) struct Sequence<'a> {
    kind: Kind,
    /// The whole input, trimmed. Error positions refer to this text.
    input: &'a str,
    /// The byte offset in `input` of the first letter of the sequence.
    start: usize,
}

impl<'a> Sequence<'a> {
    /// Returns the sequence in `input`, or `None` if `input` does not start
    /// with one of the prefixes.
    pub(crate) fn find(input: &'a str) -> Option<Sequence<'a>> {
        let input = input.trim();
        PREFIXES.iter().find_map(|&(prefix, kind)| {
            let head = input.get(..prefix.len())?;
            head.eq_ignore_ascii_case(prefix).then(|| {
                let rest = &input[prefix.len()..];
                // Spaces between the prefix and the letters are allowed.
                let start = input.len() - rest.trim_start().len();
                Sequence { kind, input, start }
            })
        })
    }

    /// Builds the molecule of the sequence and returns its SMILES, with the
    /// title of the input after it.
    ///
    /// # Errors
    ///
    /// Returns a report with `ok` set to `false`, in the same form as a
    /// SMILES error. The `offset` of the error is the position of the bad
    /// letter in the input, or the start of the sequence if the error has
    /// no single position.
    pub(crate) fn smiles(&self) -> Result<String, Json> {
        let rest = &self.input[self.start..];
        let (letters, title) = rest
            .split_once(char::is_whitespace)
            .map_or((rest, ""), |(letters, title)| (letters, title.trim()));
        if letters.is_empty() {
            return Err(self.error("the sequence is empty".to_owned(), 0));
        }
        let molecule = self.build(letters)?;
        let written = smiles::write(&molecule);
        Ok(match title {
            "" => written,
            title => format!("{written} {title}"),
        })
    }

    /// Builds the molecule of `letters`.
    fn build(&self, letters: &str) -> Result<CheckedMolecule, Json> {
        let built = match self.kind {
            Kind::Peptide | Kind::CyclicPeptide => {
                let sequence: AminoSequence =
                    letters.parse().map_err(|e| self.sequence_error(e))?;
                let ends = if self.kind == Kind::CyclicPeptide {
                    Ends::Cyclic
                } else {
                    Ends::default()
                };
                let options = PeptideOptions {
                    ends,
                    ..PeptideOptions::default()
                };
                sequence
                    .monomers()
                    .and_then(|monomers| build::peptide(&monomers, options))
                    .map(|built| built.molecule)
            }
            Kind::Nucleic(kind) => {
                let parsed: NucleicSequence =
                    letters.parse().map_err(|e| self.sequence_error(e))?;
                // The prefix sets the sugar. A U in DNA builds a
                // deoxyuridine, and a T in RNA builds a ribothymidine.
                let sequence = NucleicSequence::new(kind, parsed.bases().iter().copied());
                build::nucleic_acid(&sequence, NucleicOptions::default())
                    .map(|built| built.molecule)
            }
        };
        built.map_err(|e| self.build_error(e))
    }

    /// Returns the error report for a letter that is not in the alphabet of
    /// the sequence.
    fn sequence_error(&self, e: SequenceError) -> Json {
        let at = match e {
            // Every letter before the bad one is ASCII, so the index of the
            // letter is also its byte offset.
            SequenceError::NotABase(_, at) | SequenceError::NotAnAminoAcid(_, at) => at,
            SequenceError::ThymineAndUracil => 0,
        };
        // The message of the error counts from 0. Give only the letter, so
        // that the caret shows the position.
        let message = match e {
            SequenceError::NotABase(letter, _) => {
                format!("'{letter}' is not one of A, C, G, T, U or N")
            }
            SequenceError::NotAnAminoAcid(letter, _) => {
                format!("'{letter}' is not the one-letter code of an amino acid")
            }
            SequenceError::ThymineAndUracil => e.to_string(),
        };
        self.error(message, at)
    }

    /// Returns the error report for a sequence that cannot be built.
    fn build_error(&self, e: BuildError) -> Json {
        let at = match e {
            // The position counts from 1. Each letter is one byte.
            BuildError::Unknown(position) | BuildError::NothingToJoin(position) => position - 1,
            BuildError::RingTooShort => 0,
        };
        self.error(e.to_string(), at)
    }

    /// Returns an error report with `message`, at byte `at` of the
    /// sequence.
    fn error(&self, message: String, at: usize) -> Json {
        let offset = self.start + at;
        let before = self.input.get(..offset).unwrap_or(self.input);
        let pointed = format!(
            "{message}\n  {}\n  {}^",
            self.input,
            " ".repeat(before.chars().count())
        );
        parse_error(self.input, message, offset, pointed)
    }
}

#[cfg(test)]
mod tests {
    use crate::describe;

    fn has(input: &str, piece: &str) {
        let report = describe(input).to_string();
        assert!(report.contains(piece), "{piece} not in {report}");
    }

    #[test]
    fn a_peptide_is_built_and_classified() {
        has("peptide:GSA", r#""ok":true"#);
        has("peptide:GSA", r#""sequence":"GSA""#);
        has("peptide:GSA", r#""text":"C8H15N3O5""#);
    }

    #[test]
    fn the_prefix_is_in_either_case_and_a_title_can_follow() {
        has("Peptide: gsa a tripeptide", r#""name":"a tripeptide""#);
    }

    #[test]
    fn a_cyclic_peptide_has_a_ring() {
        has("cyclo:GG", r#""rings":1,"#);
        has(
            "cyclo:G",
            r#""message":"a ring needs at least two residues""#,
        );
    }

    #[test]
    fn dna_and_rna_are_built_on_their_own_sugars() {
        has("dna:ACGT", r#""ok":true"#);
        has("dna:AT", r#""text":"C20H26N7O10P""#);
        has("rna:AU", r#""text":"C19H24N7O12P""#);
    }

    #[test]
    fn a_bad_letter_gives_its_position_in_the_input() {
        let report = describe("dna: ACXT").to_string();
        assert!(report.contains(r#""offset":7,"column":7,"#), "{report}");
        assert!(report.contains(r#""message":"'X' is not one of A, C, G, T, U or N""#));
    }

    #[test]
    fn an_unknown_residue_cannot_be_built() {
        has(
            "peptide:GXA",
            r#""message":"position 2 is not known, so there is nothing to build there","offset":9,"#,
        );
    }

    #[test]
    fn an_empty_sequence_is_an_error() {
        has("rna:", r#""message":"the sequence is empty""#);
    }
}
