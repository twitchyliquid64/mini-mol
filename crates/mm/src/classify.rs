//! `mm classify`: say whether a molecule is an amino acid, a peptide or a
//! nucleic acid, and its sequence.

use std::fmt::Write as _;
use std::process::ExitCode;

use clap::Args;
use mm_bio::sequence::NucleicKind;
use mm_bio::{Chirality, Classification, End, Residue};
use mm_core::Molecule;
use mm_parse::smiles;

#[derive(Args)]
pub struct ClassifyArgs {
    /// The SMILES, optionally followed by a title. Quote it if it holds
    /// brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,
}

pub fn run(args: ClassifyArgs) -> ExitCode {
    let input = args.smiles.join(" ");
    match smiles::parse(&input) {
        Ok(parsed) => {
            print!("{}", describe(parsed.molecule()));
            ExitCode::SUCCESS
        }
        Err(e) => {
            let column = input[..e.offset.min(input.len())].chars().count();
            eprintln!("error: {}", e.kind);
            eprintln!("  {input}");
            eprintln!("  {}^", " ".repeat(column));
            ExitCode::FAILURE
        }
    }
}

/// What the molecule is, one fact a line.
fn describe(mol: &Molecule) -> String {
    let mut out = String::new();
    let mut line = |label: &str, value: String| {
        let _ = writeln!(out, "{label:<10}{value}");
    };
    match mm_bio::classify(mol) {
        Classification::AminoAcid(residue) => {
            line("kind", "amino acid".to_owned());
            line("is", name(&residue));
        }
        Classification::AminoAcidResidue(residue) => {
            line("kind", "amino acid residue".to_owned());
            line("is", name(&residue));
            line(
                "ends",
                format!("N {}, C {}", end(residue.n_end), end(residue.c_end)),
            );
        }
        Classification::Peptide(peptide) => {
            let ring = if peptide.cyclic { "cyclic " } else { "" };
            line(
                "kind",
                format!("{ring}peptide, {} residues", peptide.residues.len()),
            );
            line("sequence", peptide.sequence());
            let (first, last) = (&peptide.residues[0], peptide.residues.last().unwrap());
            if !peptide.cyclic && (first.n_end, last.c_end) != (End::Free, End::Free) {
                line(
                    "ends",
                    format!("N {}, C {}", end(first.n_end), end(last.c_end)),
                );
            }
            let changed: Vec<String> = peptide
                .residues
                .iter()
                .enumerate()
                .filter(|(_, residue)| residue.is_modified())
                .map(|(i, residue)| format!("{} {}", i + 1, form(residue)))
                .collect();
            if !changed.is_empty() {
                line("modified", changed.join(", "));
            }
        }
        Classification::NucleicAcid(found) => {
            let kind = match found.kind() {
                NucleicKind::Dna => "DNA",
                NucleicKind::Rna => "RNA",
            };
            let n = found.nucleotides.len();
            let ring = if found.cyclic { "cyclic " } else { "" };
            let s = if n == 1 { "" } else { "s" };
            line("kind", format!("{ring}{kind}, {n} nucleotide{s}"));
            line("sequence", found.sequence().to_string());
        }
        Classification::Other => {
            line(
                "kind",
                "not an amino acid, peptide or nucleic acid".to_owned(),
            );
        }
    }
    out
}

fn name(residue: &Residue) -> String {
    let hand = match residue.chirality {
        Chirality::L => "L-",
        Chirality::D => "D-",
        Chirality::Unstated | Chirality::Achiral => "",
    };
    match residue.amino_acid {
        Some(acid) if residue.variant.is_some() || residue.n_methyl => format!(
            "{hand}{}, a form of {} ({}, {})",
            form(residue),
            acid.name(),
            acid.code(),
            acid.letter()
        ),
        Some(acid) => format!("{hand}{} ({}, {})", acid.name(), acid.code(), acid.letter()),
        None => "not one of the twenty".to_owned(),
    }
}

/// The name of the form a residue of a known amino acid is in.
fn form(residue: &Residue) -> String {
    let methyl = if residue.n_methyl { "N-methyl" } else { "" };
    let name = match (residue.variant, residue.amino_acid) {
        (Some(variant), _) => variant.name(),
        (None, Some(acid)) => acid.name(),
        (None, None) => "residue",
    };
    format!("{methyl}{name}")
}

fn end(end: End) -> &'static str {
    match end {
        End::Free => "free",
        End::Open => "open",
        End::Peptide => "peptide bond",
        End::Capped(cap) => cap.name(),
        End::Other => "other",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn described(input: &str) -> String {
        describe(smiles::parse(input).unwrap().molecule())
    }

    #[test]
    fn describes_each_kind() {
        assert_eq!(
            described("N[C@@H](C)C(=O)O"),
            "kind      amino acid\nis        L-alanine (Ala, A)\n"
        );
        assert_eq!(
            described("[NH]C[C]=O"),
            "kind      amino acid residue\nis        glycine (Gly, G)\nends      N open, C open\n"
        );
        assert_eq!(
            described("NCC(=O)N[C@@H](C)C(=O)O"),
            "kind      peptide, 2 residues\nsequence  GA\n"
        );
        assert_eq!(
            described("Nc1ncnc2c1ncn2C1OC(CO)C(O)C1O"),
            "kind      RNA, 1 nucleotide\nsequence  A\n"
        );
        assert_eq!(
            described("CCO"),
            "kind      not an amino acid, peptide or nucleic acid\n"
        );
    }
}
