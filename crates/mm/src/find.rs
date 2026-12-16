//! `mm match`: finds a SMARTS pattern in a molecule and lists each match.

use std::process::ExitCode;

use clap::Args;
use mm_core::Molecule;
use mm_parse::{smarts, smiles};
use mm_query::{Match, MatchOptions, Query, Stereo, Target, Uniqueness};

#[derive(Args)]
pub struct MatchArgs {
    /// The SMARTS pattern. Quote it if it contains brackets, parentheses or
    /// other characters that the shell interprets
    smarts: String,
    /// The SMILES, optionally followed by a title. Quote it if it contains
    /// brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,
    /// List every map from pattern atoms to molecule atoms, not one for
    /// each set of atoms
    #[arg(long)]
    all: bool,
    /// Also test the chirality and double bond geometry that the pattern
    /// specifies
    #[arg(long)]
    stereo: bool,
}

pub fn run(args: MatchArgs) -> ExitCode {
    let query = match smarts::parse(&args.smarts) {
        Ok(query) => query,
        Err(e) => {
            eprintln!("error: {}", e.pointed(&args.smarts));
            return ExitCode::FAILURE;
        }
    };
    let input = args.smiles.join(" ");
    let molecule = match smiles::parse(&input) {
        Ok(parsed) => parsed.into_molecule(),
        Err(e) => {
            eprintln!("error: {}", e.pointed(&input));
            return ExitCode::FAILURE;
        }
    };
    let options = MatchOptions {
        uniqueness: if args.all {
            Uniqueness::Mapping
        } else {
            Uniqueness::AtomSet
        },
        stereo: if args.stereo {
            Stereo::Checked
        } else {
            Stereo::Ignored
        },
        limit: None,
    };
    print!("{}", describe(&query, &molecule, options));
    ExitCode::SUCCESS
}

/// Returns the number of matches, and then each match on its own line: the
/// molecule atom of each pattern atom, in the order of the pattern.
fn describe(query: &Query, molecule: &Molecule, options: MatchOptions) -> String {
    let target = Target::new(
        molecule
            .as_checked()
            .expect("the SMILES parser sets every hydrogen count"),
    );
    let matches: Vec<Match> = query.matches(&target, options).collect();
    let header = match matches.len() {
        0 => "no matches".to_owned(),
        1 => "1 match".to_owned(),
        n => format!("{n} matches"),
    };
    let lines = matches.iter().map(|found| {
        let atoms: Vec<String> = found
            .atoms()
            .iter()
            .map(|&id| format!("{}#{}", molecule.atom(id).element.symbol(), id.index() + 1))
            .collect();
        format!("  {}\n", atoms.join(" "))
    });
    std::iter::once(header + "\n").chain(lines).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn described(pattern: &str, input: &str, options: MatchOptions) -> String {
        let query = smarts::parse(pattern).unwrap();
        describe(&query, smiles::parse(input).unwrap().molecule(), options)
    }

    #[test]
    fn lists_each_match_in_pattern_order() {
        let options = MatchOptions::default();
        assert_eq!(
            described("[OX2H][CX4]", "OCC(O)CO", options),
            "3 matches\n  O#1 C#2\n  O#4 C#3\n  O#6 C#5\n"
        );
        assert_eq!(described("C=O", "CCO", options), "no matches\n");
        assert_eq!(described("C=O", "CC=O", options), "1 match\n  C#2 O#3\n");
    }

    #[test]
    fn all_maps_and_stereo() {
        let all = MatchOptions {
            uniqueness: Uniqueness::Mapping,
            ..MatchOptions::default()
        };
        assert!(described("CC", "CCC", all).starts_with("4 matches\n"));
        let stereo = MatchOptions {
            stereo: Stereo::Checked,
            ..MatchOptions::default()
        };
        // L-alanine is not found in D-alanine.
        let l_alanine = "N[C@@H](C)C(=O)O";
        assert_eq!(
            described(l_alanine, "N[C@H](C)C(=O)O", stereo),
            "no matches\n"
        );
        assert!(described(l_alanine, "N[C@@H](C)C(=O)O", stereo).starts_with("1 match\n"));
    }
}
