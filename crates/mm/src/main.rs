use std::process::ExitCode;

use clap::{Args, CommandFactory, Parser, Subcommand};
use clap_complete::Shell;

mod classify;
mod smiles;

#[derive(Parser)]
#[command(name = "mm", version)]
#[command(about = "A small toolkit for working with molecules")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Read a SMILES string and describe the molecule
    #[command(
        long_about = "Read a SMILES string and describe the molecule: its formula, weight, \
                      atoms, bonds, stereo and rings, and whether each ring is aromatic.\n\n\
                      Atoms are shown as their element and their position in the order the SMILES writes them, from 1: N#2 is the second atom written. These are not IUPAC locants.\n\n   \
                      mm smiles 'Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine'"
    )]
    Smiles(smiles::SmilesArgs),
    /// Say whether a molecule is an amino acid, peptide, DNA or RNA
    #[command(
        long_about = "Read a SMILES string and say whether the molecule is an amino acid, an amino acid residue, a peptide, or DNA or RNA, with the sequence of a peptide or nucleic acid.\n\n   \
                      mm classify 'NCC(=O)N[C@@H](C)C(=O)O'"
    )]
    Classify(classify::ClassifyArgs),
    /// Generate shell completion script
    #[command(
        long_about = "Generate a shell tab-completion script for mm.\nSupported shells include bash, zsh, elvish and fish.\n\n   source <(mm completions bash)"
    )]
    Completions(CompletionsArgs),
}

#[derive(Args)]
struct CompletionsArgs {
    /// The shell to generate completions for
    shell: Shell,
}

fn main() -> ExitCode {
    match Cli::parse().command {
        Command::Smiles(args) => smiles::run(args),
        Command::Classify(args) => classify::run(args),
        Command::Completions(args) => {
            clap_complete::generate(
                args.shell,
                &mut Cli::command(),
                "mm",
                &mut std::io::stdout(),
            );
            ExitCode::SUCCESS
        }
    }
}
