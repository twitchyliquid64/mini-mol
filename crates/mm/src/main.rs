use std::process::ExitCode;

use clap::{Args, CommandFactory, Parser, Subcommand};
use clap_complete::Shell;

mod classify;
mod draw;
mod locate;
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
    /// Say what kind of molecule a SMILES is: a peptide, DNA, a sugar, an alcohol
    #[command(
        long_about = "Read a SMILES string and say whether the molecule is an amino acid, an amino acid residue, a peptide, or DNA or RNA, with the sequence of a peptide or nucleic acid; a simple sugar, by name; or a fatty acid, glyceride, phospholipid or steroid. A molecule that is none of these is given by its functional groups: an alcohol, a ketone, an alkane.\n\n   \
                      mm classify 'NCC(=O)N[C@@H](C)C(=O)O'"
    )]
    Classify(classify::ClassifyArgs),
    /// Find atoms of a peptide or nucleic acid by their names
    #[command(
        long_about = "Read a SMILES string of an amino acid, peptide, DNA or RNA and find atoms by position in the chain and atom name: 2.OG is the OG of the second residue, and S2.OG also checks that residue is serine. Positions count from 1, from the N terminus or the 5′ end. Nucleotide atoms are named as in 1.C5' and 1.N9. With no locants, every named atom is listed.\n\nAtoms are shown as their element and their position in the order the SMILES writes them, from 1.\n\n   \
                      mm locate 'NCC(=O)N[C@@H](CO)C(=O)O' S2.OG 1.CA"
    )]
    Locate(locate::LocateArgs),
    /// Draw a SMILES string, as an SVG image or in the terminal
    #[command(
        long_about = "Read a SMILES string and draw the molecule as a skeletal formula: in SVG, or in text, with the bonds in braille dots, which is what a terminal is shown. The coordinates are made up for the drawing: rings are regular polygons and chains zigzag. Double bonds are drawn cis or trans as stated, and each tetrahedral centre with a stated handedness gets a wedged or hashed bond; in text a wedge is a line that thickens, and a hashed bond a dotted one.\n\n   \
                      mm draw 'Cn1cnc2c1c(=O)n(C)c(=O)n2C'\n   \
                      mm draw 'Cn1cnc2c1c(=O)n(C)c(=O)n2C' -o caffeine.svg"
    )]
    Draw(draw::DrawArgs),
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
        Command::Locate(args) => locate::run(args),
        Command::Draw(args) => draw::run(args),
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
