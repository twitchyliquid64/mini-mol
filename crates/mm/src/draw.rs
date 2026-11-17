//! `mm draw`: read a SMILES string and draw the molecule as an SVG image.

use std::path::PathBuf;
use std::process::ExitCode;

use clap::Args;
use mm_parse::smiles;

#[derive(Args)]
pub struct DrawArgs {
    /// The SMILES, optionally followed by a title: `CCO ethanol`. Quote it
    /// if it holds brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,

    /// Where to write the SVG. Without it, the SVG is written to standard
    /// output
    #[arg(short, long)]
    output: Option<PathBuf>,

    /// Draw every label in black, not in its element's colour
    #[arg(long)]
    no_colour: bool,
}

pub fn run(args: DrawArgs) -> ExitCode {
    let input = args.smiles.join(" ");
    let parsed = match smiles::parse(&input) {
        Ok(parsed) => parsed,
        Err(e) => {
            let column = input[..e.offset.min(input.len())].chars().count();
            eprintln!("error: {}", e.kind);
            eprintln!("  {input}");
            eprintln!("  {}^", " ".repeat(column));
            return ExitCode::FAILURE;
        }
    };
    let mol = parsed.molecule();
    let style = mm_draw::Style {
        colour: !args.no_colour,
        ..mm_draw::Style::default()
    };
    let image = mm_draw::svg_with(mol, &mm_layout::layout(mol), &style);
    match args.output {
        None => {
            print!("{image}");
            ExitCode::SUCCESS
        }
        Some(path) => match std::fs::write(&path, image) {
            Ok(()) => ExitCode::SUCCESS,
            Err(e) => {
                eprintln!("error: cannot write {}: {e}", path.display());
                ExitCode::FAILURE
            }
        },
    }
}
