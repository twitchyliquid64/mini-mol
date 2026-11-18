//! `mm draw`: read a SMILES string and draw the molecule, as an SVG image
//! or in text.

use std::io::IsTerminal;
use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Args, ValueEnum};
use mm_parse::smiles;

/// The kinds of drawing there are.
#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum Format {
    /// An SVG image
    Svg,
    /// Braille characters, to read in a terminal
    Text,
}

#[derive(Args)]
pub struct DrawArgs {
    /// The SMILES, optionally followed by a title: `CCO ethanol`. Quote it
    /// if it holds brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,

    /// Where to write the drawing. Without it, the drawing is written to
    /// standard output
    #[arg(short, long)]
    output: Option<PathBuf>,

    /// What to draw. Without it: text to a terminal, and SVG to a file or
    /// a pipe
    #[arg(short, long, value_enum)]
    format: Option<Format>,

    /// The most columns a text drawing may take: bonds are shortened to
    /// fit. Without it, the terminal's width where `COLUMNS` gives it, or 80
    #[arg(short, long, value_name = "COLUMNS")]
    width: Option<usize>,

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
    let layout = mm_layout::layout(mol);
    let to_terminal = args.output.is_none() && std::io::stdout().is_terminal();
    let format = args.format.unwrap_or(if to_terminal {
        Format::Text
    } else {
        Format::Svg
    });
    let image = match format {
        Format::Svg => {
            let style = mm_draw::Style {
                colour: !args.no_colour,
                ..mm_draw::Style::default()
            };
            mm_draw::svg_with(mol, &layout, &style)
        }
        Format::Text => {
            let columns = args
                .width
                .or_else(|| std::env::var("COLUMNS").ok()?.parse().ok())
                .unwrap_or(80);
            let style = mm_draw::TextStyle {
                columns: Some(columns),
                // Colour is escape codes, which only a terminal reads.
                colour: to_terminal && !args.no_colour,
                ..mm_draw::TextStyle::default()
            };
            mm_draw::text_with(mol, &layout, &style)
        }
    };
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
