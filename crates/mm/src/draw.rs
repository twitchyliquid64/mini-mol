//! `mm draw`: reads a SMILES string and draws the molecule, as an SVG image
//! or in text.

use std::io::IsTerminal;
use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Args, ValueEnum};
use mm_parse::smiles;

/// The output formats of a drawing.
#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum Format {
    /// An SVG image
    Svg,
    /// Braille characters, for display in a terminal
    Text,
}

#[derive(Args)]
pub struct DrawArgs {
    /// The SMILES, optionally followed by a title: `CCO ethanol`. Quote it
    /// if it contains brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,

    /// The file to write the drawing to. The default is standard output
    #[arg(short, long)]
    output: Option<PathBuf>,

    /// The output format. The default is text if the output is a terminal,
    /// and SVG if the output is a file or a pipe
    #[arg(short, long, value_enum)]
    format: Option<Format>,

    /// The maximum width of a text drawing, in columns. Bonds are shortened
    /// to fit. The default is the width of the terminal from `COLUMNS`, or
    /// 80
    #[arg(short, long, value_name = "COLUMNS")]
    width: Option<usize>,

    /// Draw every label in black instead of the colour of its element
    #[arg(long)]
    no_colour: bool,
}

pub fn run(args: DrawArgs) -> ExitCode {
    let input = args.smiles.join(" ");
    let parsed = match smiles::parse(&input) {
        Ok(parsed) => parsed,
        Err(e) => {
            eprintln!("error: {}", e.pointed(&input));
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
            let style = mm_draw::SvgStyle {
                colour: !args.no_colour,
                ..mm_draw::SvgStyle::default()
            };
            mm_draw::svg_with(&layout, &style)
        }
        Format::Text => {
            let columns = args
                .width
                .or_else(|| std::env::var("COLUMNS").ok()?.parse().ok())
                .unwrap_or(80);
            let style = mm_draw::TextStyle {
                columns: Some(columns),
                // Colour uses escape codes. Only a terminal can show them.
                colour: to_terminal && !args.no_colour,
                ..mm_draw::TextStyle::default()
            };
            mm_draw::text_with(&layout, &style)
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
