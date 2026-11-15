//! `mm smiles`: read a SMILES string and describe the molecule.

use std::fmt::Write as _;
use std::process::ExitCode;

use clap::Args;
use mm_core::{Huckel, Molecule, Ring};
use mm_parse::smiles::{self, Smiles};

#[derive(Args)]
pub struct SmilesArgs {
    /// The SMILES, optionally followed by a title: `CCO ethanol`. Quote it
    /// if it holds brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,
}

pub fn run(args: SmilesArgs) -> ExitCode {
    let input = args.smiles.join(" ");
    match smiles::parse(&input) {
        Ok(parsed) => {
            print!("{}", describe(&parsed));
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

/// A description of the molecule, one fact a line.
fn describe(parsed: &Smiles) -> String {
    let mol = parsed.molecule();
    let formula = mol.formula();
    let mut out = String::new();
    let mut line = |label: &str, value: String| {
        let _ = writeln!(out, "{label:<9}{value}");
    };

    if let Some(name) = parsed.name() {
        line("name", name.to_owned());
    }
    line("formula", formula.to_string());
    line("weight", format!("{:.2} g/mol", formula.weight()));
    if formula.charge() != 0 {
        line("charge", format!("{:+}", formula.charge()));
    }
    let implicit: u32 = mol
        .atoms()
        .map(|a| u32::from(a.hydrogens.unwrap_or(0)))
        .sum();
    line(
        "atoms",
        format!("{}, with {implicit} implicit hydrogens", mol.len()),
    );
    line("bonds", mol.bonds().len().to_string());
    let parts = parts(mol);
    if parts > 1 {
        line("parts", parts.to_string());
    }
    let chiral = mol
        .atoms()
        .filter(|a| parsed.chirality(a.id()).is_some())
        .count();
    let directed = mol
        .bonds()
        .iter()
        .filter_map(|b| mol.bond_between(b.atoms().0, b.atoms().1))
        .filter(|&b| parsed.direction(b).is_some())
        .count();
    let stereo = chiral + directed;
    if stereo > 0 {
        let marks = if stereo == 1 { "mark" } else { "marks" };
        line(
            "stereo",
            format!("{stereo} {marks}, kept but not interpreted"),
        );
    }

    let systems = mol.ring_systems().len();
    line(
        "rings",
        match mol.rings().len() {
            0 => "none".to_owned(),
            n => format!(
                "{n}, in {systems} ring system{}; atoms #1, #2, ... in the order written",
                if systems == 1 { "" } else { "s" }
            ),
        },
    );
    let rows: Vec<(String, &Ring)> = mol
        .rings()
        .iter()
        .map(|ring| {
            let atoms: Vec<String> = ring
                .atoms()
                .iter()
                .map(|&id| format!("{}#{}", mol.atom(id).element.symbol(), id.index() + 1))
                .collect();
            (atoms.join(" "), ring)
        })
        .collect();
    let width = rows.iter().map(|(atoms, _)| atoms.len()).max().unwrap_or(0);
    for (atoms, ring) in rows {
        let _ = writeln!(
            out,
            "  {:>2}  {atoms:<width$}  {}",
            ring.len(),
            aromaticity(ring)
        );
    }
    out
}

/// Whether a ring is aromatic: as stated by the SMILES, and by Hückel's
/// rule, saying so where the two differ.
fn aromaticity(ring: &Ring) -> &'static str {
    match (ring.is_stated_aromatic(), ring.huckel()) {
        (true, Huckel::Aromatic) => "aromatic",
        (false, Huckel::NotAromatic) => "not aromatic",
        (false, Huckel::Aromatic) => "aromatic by Hückel's rule, though not written so",
        (true, Huckel::NotAromatic) => "written aromatic, though not by Hückel's rule",
        (true, Huckel::Unknown) => "written aromatic; Hückel's rule undecided",
        (false, Huckel::Unknown) => "not written aromatic; Hückel's rule undecided",
    }
}

/// How many disconnected parts the molecule has, as `.` separates them.
fn parts(mol: &Molecule) -> usize {
    let mut seen = vec![false; mol.len()];
    let mut parts = 0;
    for start in mol.atoms() {
        if seen[start.id().index()] {
            continue;
        }
        parts += 1;
        seen[start.id().index()] = true;
        let mut stack = vec![start];
        while let Some(atom) = stack.pop() {
            for (next, _) in atom.neighbours() {
                if !seen[next.id().index()] {
                    seen[next.id().index()] = true;
                    stack.push(next);
                }
            }
        }
    }
    parts
}

#[cfg(test)]
mod tests {
    use super::*;

    fn describe_str(input: &str) -> String {
        describe(&smiles::parse(input).unwrap())
    }

    #[test]
    fn caffeine() {
        let out = describe_str("Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine");
        assert_eq!(
            out,
            "\
name     caffeine
formula  C8H10N4O2
weight   194.19 g/mol
atoms    14, with 10 implicit hydrogens
bonds    15
rings    2, in 1 ring system; atoms #1, #2, ... in the order written
   5  N#2 C#3 N#4 C#5 C#6        aromatic
   6  C#5 C#6 C#7 N#9 C#11 N#13  aromatic
"
        );
    }

    #[test]
    fn salts_charges_and_stereo() {
        let out = describe_str("[Na+].[Cl-]");
        assert!(out.contains("parts    2\n"), "{out}");
        assert!(!out.contains("charge"), "{out}");
        assert!(describe_str("[NH4+]").contains("charge   +1\n"));
        assert!(describe_str("F/C=C/F").contains("stereo   2 marks"));
        assert!(describe_str("CCO").contains("rings    none\n"));
    }
}
