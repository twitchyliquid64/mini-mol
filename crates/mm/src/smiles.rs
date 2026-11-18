//! `mm smiles`: read a SMILES string and describe the molecule.

use std::fmt::Write as _;
use std::process::ExitCode;

use clap::Args;
use mm_core::{AtomId, Geometry, Huckel, Molecule, Neighbour, Ring, Winding};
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
    let mut head = String::new();
    let mut line = |label: &str, value: String| {
        let _ = writeln!(head, "{label:<9}{value}");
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
    let mut out = head;
    let name = |id: AtomId| format!("{}#{}", mol.atom(id).element.symbol(), id.index() + 1);
    stereo(parsed, &name, &mut out);

    let systems = mol.ring_systems().len();
    let _ = writeln!(
        out,
        "{:<9}{}",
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
            let atoms: Vec<String> = ring.atoms().iter().map(|&id| name(id)).collect();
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
    // The ring systems with a numbering of their own, each atom by its
    // locant there and its place in the SMILES.
    for (i, numbering) in mm_algo::ring_numberings(mol).iter().enumerate() {
        let atoms: Vec<String> = numbering
            .locants
            .iter()
            .map(|(label, id)| {
                let symbol = mol.atom(id).element.symbol();
                format!("{symbol}{label} is #{}", id.index() + 1)
            })
            .collect();
        let _ = writeln!(
            out,
            "{:<9}as {}: {}",
            if i == 0 { "locants" } else { "" },
            numbering.parent,
            atoms.join(", ")
        );
    }
    out
}

/// The molecule's stereo: each tetrahedral centre and each double bond with
/// a geometry, and how many of the SMILES's marks went into neither.
fn stereo(parsed: &Smiles, name: &dyn Fn(AtomId) -> String, out: &mut String) {
    let mol = parsed.molecule();
    let centres = mol.stereocentres();
    let doubles: Vec<_> = mol
        .bonds()
        .iter()
        .filter(|b| b.stereo().is_some())
        .collect();

    // A `@` on an atom that is no centre, and a `/` or `\` on a bond beside
    // no double bond with a geometry.
    let on_stereo_bond = |id: AtomId| {
        doubles
            .iter()
            .any(|b| b.atoms().0 == id || b.atoms().1 == id)
    };
    let unused = mol
        .atoms()
        .filter(|a| parsed.chirality(a.id()).is_some() && a.stereo().is_none())
        .count()
        + mol
            .bonds_with_ids()
            .filter(|&(id, bond)| {
                let (a, b) = bond.atoms();
                parsed.direction(id).is_some() && !on_stereo_bond(a) && !on_stereo_bond(b)
            })
            .count();
    if centres.is_empty() && doubles.is_empty() && unused == 0 {
        return;
    }

    let count = |n: usize, one: &str, many: &str| match n {
        0 => None,
        1 => Some(format!("1 {one}")),
        n => Some(format!("{n} {many}")),
    };
    let summary: Vec<String> = [
        count(centres.len(), "tetrahedral centre", "tetrahedral centres"),
        count(
            doubles.len(),
            "cis/trans double bond",
            "cis/trans double bonds",
        ),
        count(unused, "mark not interpreted", "marks not interpreted"),
    ]
    .into_iter()
    .flatten()
    .collect();
    let _ = writeln!(out, "{:<9}{}", "stereo", summary.join(", "));

    let mut rows: Vec<(String, String)> = Vec::new();
    for centre in centres {
        let [from, rest @ ..] = centre.neighbours().map(|n| match n {
            Neighbour::Atom(id) => name(id),
            Neighbour::Hydrogen => "H".to_owned(),
            Neighbour::LonePair => "lone pair".to_owned(),
        });
        let winding = match centre.winding() {
            Winding::Clockwise => "clockwise",
            Winding::Anticlockwise => "anticlockwise",
        };
        rows.push((
            name(centre.centre()),
            format!("seen from {from}: {} run {winding}", rest.join(", ")),
        ));
    }
    for bond in doubles {
        let (a, b) = bond.atoms();
        let stereo = bond.stereo().expect("kept for having one");
        let (beside_a, beside_b) = stereo.references();
        let geometry = match stereo.geometry() {
            Geometry::Cis => "cis",
            Geometry::Trans => "trans",
        };
        rows.push((
            format!("{}={}", name(a), name(b)),
            format!("{} and {} are {geometry}", name(beside_a), name(beside_b)),
        ));
    }
    let width = rows.iter().map(|(what, _)| what.len()).max().unwrap_or(0);
    for (what, how) in rows {
        let _ = writeln!(out, "  {what:<width$}  {how}");
    }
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
locants  as purine: N1 is #9, C2 is #11, N3 is #13, C4 is #5, C5 is #6, C6 is #7, N7 is #2, C8 is #3, N9 is #4
"
        );
    }

    #[test]
    fn salts_and_charges() {
        let out = describe_str("[Na+].[Cl-]");
        assert!(out.contains("parts    2\n"), "{out}");
        assert!(!out.contains("charge"), "{out}");
        assert!(describe_str("[NH4+]").contains("charge   +1\n"));
        assert!(describe_str("CCO").contains("rings    none\n"));
        assert!(!describe_str("CCO").contains("stereo"));
    }

    #[test]
    fn stereo() {
        let out = describe_str("C/C=C/[C@@H](O)Cl");
        assert!(
            out.contains(
                "\
stereo   1 tetrahedral centre, 1 cis/trans double bond
  C#4      seen from C#3: O#5, Cl#6, H run clockwise
  C#2=C#3  C#1 and C#4 are trans
"
            ),
            "{out}"
        );
        assert!(describe_str("F/C=CF").contains("stereo   1 mark not interpreted\n"));
        assert!(describe_str("CCO").contains("rings    none\n"));
    }
}
