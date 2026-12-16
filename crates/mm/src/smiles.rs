//! `mm smiles`: reads a SMILES string and describes the molecule.

use std::process::ExitCode;

use clap::Args;
use mm_core::{AtomId, AtomMap, Geometry, Molecule, Neighbour, Ring, Winding};
use mm_parse::smiles::{self, Smiles};

#[derive(Args)]
pub struct SmilesArgs {
    /// The SMILES, optionally followed by a title: `CCO ethanol`. Quote it
    /// if it contains brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,
    /// Print only the canonical SMILES, for use in a pipe
    #[arg(long)]
    canonical: bool,
}

pub fn run(args: SmilesArgs) -> ExitCode {
    let input = args.smiles.join(" ");
    match smiles::parse(&input) {
        Ok(parsed) if args.canonical => {
            println!("{}", canonical(parsed.molecule()));
            ExitCode::SUCCESS
        }
        Ok(parsed) => {
            print!("{}", describe(&parsed));
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("error: {}", e.pointed(&input));
            ExitCode::FAILURE
        }
    }
}

/// Returns the canonical SMILES of `mol`.
fn canonical(mol: &Molecule) -> String {
    smiles::write_canonical(
        mol.as_checked()
            .expect("the SMILES reader knows every hydrogen count"),
    )
}

/// Returns a description of the molecule, one fact per line.
fn describe(parsed: &Smiles) -> String {
    let mol = parsed.molecule();
    let formula = mol.formula();
    let mut head = String::new();
    let mut line = |label: &str, value: String| {
        head += &format!("{label:<10}{value}\n");
    };

    if let Some(name) = parsed.name() {
        line("name", name.to_owned());
    }
    line("canonical", canonical(mol));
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
    out += &format!(
        "{:<10}{}\n",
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
        out += &format!(
            "  {:>2}  {atoms:<width$}  {}\n",
            ring.len(),
            ring.aromaticity_description()
        );
    }
    // The ring systems that have a standard numbering. Each atom shows its
    // locant and its position in the SMILES.
    let numberings =
        mm_algo::ring_numberings(mol).expect("SMILES states or infers every hydrogen count");
    for (i, numbering) in numberings.iter().enumerate() {
        let atoms: Vec<String> = numbering
            .locants
            .iter()
            .map(|(label, id)| {
                let symbol = mol.atom(id).element.symbol();
                format!("{symbol}{label} is #{}", id.index() + 1)
            })
            .collect();
        out += &format!(
            "{:<10}as {}: {}\n",
            if i == 0 { "locants" } else { "" },
            numbering.parent,
            atoms.join(", ")
        );
    }
    out
}

/// Returns the stereochemistry of the molecule: each tetrahedral centre,
/// each double bond with a cis or trans configuration, and the number of
/// stereo marks in the SMILES that apply to neither.
fn stereo(parsed: &Smiles, name: &dyn Fn(AtomId) -> String, out: &mut String) {
    let mol = parsed.molecule();
    let centres = mol.stereocentres();
    let doubles: Vec<_> = mol.bonds().filter(|b| b.stereo().is_some()).collect();

    // Count a `@` on an atom that is not a stereocentre, and a `/` or `\`
    // on a bond that is not next to a stereo double bond.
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
            .bonds()
            .filter(|bond| {
                let (a, b) = bond.atoms();
                parsed.direction(bond.id()).is_some() && !on_stereo_bond(a) && !on_stereo_bond(b)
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
    out.push_str(&format!("{:<10}{}\n", "stereo", summary.join(", ")));

    let labels = mm_algo::cip_labels(mol).expect("the SMILES reader knows every hydrogen count");
    // The CIP label in brackets, or nothing if the rules give none.
    let tag = |label: Option<String>| label.map(|l| format!("({l}) ")).unwrap_or_default();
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
            format!(
                "{}seen from {from}: {} run {winding}",
                tag(labels.centre(centre.centre()).map(|l| l.to_string())),
                rest.join(", ")
            ),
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
            format!(
                "{}{} and {} are {geometry}",
                tag(labels.bond(bond.id()).map(|l| l.to_string())),
                name(beside_a),
                name(beside_b)
            ),
        ));
    }
    let width = rows.iter().map(|(what, _)| what.len()).max().unwrap_or(0);
    for (what, how) in rows {
        out.push_str(&format!("  {what:<width$}  {how}\n"));
    }
}

/// Returns the number of connected components of the molecule. A `.` in the
/// SMILES separates them.
fn parts(mol: &Molecule) -> usize {
    let mut seen = AtomMap::new(mol, false);
    let mut parts = 0;
    for start in mol.atoms() {
        if seen[start.id()] {
            continue;
        }
        parts += 1;
        seen[start.id()] = true;
        let mut stack = vec![start];
        while let Some(atom) = stack.pop() {
            for next in atom.neighbours() {
                if !seen[next.id()] {
                    seen[next.id()] = true;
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
name      caffeine
canonical Cn1cnc2c1c(=O)n(C)c(=O)n2C
formula   C8H10N4O2
weight    194.19 g/mol
atoms     14, with 10 implicit hydrogens
bonds     15
rings     2, in 1 ring system; atoms #1, #2, ... in the order written
   5  N#2 C#3 N#4 C#5 C#6        aromatic
   6  C#5 C#6 C#7 N#9 C#11 N#13  aromatic
locants   as purine: N1 is #9, C2 is #11, N3 is #13, C4 is #5, C5 is #6, C6 is #7, N7 is #2, C8 is #3, N9 is #4
"
        );
    }

    #[test]
    fn the_canonical_smiles_does_not_depend_on_how_it_is_written() {
        let line = |input: &str| {
            let out = describe_str(input);
            out.lines()
                .find(|line| line.starts_with("canonical"))
                .unwrap()
                .to_owned()
        };
        assert_eq!(line("OCC"), "canonical CCO");
        assert_eq!(line("C(O)C"), line("OCC"));
    }

    #[test]
    fn salts_and_charges() {
        let out = describe_str("[Na+].[Cl-]");
        assert!(out.contains("parts     2\n"), "{out}");
        assert!(!out.contains("charge"), "{out}");
        assert!(describe_str("[NH4+]").contains("charge    +1\n"));
        assert!(describe_str("CCO").contains("rings     none\n"));
        assert!(!describe_str("CCO").contains("stereo"));
    }

    #[test]
    fn stereo() {
        let out = describe_str("C/C=C/[C@@H](O)Cl");
        assert!(
            out.contains(
                "\
stereo    1 tetrahedral centre, 1 cis/trans double bond
  C#4      (S) seen from C#3: O#5, Cl#6, H run clockwise
  C#2=C#3  (E) C#1 and C#4 are trans
"
            ),
            "{out}"
        );
        assert!(describe_str("F/C=CF").contains("stereo    1 mark not interpreted\n"));
        assert!(describe_str("CCO").contains("rings     none\n"));
    }
}
