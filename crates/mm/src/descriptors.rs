//! `mm descriptors`: reads a SMILES string and prints the descriptors of
//! the molecule.

use std::process::ExitCode;

use clap::Args;
use mm_descriptors::{Descriptors, Entry, Value};
use mm_parse::smiles;

#[derive(Args)]
pub struct DescriptorsArgs {
    /// The SMILES, optionally followed by a title. Quote it if it contains
    /// brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,
    /// Print one JSON object, with the name of each descriptor as a key
    #[arg(long)]
    json: bool,
}

pub fn run(args: DescriptorsArgs) -> ExitCode {
    let input = args.smiles.join(" ");
    let molecule = match smiles::parse(&input) {
        Ok(parsed) => parsed.into_molecule(),
        Err(e) => {
            eprintln!("error: {}", e.pointed(&input));
            return ExitCode::FAILURE;
        }
    };
    let entries = Descriptors::new(&molecule)
        .expect("the SMILES reader knows every hydrogen count")
        .entries();
    if args.json {
        println!("{}", json(&entries));
    } else {
        print!("{}", table(&entries));
    }
    ExitCode::SUCCESS
}

/// Returns the descriptors as a table with two columns, the name and the
/// value, one descriptor on each line.
fn table(entries: &[Entry]) -> String {
    let width = entries.iter().map(|e| e.name.len()).max().unwrap_or(0) + 2;
    entries
        .iter()
        .map(|Entry { name, value }| format!("{name:<width$}{value}\n"))
        .collect()
}

/// Returns the descriptors as one JSON object. A real number has its full
/// precision. An unknown value is `null`. The names need no escape,
/// because they contain only lowercase letters and underscores.
fn json(entries: &[Entry]) -> String {
    let members: Vec<String> = entries
        .iter()
        .map(|Entry { name, value }| {
            let value = match value {
                Value::Integer(n) => n.to_string(),
                Value::Real(x) if x.is_finite() => x.to_string(),
                Value::Real(_) | Value::Unknown => "null".to_owned(),
            };
            format!("\"{name}\":{value}")
        })
        .collect();
    format!("{{{}}}", members.join(","))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn entries(input: &str) -> Vec<Entry> {
        let molecule = smiles::parse(input).unwrap().into_molecule();
        Descriptors::new(&molecule).unwrap().entries()
    }

    #[test]
    fn table_has_a_name_and_a_value_on_each_line() {
        let table = table(&entries("CCO"));
        let lines: Vec<&str> = table.lines().collect();
        assert_eq!(lines[0], "molecular_weight           46.0690");
        assert!(lines.contains(&"hbond_donors               1"));
        assert_eq!(lines.len(), entries("CCO").len());
    }

    #[test]
    fn json_is_one_object() {
        let json = json(&entries("CCO"));
        assert!(json.starts_with(r#"{"molecular_weight":46.069,"exact_mass":46.04186"#));
        assert!(json.contains(r#""hbond_donors":1,"#));
        assert!(json.ends_with('}'));
    }

    #[test]
    fn unknown_mass_is_null() {
        let json = json(&entries("[2000C]"));
        assert!(json.starts_with(r#"{"molecular_weight":null,"exact_mass":null,"#));
        assert!(table(&entries("[2000C]")).starts_with("molecular_weight           unknown\n"));
    }
}
