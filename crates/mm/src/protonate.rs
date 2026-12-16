//! `mm protonate`: reads a SMILES string and prints the main protonation
//! state of the molecule in water at a given pH.

use std::process::ExitCode;

use clap::Args;
use mm_core::Molecule;
use mm_parse::smiles;
use mm_standardise::{IonisableKind, Ph, Protonation, protonate};

#[derive(Args)]
pub struct ProtonateArgs {
    /// The SMILES, optionally followed by a title. Quote it if it contains
    /// brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,
    /// The pH, from 0 to 14
    #[arg(long, default_value = "7.4", value_parser = parse_ph)]
    ph: Ph,
    /// Also list each ionisable site with its group, pKa and state
    #[arg(long)]
    sites: bool,
}

/// Reads a pH from the command line.
fn parse_ph(text: &str) -> Result<Ph, String> {
    let value: f64 = text
        .parse()
        .map_err(|e| format!("{text} is not a number: {e}"))?;
    Ph::new(value).map_err(|e| e.to_string())
}

pub fn run(args: ProtonateArgs) -> ExitCode {
    let input = args.smiles.join(" ");
    let molecule = match smiles::parse(&input) {
        Ok(parsed) => parsed.into_molecule(),
        Err(e) => {
            eprintln!("error: {}", e.pointed(&input));
            return ExitCode::FAILURE;
        }
    };
    let found =
        protonate(&molecule, args.ph).expect("the SMILES reader knows every hydrogen count");
    print!("{}", describe(&found, args.sites));
    ExitCode::SUCCESS
}

/// Returns the canonical SMILES of the result on the first line. If
/// `sites` is true, each ionisable site follows on a line of its own: the
/// atom, the kind of the site, the pKa with the shifts from the other
/// charges, the charged fraction at the pH, and the group.
fn describe(found: &Protonation, sites: bool) -> String {
    let molecule: &Molecule = found.molecule();
    let name = smiles::write_canonical(
        molecule
            .as_checked()
            .expect("the result has known hydrogen counts"),
    );
    let rows = found.sites().iter().filter(|_| sites).map(|state| {
        let site = state.site();
        let atom = molecule.atom(site.atom());
        let label = format!("{}#{}", atom.element.symbol(), site.atom().index() + 1);
        let charge = if state.is_charged() {
            match site.kind() {
                IonisableKind::Acid => "-",
                IonisableKind::Base => "+",
            }
        } else {
            "0"
        };
        format!(
            "  {label:<6}{:<5}{:>5}  {charge}  {:.2}  {}\n",
            site.kind().name(),
            state.pka().to_string(),
            state.charged_fraction(),
            site.group()
        )
    });
    std::iter::once(format!("{name}\n")).chain(rows).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn described(input: &str, ph: f64, sites: bool) -> String {
        let molecule = smiles::parse(input).unwrap().into_molecule();
        describe(&protonate(&molecule, Ph::new(ph).unwrap()).unwrap(), sites)
    }

    #[test]
    fn prints_the_canonical_smiles_of_the_result() {
        assert_eq!(described("NCC(=O)O", 7.4, false), "[NH3+]CC([O-])=O\n");
    }

    #[test]
    fn lists_each_site_with_its_pka_and_state() {
        assert_eq!(
            described("NCC(=O)O", 7.4, true),
            "[NH3+]CC([O-])=O\n\
             \x20 N#1   base   9.6  +  0.99  α-amino acid\n\
             \x20 O#5   acid   2.3  -  1.00  α-amino acid\n"
        );
    }

    #[test]
    fn a_ph_outside_the_range_is_refused() {
        assert!(parse_ph("15").is_err());
        assert!(parse_ph("seven").is_err());
        assert_eq!(parse_ph("5").unwrap().value(), 5.0);
    }
}
