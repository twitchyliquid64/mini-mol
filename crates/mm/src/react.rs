//! `mm react`: lists the atoms of a molecule that are likely nucleophiles
//! (electron donors) and electrophiles (electron acceptors).

use std::process::ExitCode;

use clap::Args;
use mm_algo::partial_charges;
use mm_core::Molecule;
use mm_parse::smiles;
use mm_react::{Reactant, ReactiveSite, Role, reactive_sites};

#[derive(Args)]
pub struct ReactArgs {
    /// The SMILES, optionally followed by a title. Quote it if it contains
    /// brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,
}

pub fn run(args: ReactArgs) -> ExitCode {
    let input = args.smiles.join(" ");
    match smiles::parse(&input) {
        Ok(parsed) => {
            print!("{}", describe(parsed.molecule()));
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("error: {}", e.pointed(&input));
            ExitCode::FAILURE
        }
    }
}

/// Returns the nucleophiles of the molecule and then its electrophiles,
/// each in order of decreasing score, one per line. Each line gives the
/// atom, its score, its partial charge and the reason it is listed.
fn describe(mol: &Molecule) -> String {
    let reactant = Reactant::new(mol).expect("SMILES states or infers every hydrogen count");
    let sites = reactive_sites(&reactant);
    let charges = partial_charges(mol).expect("SMILES states or infers every hydrogen count");
    let mut out = String::new();
    for role in [Role::Nucleophile, Role::Electrophile] {
        let mut found: Vec<&ReactiveSite> = sites.of(role).iter().collect();
        // The sort is stable. Sites with equal scores keep their order.
        found.sort_by(|a, b| b.score.total_cmp(&a.score));
        out += &format!(
            "{}s{}\n",
            role.name(),
            if found.is_empty() { "  none" } else { "" }
        );
        for site in found {
            let atom = mol.atom(site.atom);
            let name = format!("{}#{}", atom.element.symbol(), site.atom.index() + 1);
            out += &format!(
                "  {name:<6}{:.2}  {:+.2}  {}\n",
                site.score,
                charges[site.atom],
                site.kind.name()
            );
        }
    }
    if !sites.unscored.is_empty() {
        out += &format!(
            "unscored  {} atoms of a π system too large to work through\n",
            sites.unscored.len()
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn described(input: &str) -> String {
        describe(smiles::parse(input).unwrap().molecule())
    }

    #[test]
    fn lists_each_role_strongest_first() {
        assert_eq!(
            described("C=CC(=O)N"),
            "nucleophiles\n  \
               O#4   0.51  -0.27  lone pair\n  \
               N#5   0.30  -0.37  conjugated lone pair\n\
             electrophiles\n  \
               C#1   0.29  -0.09  conjugate acceptor\n"
        );
        assert_eq!(
            described("CCCC"),
            "nucleophiles  none\nelectrophiles  none\n"
        );
        assert!(
            described(&"C=C".repeat(150))
                .ends_with("unscored  300 atoms of a π system too large to work through\n")
        );
        assert_eq!(
            described("CCBr"),
            "nucleophiles  none\nelectrophiles\n  C#2   0.50  +0.00  leaving group\n"
        );
    }
}
