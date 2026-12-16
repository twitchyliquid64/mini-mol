//! `mm standardise` and `mm tautomers`: reads a SMILES string and prints its
//! standard form, a parent, or its tautomers.

use std::process::ExitCode;

use clap::{Args, ValueEnum};
use mm_core::{Molecule, UnknownHydrogens};
use mm_parse::smiles;
use mm_standardise::{
    StandardiseOptions, TautomerSearch, Tautomers, canonical_tautomer, cleanup, disconnect_metals,
    largest_fragment, normalise, reionise, super_parent, tautomers, uncharge,
};

/// The form that `mm standardise` prints.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum Parent {
    /// The largest component of the standard form
    Fragment,
    /// The fragment parent with its charges removed
    Charge,
    /// The canonical tautomer of the standard form
    Tautomer,
    /// The charge parent with no isotopes and no stereo, as its canonical
    /// tautomer
    Super,
}

#[derive(Args)]
pub struct StandardiseArgs {
    /// The SMILES, optionally followed by a title. Quote it if it contains
    /// brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,
    /// Print a parent of the molecule and not its standard form
    #[arg(long, value_enum)]
    parent: Option<Parent>,
    /// Print the molecule after each operation
    #[arg(long)]
    steps: bool,
}

#[derive(Args)]
pub struct TautomersArgs {
    /// The SMILES, optionally followed by a title. Quote it if it contains
    /// brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,
}

/// One operation of a sequence: its name and its function.
type Step = (
    &'static str,
    fn(&Molecule) -> Result<Molecule, UnknownHydrogens>,
);

/// The operations of [`cleanup`], in order.
const CLEANUP: [Step; 3] = [
    ("disconnect_metals", disconnect_metals),
    ("normalise", |m| normalise(m, StandardiseOptions::default())),
    ("reionise", reionise),
];

/// Returns the operations that give `parent`, in order. `None` is the
/// standard form.
///
/// The super parent removes the isotopes and the stereo configurations
/// between two of its operations. This list cannot show that change as
/// one step. For the super parent, the list is that of the charge parent.
/// [`stages`] adds the complete super parent of the input as the last
/// stage.
fn steps(parent: Option<Parent>) -> Vec<Step> {
    let largest: Step = ("largest_fragment", |m| {
        largest_fragment(m, StandardiseOptions::default())
    });
    let again: Step = ("cleanup", |m| cleanup(m, StandardiseOptions::default()));
    let tautomer: Step = ("canonical_tautomer", |m| {
        canonical_tautomer(m, StandardiseOptions::default())
    });
    let uncharged: Step = ("uncharge", uncharge);
    let fragment = || CLEANUP.into_iter().chain([largest]);
    match parent {
        None => CLEANUP.to_vec(),
        Some(Parent::Fragment) => fragment().collect(),
        Some(Parent::Charge | Parent::Super) => fragment().chain([uncharged, again]).collect(),
        Some(Parent::Tautomer) => CLEANUP.into_iter().chain([tautomer, again]).collect(),
    }
}

/// Returns the name and the canonical SMILES of the molecule after each
/// operation that gives `parent`. The first entry is the input. For the
/// super parent, the last entry is the super parent of the input.
fn stages(molecule: &Molecule, parent: Option<Parent>) -> Vec<(&'static str, String)> {
    let known = "the SMILES reader knows every hydrogen count";
    let name = |m: &Molecule| smiles::write_canonical(m.as_checked().expect(known));
    let after: Vec<(&str, Molecule)> = steps(parent)
        .into_iter()
        .scan(molecule.clone(), |current, (step, operation)| {
            *current = operation(current).expect(known);
            Some((step, current.clone()))
        })
        .collect();
    let last = (parent == Some(Parent::Super)).then(|| {
        let result = super_parent(molecule, StandardiseOptions::default()).expect(known);
        ("super_parent", name(&result))
    });
    std::iter::once(("input", name(molecule)))
        .chain(after.iter().map(|(step, m)| (*step, name(m))))
        .chain(last)
        .collect()
}

/// Returns the stages as a table with two columns, the name and the
/// SMILES, one stage on each line.
fn table(stages: &[(&str, String)]) -> String {
    let width = stages.iter().map(|(name, _)| name.len()).max().unwrap_or(0) + 2;
    stages
        .iter()
        .map(|(name, smiles)| format!("{name:<width$}{smiles}\n"))
        .collect()
}

/// Returns the tautomers as a table with two columns, the score and the
/// canonical SMILES. The canonical tautomer is first. The other tautomers
/// follow, highest score first.
fn tautomer_table(found: &Tautomers) -> String {
    let known = "the SMILES reader knows every hydrogen count";
    let canonical = found.canonical();
    let mut rows: Vec<(bool, i32, String)> = found
        .molecules()
        .iter()
        .zip(found.scores())
        .map(|(tautomer, &score)| {
            let name = smiles::write_canonical(tautomer.as_checked().expect(known));
            (std::ptr::eq(tautomer, canonical), score, name)
        })
        .collect();
    rows.sort_by(|a, b| (b.0, b.1, &a.2).cmp(&(a.0, a.1, &b.2)));
    let width = rows
        .iter()
        .map(|(_, score, _)| score.to_string().len())
        .max()
        .unwrap_or(0);
    rows.iter()
        .map(|(_, score, name)| format!("{score:>width$}  {name}\n"))
        .collect()
}

/// Reads the SMILES of the arguments. Prints the error and returns `None`
/// if it is not valid.
fn read(words: &[String]) -> Option<Molecule> {
    let input = words.join(" ");
    smiles::parse(&input)
        .map(|parsed| parsed.into_molecule())
        .map_err(|e| eprintln!("error: {}", e.pointed(&input)))
        .ok()
}

pub fn run(args: StandardiseArgs) -> ExitCode {
    let Some(molecule) = read(&args.smiles) else {
        return ExitCode::FAILURE;
    };
    let stages = stages(&molecule, args.parent);
    if args.steps {
        print!("{}", table(&stages));
    } else if let Some((_, result)) = stages.last() {
        println!("{result}");
    }
    ExitCode::SUCCESS
}

pub fn run_tautomers(args: TautomersArgs) -> ExitCode {
    let Some(molecule) = read(&args.smiles) else {
        return ExitCode::FAILURE;
    };
    let options = StandardiseOptions::default();
    let found =
        tautomers(&molecule, options).expect("the SMILES reader knows every hydrogen count");
    print!("{}", tautomer_table(&found));
    let limit = match found.search() {
        TautomerSearch::Complete => return ExitCode::SUCCESS,
        TautomerSearch::TautomerLimit => format!("{} tautomers", options.max_tautomers),
        TautomerSearch::TransformLimit => format!("{} transforms", options.max_transforms),
    };
    eprintln!("note: the search stopped at the limit of {limit}. The list is not complete.");
    ExitCode::SUCCESS
}

#[cfg(test)]
mod tests {

    use super::*;

    fn last(input: &str, parent: Option<Parent>) -> String {
        stages(&smiles::molecule(input).unwrap(), parent)
            .pop()
            .unwrap()
            .1
    }

    #[test]
    fn the_standard_form_has_the_steps_of_the_cleanup() {
        let stages = stages(&smiles::molecule("CC(=O)O[Na]").unwrap(), None);
        let names: Vec<&str> = stages.iter().map(|(name, _)| *name).collect();
        assert_eq!(
            names,
            ["input", "disconnect_metals", "normalise", "reionise"]
        );
        assert_eq!(stages[1].1, "[Na+].CC([O-])=O");
    }

    #[test]
    fn each_parent_ends_with_its_result() {
        let salt = "[Na+].[O-]c1ccccn1";
        assert_eq!(last(salt, Some(Parent::Fragment)), "[O-]c1ccccn1");
        assert_eq!(last(salt, Some(Parent::Charge)), "Oc1ccccn1");
        assert_eq!(last("Oc1ccccn1", Some(Parent::Tautomer)), "O=c1cccc[nH]1");
        assert_eq!(last(salt, Some(Parent::Super)), "O=c1cccc[nH]1");
    }

    #[test]
    fn the_super_parent_has_no_isotope_and_no_stereo() {
        assert_eq!(
            last("[13CH3][C@H](N)C(=O)O", Some(Parent::Super)),
            "CC(N)C(=O)O"
        );
    }

    #[test]
    fn the_table_has_a_name_and_a_smiles_on_each_line() {
        let table = table(&stages(&smiles::molecule("CC(=O)O[Na]").unwrap(), None));
        let lines: Vec<&str> = table.lines().collect();
        assert_eq!(lines[0], "input              CC(=O)O[Na]");
        assert_eq!(lines.len(), 4);
    }

    #[test]
    fn the_canonical_tautomer_is_first() {
        let options = StandardiseOptions::default();
        let table =
            tautomer_table(&tautomers(&smiles::molecule("Oc1ccccn1").unwrap(), options).unwrap());
        let lines: Vec<&str> = table.lines().collect();
        assert_eq!(lines[0], "102  O=c1cccc[nH]1");
        assert_eq!(lines.len(), 3);
    }
}
