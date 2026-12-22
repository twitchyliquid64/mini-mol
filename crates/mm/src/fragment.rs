//! `mm fragment`: the scaffold of a molecule, its RECAP and BRICS
//! fragments, and the R groups of a series.

use std::process::ExitCode;

use clap::{Args, Subcommand};
use mm_core::CheckedMolecule;
use mm_fragment::{
    BricsOptions, RGroupOptions, RGroups, RecapOptions, brics, decompose_r_groups,
    generic_framework, murcko_scaffold, recap, replace_core, replace_side_chains,
};
use mm_parse::{smarts, smiles};
use mm_query::Target;

#[derive(Args)]
pub struct FragmentArgs {
    #[command(subcommand)]
    command: FragmentCommand,
}

#[derive(Subcommand)]
enum FragmentCommand {
    /// Print the Murcko scaffold of a molecule: its rings and the chains between them
    #[command(
        long_about = "Read a SMILES string and print the canonical SMILES of its Murcko scaffold: the rings, the chains that join two rings, and each atom with a double bond to one of them. The side chains are removed.\n\nWith --generic, print the generic framework of the scaffold: each atom is a carbon atom and each bond is a single bond. Two molecules with the same framework have the same arrangement of rings.\n\nThe rules are those of RDKit (MurckoScaffold). A molecule with no ring has no scaffold.\n\n   \
                      mm fragment scaffold 'CC(=O)Nc1ccc(O)cc1'\n   \
                      mm fragment scaffold --generic 'Cc1ccc(cc1)C(=O)NCc1ccncc1'"
    )]
    Scaffold(ScaffoldArgs),
    /// Cut a core out of a molecule, and print the side chains and the core
    #[command(
        long_about = "Read a SMARTS pattern for a core and a SMILES string. Find the core in the molecule and print two lines: the side chains without the core, and the core without the side chains. A wildcard atom with a label, such as [1*], is at each place where a side chain was on the core. The same label is on the side chain and on the core.\n\nThe first match of the pattern is used. The rules are those of ReplaceCore and ReplaceSidechains of RDKit.\n\n   \
                      mm fragment cut --core 'c1cncnc1' 'BrCCc1cncnc1C(=O)O'"
    )]
    Cut(CutArgs),
    /// Print the RECAP fragments of a molecule
    #[command(
        long_about = "Read a SMILES string and print its RECAP fragments, one on each line. RECAP cuts the bonds that common reactions make: amide, ester, amine, urea, ether, olefin, sulfonamide, and the bonds between two aromatic rings and from an aromatic nitrogen. A wildcard atom * is at each end of a cut bond.\n\nThe output is the fragments that no rule can cut. With --all, it is each fragment that a sequence of cuts makes. No cut makes a fragment that is only a methyl, ethyl or propyl group. With --min-atoms, the limit is that number of atoms.\n\nThe rules are those of RDKit (Recap.RecapDecompose).\n\n   \
                      mm fragment recap 'C1CC1Oc1ccccc1-c1ncc(OC)cc1'"
    )]
    Recap(RecapArgs),
    /// Print the BRICS fragments of a molecule
    #[command(
        long_about = "Read a SMILES string and print its BRICS fragments, one on each line. BRICS cuts a bond between two atoms of sixteen kinds, such as the carbon of an amide (1), an amine nitrogen (5) and an aromatic carbon (16). A wildcard atom is at each end of a cut bond. Its label is the kind of the atom that it is bonded to: [16*]c1ccccc1.\n\nThe rules are those of RDKit (BRICS.BRICSDecompose). A molecule with no BRICS bond is printed as it is.\n\n   \
                      mm fragment brics 'CCCOCc1cc(c2ncccc2)ccc1'"
    )]
    Brics(BricsArgs),
    /// Print the R groups of a series of molecules that have one core
    #[command(
        long_about = "Read a core and a series of molecules, as SMILES, and print a table: one line for each molecule, with its substituent at each attachment point of the core.\n\nIn the core, a wildcard atom with a label is an attachment point: [1*]c1ccccc1[2*] has R1 and R2 on two ring atoms beside each other. A substituent on a core atom with no attachment point gets a new label. A core with no attachment points gets a label for each substituted atom. The first line of the output is the core with each label.\n\nAn R group is written with the label on its wildcard atom: [1*]C is a methyl group at R1, and [1*H] is a hydrogen. A molecule that does not have the core has a - in each column.\n\n   \
                      mm fragment rgroups --core '[1*]c1ccnc([2*])c1' 'Cc1ccnc(O)c1' 'CCc1ccncc1'"
    )]
    Rgroups(RGroupArgs),
}

#[derive(Args)]
pub struct ScaffoldArgs {
    /// The SMILES, optionally followed by a title. Quote it if it contains
    /// brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,

    /// Print the generic framework of the scaffold
    #[arg(long)]
    generic: bool,
}

#[derive(Args)]
pub struct CutArgs {
    /// The core, as a SMARTS pattern
    #[arg(long)]
    core: String,

    /// The SMILES, optionally followed by a title. Quote it if it contains
    /// brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,
}

#[derive(Args)]
pub struct RecapArgs {
    /// The SMILES, optionally followed by a title. Quote it if it contains
    /// brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,

    /// Print each fragment, and not only the fragments that no rule can cut
    #[arg(long)]
    all: bool,

    /// The smallest fragment that a cut can make, as a number of atoms
    #[arg(long, value_name = "N")]
    min_atoms: Option<std::num::NonZeroUsize>,
}

#[derive(Args)]
pub struct BricsArgs {
    /// The SMILES, optionally followed by a title. Quote it if it contains
    /// brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,

    /// The smallest fragment that a cut can make, as a number of atoms
    #[arg(long, value_name = "N", default_value_t = 1)]
    min_atoms: usize,
}

#[derive(Args)]
pub struct RGroupArgs {
    /// The core, as SMILES. A wildcard atom with a label is an attachment
    /// point
    #[arg(long)]
    core: String,

    /// Give no line of R groups to a molecule with a substituent on a core
    /// atom that has no attachment point
    #[arg(long)]
    only_at_labels: bool,

    /// The SMILES of each molecule. Quote each one
    #[arg(required = true, num_args = 1..)]
    molecules: Vec<String>,
}

/// Reads `input` as SMILES with an optional title. Prints the error and
/// returns `None` if it is not SMILES.
fn read(input: &str) -> Option<CheckedMolecule> {
    smiles::parse(input)
        .map(|parsed| parsed.into_checked())
        .map_err(|e| eprintln!("error: {}", e.pointed(input)))
        .ok()
}

/// Returns the canonical SMILES of each molecule, sorted, one on each
/// line.
fn lines<'a>(molecules: impl Iterator<Item = &'a CheckedMolecule>) -> String {
    let mut written: Vec<String> = molecules.map(smiles::write_canonical).collect();
    written.sort();
    written.iter().map(|line| format!("{line}\n")).collect()
}

/// Returns the output of `mm fragment scaffold`, or the reason that there
/// is none.
fn scaffold_text(molecule: &CheckedMolecule, generic: bool) -> Result<String, String> {
    let scaffold = murcko_scaffold(molecule).into_molecule();
    if scaffold.is_empty() {
        return Err("the molecule has no ring, so it has no scaffold".to_owned());
    }
    match generic {
        false => Ok(smiles::write_canonical(&scaffold)),
        true => generic_framework(&scaffold)
            .map(|framework| smiles::write_canonical(&framework))
            .map_err(|e| e.to_string()),
    }
}

/// Returns the output of `mm fragment cut`, or `None` if the molecule does
/// not have the core.
fn cut_text(molecule: &CheckedMolecule, core: &mm_query::Query) -> Option<String> {
    let found = core.first_match(&Target::new(molecule))?;
    let side_chains = replace_core(molecule, found.atoms());
    let core = replace_side_chains(molecule, found.atoms());
    Some(format!(
        "side chains  {}\ncore         {}\n",
        smiles::write_canonical(&side_chains),
        smiles::write_canonical(&core)
    ))
}

/// Returns the output of `mm fragment rgroups`: the core, a line of
/// column names, and one line for each molecule.
fn r_group_table(inputs: &[String], table: &RGroups) -> String {
    let header: Vec<String> = std::iter::once("molecule".to_owned())
        .chain(table.labels().iter().map(|label| format!("R{label}")))
        .collect();
    let rows = inputs.iter().zip(table.rows()).map(|(input, row)| {
        let groups = table.labels().iter().map(|&label| {
            row.as_ref()
                .and_then(|row| row.group(label))
                .map_or_else(|| "-".to_owned(), smiles::write_canonical)
        });
        std::iter::once(input.clone()).chain(groups).collect()
    });
    let cells: Vec<Vec<String>> = std::iter::once(header).chain(rows).collect();
    let widths: Vec<usize> = (0..=table.labels().len())
        .map(|column| {
            cells
                .iter()
                .map(|row| row[column].chars().count())
                .max()
                .unwrap_or(0)
        })
        .collect();
    let body: String = cells
        .iter()
        .map(|row| {
            let line: Vec<String> = row
                .iter()
                .zip(&widths)
                .map(|(cell, &width)| format!("{cell:<width$}"))
                .collect();
            format!("{}\n", line.join("  ").trim_end())
        })
        .collect();
    format!("core  {}\n\n{body}", smiles::write_canonical(table.core()))
}

pub fn run(args: FragmentArgs) -> ExitCode {
    match args.command {
        FragmentCommand::Scaffold(args) => {
            let Some(molecule) = read(&args.smiles.join(" ")) else {
                return ExitCode::FAILURE;
            };
            match scaffold_text(&molecule, args.generic) {
                Ok(text) => println!("{text}"),
                Err(reason) => {
                    eprintln!("error: {reason}");
                    return ExitCode::FAILURE;
                }
            }
        }
        FragmentCommand::Cut(args) => {
            let core = match smarts::parse(&args.core) {
                Ok(core) => core,
                Err(e) => {
                    eprintln!("error: {}", e.pointed(&args.core));
                    return ExitCode::FAILURE;
                }
            };
            let Some(molecule) = read(&args.smiles.join(" ")) else {
                return ExitCode::FAILURE;
            };
            match cut_text(&molecule, &core) {
                Some(text) => print!("{text}"),
                None => {
                    eprintln!("error: the molecule does not have the core");
                    return ExitCode::FAILURE;
                }
            }
        }
        FragmentCommand::Recap(args) => {
            let Some(molecule) = read(&args.smiles.join(" ")) else {
                return ExitCode::FAILURE;
            };
            let options = RecapOptions {
                min_atoms: args.min_atoms,
            };
            let found = recap(&molecule, options);
            match args.all {
                true => print!("{}", lines(found.fragments())),
                false => print!("{}", lines(found.leaves())),
            }
            if found.fragments().next().is_none() {
                eprintln!("note: no RECAP rule cuts the molecule.");
            }
        }
        FragmentCommand::Brics(args) => {
            let Some(molecule) = read(&args.smiles.join(" ")) else {
                return ExitCode::FAILURE;
            };
            let options = BricsOptions {
                min_atoms: args.min_atoms,
            };
            print!("{}", lines(brics(&molecule, options).iter()));
        }
        FragmentCommand::Rgroups(args) => {
            let Some(core) = read(&args.core) else {
                return ExitCode::FAILURE;
            };
            let Some(molecules) = args
                .molecules
                .iter()
                .map(|input| read(input))
                .collect::<Option<Vec<_>>>()
            else {
                return ExitCode::FAILURE;
            };
            let options = RGroupOptions {
                only_at_labels: args.only_at_labels,
            };
            match decompose_r_groups(&core, &molecules, options) {
                Ok(table) => print!("{}", r_group_table(&args.molecules, &table)),
                Err(e) => {
                    eprintln!("error: {e}");
                    return ExitCode::FAILURE;
                }
            }
        }
    }
    ExitCode::SUCCESS
}

#[cfg(test)]
mod tests {
    use super::*;

    fn molecule(input: &str) -> CheckedMolecule {
        smiles::molecule(input).unwrap()
    }

    #[test]
    fn the_scaffold_is_printed_as_canonical_smiles() {
        let paracetamol = molecule("CC(=O)Nc1ccc(O)cc1");
        assert_eq!(scaffold_text(&paracetamol, false).unwrap(), "c1ccccc1");
        assert_eq!(scaffold_text(&paracetamol, true).unwrap(), "C1CCCCC1");
    }

    #[test]
    fn a_molecule_with_no_ring_has_no_scaffold() {
        assert!(scaffold_text(&molecule("CCO"), false).is_err());
    }

    #[test]
    fn a_cut_prints_the_side_chains_and_the_core() {
        let core = smarts::parse("c1cncnc1").unwrap();
        let text = cut_text(&molecule("BrCCc1cncnc1C(=O)O"), &core).unwrap();
        assert_eq!(
            text,
            "side chains  [1*]CCBr.[2*]C(=O)O\ncore         [1*]c1cncnc1[2*]\n"
        );
        assert!(cut_text(&molecule("CCO"), &core).is_none());
    }

    #[test]
    fn the_fragments_are_sorted_one_on_each_line() {
        let found = brics(&molecule("CCCOCC"), BricsOptions::default());
        assert_eq!(lines(found.iter()), "[3*]O[3*]\n[4*]CC\n[4*]CCC\n");
    }

    #[test]
    fn the_r_group_table_has_a_column_for_each_label() {
        let inputs = ["Cc1ccnc(O)c1", "CCc1ccncc1", "CCO"].map(str::to_owned);
        let molecules: Vec<CheckedMolecule> = inputs.iter().map(|input| molecule(input)).collect();
        let table = decompose_r_groups(
            &molecule("[1*]c1ccnc([2*])c1"),
            &molecules,
            RGroupOptions::default(),
        )
        .unwrap();
        assert_eq!(
            r_group_table(&inputs, &table),
            "core  [1*]c1ccnc([2*])c1\n\n\
             molecule      R1      R2\n\
             Cc1ccnc(O)c1  [1*]C   [2*]O\n\
             CCc1ccncc1    [1*]CC  [2*H]\n\
             CCO           -       -\n"
        );
    }
}
