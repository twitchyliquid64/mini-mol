//! `mm minimise`: reads a molecule, moves its atoms to a local minimum of
//! the energy, and writes the result. The energy is that of the Universal
//! Force Field or of the Hartree–Fock method.

use std::borrow::Cow;
use std::error::Error;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::Args;
use mm_core::{Formula, Molecule};
use mm_parse::molfile::{self, Coordinates, Header};
use mm_parse::{sdf, xyz};
use mm_qm::{
    Correlation, Forces, HARTREE_IN_KCAL_PER_MOL, HartreeFockPotential, HfOptions, IncludedBasis,
    MethodChoice, Multiplicity, System, Triples,
};
use mm_sim::{Limits, Minimisation, Potential, Uff};
use mm_space::{AllAtom, Conformer, Positions, add_hydrogens};

use crate::shape::{Correlated, basis_parser, correlation, multiplicity, positive_level};
use crate::structures::{self, Entry, Format};

#[derive(Args)]
pub struct MinimiseArgs {
    /// The file to read: .mol, .sdf, .xyz, .cif or .smi. A SMILES string
    /// is also accepted in place of a file
    input: String,

    /// Write the molecule with the minimised positions to this file:
    /// .mol, .sdf or .xyz
    #[arg(short, long)]
    output: Option<PathBuf>,

    /// The title of the molecule to read, or the id of the component. The
    /// default is the first in the file
    #[arg(short, long, value_name = "ID")]
    component: Option<String>,

    /// The total charge of the molecule of an XYZ file, for the guess of
    /// its bonds
    #[arg(long, default_value_t = 0, allow_negative_numbers = true)]
    charge: i32,

    /// Minimise the Hartree–Fock energy in place of the energy of the
    /// Universal Force Field. The calculation is slow for more than about
    /// twenty atoms
    #[arg(long)]
    hartree_fock: bool,

    /// The basis set of the Hartree–Fock calculation
    #[arg(long, value_parser = basis_parser(), default_value = "sto-3g", requires = "hartree_fock")]
    basis: IncludedBasis,

    /// The spin multiplicity of the Hartree–Fock calculation: 1 for a
    /// singlet, 2 for a doublet, 3 for a triplet. The default is the lowest
    /// for the number of electrons
    #[arg(long, value_parser = multiplicity, requires = "hartree_fock")]
    multiplicity: Option<Multiplicity>,

    /// Use unrestricted Hartree–Fock also for a singlet
    #[arg(long, requires = "hartree_fock")]
    unrestricted: bool,

    /// Minimise the energy with the MP2 correlation energy. The forces
    /// are then finite differences, which need 6N + 1 calculations of the
    /// energy for N atoms at each step
    #[arg(
        long,
        value_enum,
        num_args = 0..=1,
        default_missing_value = "frozen",
        requires = "hartree_fock"
    )]
    mp2: Option<Correlated>,

    /// Minimise the CCSD energy: the coupled-cluster
    /// method with single and double excitations. `frozen` leaves out the
    /// core electrons, and `all` correlates all electrons
    #[arg(
        long,
        value_enum,
        num_args = 0..=1,
        default_missing_value = "frozen",
        requires = "hartree_fock",
        conflicts_with = "mp2"
    )]
    ccsd: Option<Correlated>,

    /// Minimise the CCSD(T) energy: CCSD and the
    /// perturbative triples correction. `frozen` leaves out the core
    /// electrons, and `all` correlates all electrons
    #[arg(
        long = "ccsd-t",
        value_enum,
        num_args = 0..=1,
        default_missing_value = "frozen",
        requires = "hartree_fock",
        conflicts_with_all = ["mp2", "ccsd"]
    )]
    ccsd_t: Option<Correlated>,

    /// The force limit, in kcal/mol/Å. The minimisation stops when the
    /// force on every atom is at or below this value
    #[arg(long, default_value_t = 0.05, value_parser = positive_level)]
    force: f64,

    /// The largest number of steps
    #[arg(long, default_value_t = 500)]
    steps: usize,
}

/// The energy that the command minimises.
#[derive(Clone, Copy)]
enum Method {
    /// The Universal Force Field.
    Uff,
    HartreeFock(Quantum),
}

/// The settings of the Hartree–Fock calculations of a minimisation.
#[derive(Clone, Copy)]
struct Quantum {
    basis: IncludedBasis,
    /// The spin multiplicity, or `None` for the lowest.
    multiplicity: Option<Multiplicity>,
    /// How the calculation selects the method from the multiplicity.
    method: MethodChoice,
    /// The correlation method.
    correlation: Correlation,
}

/// The energy and the largest force on an atom at one set of positions.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Point {
    /// The energy, in kcal/mol.
    energy: f64,
    /// The largest force on an atom, in kcal/mol/Å.
    force: f64,
}

/// The result of a minimisation.
#[derive(Debug, Clone, PartialEq)]
struct Outcome {
    before: Point,
    after: Point,
    /// The number of steps taken.
    steps: usize,
    positions: Positions,
}

/// The result of the command for one molecule.
struct Minimised {
    /// The text report.
    report: String,
    /// The molecule with every hydrogen as an atom.
    molecule: Molecule,
    positions: Positions,
    /// `true` if the largest force is at or below the force limit.
    converged: bool,
}

pub fn run(args: MinimiseArgs) -> ExitCode {
    match minimise(&args) {
        Ok((report, converged)) => {
            print!("{report}");
            match converged {
                true => ExitCode::SUCCESS,
                false => ExitCode::FAILURE,
            }
        }
        Err(message) => {
            eprintln!("error: {message}");
            ExitCode::FAILURE
        }
    }
}

/// Returns the message of `error` and of each of its sources, with a colon
/// between them.
fn chain(error: &dyn Error) -> String {
    std::iter::successors(Some(error), |&e| e.source())
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(": ")
}

/// Reads the molecule of `args`, minimises its energy and writes the
/// output file. Returns the report, and `true` if the minimisation
/// converged.
///
/// # Errors
///
/// Returns a message if the input cannot be read, the output cannot be
/// written, or a calculation fails.
fn minimise(args: &MinimiseArgs) -> Result<(String, bool), String> {
    // Check the format of the output before the calculation, which can
    // take a long time.
    let format = args.output.as_deref().map(output_format).transpose()?;
    let (entries, problems) = structures::read_input(&args.input, args.charge)?;
    let wanted = |entry: &&Entry| {
        args.component
            .as_ref()
            .is_none_or(|id| entry.title.eq_ignore_ascii_case(id))
    };
    let Some(entry) = entries.iter().find(wanted) else {
        let reason = problems.first().map_or("no such molecule", String::as_str);
        return Err(format!("{}: {reason}", args.input));
    };
    let method = match args.hartree_fock {
        false => Method::Uff,
        true => Method::HartreeFock(Quantum {
            basis: args.basis,
            multiplicity: args.multiplicity,
            method: match args.unrestricted {
                true => MethodChoice::Unrestricted,
                false => MethodChoice::Automatic,
            },
            correlation: correlation(args.mp2, args.ccsd, args.ccsd_t),
        }),
    };
    let limits = Limits {
        force: args.force,
        steps: args.steps,
    };
    let found = minimised(entry, method, limits)?;
    let mut report = found.report;
    if let (Some(path), Some(format)) = (&args.output, format) {
        let conformer = Conformer::new(&found.molecule, &found.positions)
            .map_err(|e| format!("the minimisation changed the stereochemistry: {e}"))?;
        let text = written(conformer, entry, format)?;
        std::fs::write(path, text).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
        report += &format!("written to {}\n", path.display());
    }
    Ok((report, found.converged))
}

/// Returns the format of the output file `path`.
///
/// # Errors
///
/// Returns a message if the format has no 3D coordinates or cannot be
/// written.
fn output_format(path: &Path) -> Result<Format, String> {
    match Format::of(path)? {
        format @ (Format::Molfile | Format::Sdf | Format::Xyz) => Ok(format),
        Format::Smiles | Format::Cif => Err(format!(
            "{}: the output has 3D coordinates, so it must be .mol, .sdf or .xyz",
            path.display()
        )),
    }
}

/// Returns the text of `conformer` in `format`, with the title and the
/// data fields of `entry`.
///
/// # Errors
///
/// Returns a message if the molecule is too large for a Molfile.
fn written(conformer: Conformer<'_>, entry: &Entry, format: Format) -> Result<String, String> {
    let header = Header {
        title: &entry.title,
        comment: "",
    };
    match format {
        Format::Xyz => Ok(xyz::write(conformer, &entry.title)),
        Format::Molfile => molfile::write_space(conformer, header).map_err(|e| e.to_string()),
        Format::Sdf => molfile::write_space(conformer, header)
            .map(|text| sdf::write([(text.as_str(), entry.data.as_slice())]))
            .map_err(|e| e.to_string()),
        Format::Smiles | Format::Cif => unreachable!("checked before the input is read"),
    }
}

/// Minimises the energy of `method` for the molecule of `entry`.
///
/// The start is the 3D coordinates of the entry. If the entry has none,
/// the start is the 3D positions that `mm convert --3d` makes. If the
/// molecule has implicit hydrogens, the function adds them as atoms.
///
/// # Errors
///
/// Returns a message if the molecule cannot have 3D positions with every
/// hydrogen, if the method cannot calculate the molecule, or if a
/// calculation fails.
fn minimised(entry: &Entry, method: Method, limits: Limits) -> Result<Minimised, String> {
    let mut report = match entry.title.as_str() {
        "" => "(no title)\n".to_owned(),
        title => format!("{title}\n"),
    };
    let (molecule, start): (Cow<'_, Molecule>, Cow<'_, Positions>) = match &entry.coordinates {
        Coordinates::Space(positions) => {
            let conformer =
                Conformer::new(&entry.molecule, positions).map_err(|e| e.to_string())?;
            match AllAtom::new(conformer) {
                Ok(_) => (Cow::Borrowed(&entry.molecule), Cow::Borrowed(positions)),
                Err(_) => {
                    let (molecule, positions) = add_hydrogens(conformer)
                        .map_err(|e| e.to_string())?
                        .into_parts();
                    report += &format!(
                        "hydrogens {} given places\n",
                        molecule.len() - entry.molecule.len()
                    );
                    (Cow::Owned(molecule), Cow::Owned(positions))
                }
            }
        }
        Coordinates::Flat(_) | Coordinates::None => {
            let (molecule, positions) = structures::relaxed(&entry.molecule)?;
            report += "start     made with UFF, because the input has no 3D coordinates\n";
            (Cow::Owned(molecule), Cow::Owned(positions))
        }
    };
    let conformer = Conformer::new(&molecule, &start).map_err(|e| e.to_string())?;
    let all_atom = AllAtom::new(conformer).map_err(|e| e.to_string())?;
    let count = molecule.len();
    report.insert_str(
        report.find('\n').map_or(0, |end| end + 1),
        &format!(
            "{}, {count} atom{}\n",
            Formula::of(&molecule),
            if count == 1 { "" } else { "s" }
        ),
    );

    let outcome = match method {
        Method::Uff => {
            report += "method    UFF\n";
            let uff = Uff::assign(all_atom).map_err(|e| format!("no energy by UFF: {e}"))?;
            descend(uff, &start, limits)?
        }
        Method::HartreeFock(quantum) => {
            let options = HfOptions {
                basis: quantum.basis.into(),
                method: quantum.method,
                correlation: quantum.correlation,
                ..HfOptions::default()
            };
            let system = System::new(all_atom)
                .and_then(|system| match quantum.multiplicity {
                    Some(multiplicity) => system.with_multiplicity(multiplicity),
                    None => Ok(system),
                })
                .map_err(|e| chain(&e))?;
            let potential = HartreeFockPotential::new(system, &options).map_err(|e| chain(&e))?;
            report += &format!(
                "method    Hartree–Fock in the {} basis{}, with the forces from {}\n",
                quantum.basis.basis_set().name(),
                match quantum.correlation {
                    Correlation::None => "",
                    Correlation::Mp2(_) => " with MP2",
                    Correlation::CoupledCluster(options) => match options.triples {
                        Triples::None => " with CCSD",
                        Triples::Perturbative => " with CCSD(T)",
                    },
                },
                match potential.forces() {
                    Forces::Analytic => "the analytic gradient",
                    Forces::FiniteDifference => "finite differences",
                }
            );
            descend(potential, &start, limits)?
        }
    };

    // The energy of Hartree–Fock is a large number, so show it in hartree,
    // as `mm shape` does.
    let energy = |point: Point| match method {
        Method::Uff => format!("{:.2} kcal/mol", point.energy),
        Method::HartreeFock(_) => format!("{:.6} hartree", point.energy / HARTREE_IN_KCAL_PER_MOL),
    };
    let Outcome {
        before,
        after,
        steps,
        positions,
    } = outcome;
    let converged = after.energy.is_finite() && after.force <= limits.force;
    report += &format!(
        "before    energy {}, largest force {:.2} kcal/mol/Å\n",
        energy(before),
        before.force
    );
    report += &format!(
        "after     energy {}, largest force {:.2} kcal/mol/Å, after {steps} step{}\n",
        energy(after),
        after.force,
        if steps == 1 { "" } else { "s" }
    );
    let moved = start
        .as_slice()
        .iter()
        .zip(positions.as_slice())
        .map(|(&from, &to)| (to - from).length())
        .fold(0.0, f64::max);
    report += &format!(
        "change    {:.2} kcal/mol; the atom that moved most moved {moved:.3} Å\n",
        after.energy - before.energy
    );
    if !converged {
        report += &format!(
            "stopped   before the largest force reached the limit of {} kcal/mol/Å\n",
            limits.force
        );
    }
    Ok(Minimised {
        report,
        molecule: molecule.into_owned(),
        positions,
        converged,
    })
}

/// Minimises the energy of `potential` from the positions `start` with the
/// FIRE method. Stops when the largest force is at or below
/// `limits.force`, after `limits.steps` steps, or when the energy is not
/// finite.
///
/// # Errors
///
/// Returns a message if a calculation of the potential fails or a final
/// coordinate is not finite.
fn descend<P: Potential>(
    potential: P,
    start: &Positions,
    limits: Limits,
) -> Result<Outcome, String> {
    let mut run = Minimisation::new(potential, start)
        .map_err(|e| format!("the calculation at the start failed: {}", chain(&e)))?;
    let point = |run: &Minimisation<P>| Point {
        energy: run.energy(),
        force: run.force(),
    };
    let before = point(&run);
    while run.energy().is_finite() && run.force() > limits.force && run.steps() < limits.steps {
        run.step()
            .map_err(|e| format!("step {} failed: {}", run.steps() + 1, chain(&e)))?;
    }
    Ok(Outcome {
        before,
        after: point(&run),
        steps: run.steps(),
        positions: run.positions().map_err(|e| e.to_string())?,
    })
}

#[cfg(test)]
mod tests {
    use mm_qm::Core;

    use super::*;

    const LIMITS: Limits = Limits {
        force: 0.05,
        steps: 500,
    };

    const STO_3G: Method = Method::HartreeFock(Quantum {
        basis: IncludedBasis::Sto3g,
        multiplicity: None,
        method: MethodChoice::Automatic,
        correlation: Correlation::None,
    });

    fn entry(smiles: &str) -> Entry {
        let (mut entries, problems) = structures::read(smiles, Format::Smiles, 0).unwrap();
        assert!(problems.is_empty(), "{problems:?}");
        entries.remove(0)
    }

    fn args(input: &str, output: Option<PathBuf>, hartree_fock: bool) -> MinimiseArgs {
        MinimiseArgs {
            input: input.to_owned(),
            output,
            component: None,
            charge: 0,
            hartree_fock,
            basis: IncludedBasis::Sto3g,
            multiplicity: None,
            unrestricted: false,
            mp2: None,
            ccsd: None,
            ccsd_t: None,
            force: 0.05,
            steps: 500,
        }
    }

    /// Returns the distance between two atoms of a result, in ångströms.
    /// `a` and `b` are the indices of the atoms.
    fn distance(found: &Minimised, a: usize, b: usize) -> f64 {
        let points = found.positions.as_slice();
        (points[a] - points[b]).length()
    }

    #[test]
    fn uff_minimises_a_molecule_from_smiles() {
        let found = minimised(&entry("CCO ethanol"), Method::Uff, LIMITS).unwrap();
        assert!(found.converged, "{}", found.report);
        assert!(
            found.report.starts_with(
                "ethanol\nC2H6O, 9 atoms\n\
                 start     made with UFF, because the input has no 3D coordinates\n\
                 method    UFF\n\
                 before    energy "
            ),
            "{}",
            found.report
        );
        assert!(!found.report.contains("stopped"), "{}", found.report);
    }

    #[test]
    fn hartree_fock_gives_water_its_bond_length_in_sto_3g() {
        let found = minimised(&entry("O water"), STO_3G, LIMITS).unwrap();
        assert!(found.converged, "{}", found.report);
        assert!(
            found.report.contains(
                "method    Hartree–Fock in the STO-3G basis, with the forces from the analytic \
                 gradient\n"
            ),
            "{}",
            found.report
        );
        // The O–H bond of water at the minimum of Hartree–Fock in STO-3G
        // is 0.989 Å long, and the energy is −74.965901 hartree.
        assert!((distance(&found, 0, 1) - 0.989).abs() < 0.002);
        assert!((distance(&found, 0, 2) - 0.989).abs() < 0.002);
        assert!(
            found.report.contains("after     energy -74.9659"),
            "{}",
            found.report
        );
    }

    #[test]
    fn mp2_uses_finite_differences() {
        let method = Method::HartreeFock(Quantum {
            basis: IncludedBasis::Sto3g,
            multiplicity: None,
            method: MethodChoice::Automatic,
            correlation: Correlation::Mp2(Core::Frozen),
        });
        let found = minimised(&entry("[H][H]"), method, LIMITS).unwrap();
        assert!(found.converged, "{}", found.report);
        assert!(
            found.report.contains(
                "method    Hartree–Fock in the STO-3G basis with MP2, with the forces from \
                 finite differences\n"
            ),
            "{}",
            found.report
        );
        // MP2 makes the bond of H₂ longer than Hartree–Fock does (0.712 Å).
        assert!(distance(&found, 0, 1) > 0.72, "{}", found.report);
    }

    #[test]
    fn the_coupled_cluster_method_uses_finite_differences() {
        let method = Method::HartreeFock(Quantum {
            basis: IncludedBasis::Sto3g,
            multiplicity: None,
            method: MethodChoice::Automatic,
            correlation: correlation(None, None, Some(Correlated::Frozen)),
        });
        let found = minimised(&entry("[H][H]"), method, LIMITS).unwrap();
        assert!(found.converged, "{}", found.report);
        assert!(
            found.report.contains(
                "method    Hartree–Fock in the STO-3G basis with CCSD(T), with the forces from \
                 finite differences\n"
            ),
            "{}",
            found.report
        );
        // CCSD is exact for two electrons in the basis set. It makes the
        // bond of H₂ longer than MP2 does.
        assert!(distance(&found, 0, 1) > 0.73, "{}", found.report);
    }

    #[test]
    fn a_step_limit_stops_the_minimisation_with_a_note() {
        let limits = Limits {
            force: 0.05,
            steps: 2,
        };
        let found = minimised(&entry("O"), STO_3G, limits).unwrap();
        assert!(!found.converged);
        assert!(
            found.report.contains(", after 2 steps\n"),
            "{}",
            found.report
        );
        assert!(
            found.report.ends_with(
                "stopped   before the largest force reached the limit of 0.05 kcal/mol/Å\n"
            ),
            "{}",
            found.report
        );
    }

    #[test]
    fn the_result_goes_to_a_file_with_every_hydrogen() {
        let directory = std::env::temp_dir().join(format!("mm-minimise-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let file = directory.join("water.xyz");
        let (report, converged) = minimise(&args("O water", Some(file.clone()), true)).unwrap();
        assert!(converged, "{report}");
        assert!(report.ends_with(&format!("written to {}\n", file.display())));
        let text = std::fs::read_to_string(&file).unwrap();
        assert!(text.starts_with("3\nwater\n"), "{text}");

        // The file is the start of a second minimisation, which has
        // nothing to do.
        let (report, converged) = minimise(&args(file.to_str().unwrap(), None, true)).unwrap();
        std::fs::remove_dir_all(&directory).unwrap();
        assert!(converged, "{report}");
        assert!(report.contains(", after 0 steps\n"), "{report}");
    }

    #[test]
    fn the_output_must_have_3d_coordinates() {
        let error = minimise(&args("O", Some(PathBuf::from("water.smi")), false)).unwrap_err();
        assert!(
            error.ends_with("so it must be .mol, .sdf or .xyz"),
            "{error}"
        );
    }

    #[test]
    fn an_input_that_cannot_be_read_is_an_error() {
        let error = minimise(&args("no-such-file.xyz", None, false)).unwrap_err();
        assert!(error.starts_with("cannot read no-such-file.xyz"), "{error}");
    }
}
