//! `mm shape`: reads a molecule with 3D coordinates (a component of the
//! PDB Chemical Component Dictionary, a Molfile, an SDF record or an XYZ
//! frame), reports properties of its 3D structure, and draws it.

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::builder::{PossibleValue, PossibleValuesParser, TypedValueParser};
use clap::{Args, ValueEnum};
use mm_core::{AtomId, AtomMap, Formula, UnknownHydrogens};
use mm_draw::{ModelStyle, Paint, Rgb};
use mm_parse::ccd::{self, CoordinateSet};
use mm_parse::molfile;
use mm_qm::{
    Calculated, CalculationError, CcOptions, Core, Correlation, E_ANGSTROM_IN_DEBYE, HfOptions,
    IncludedBasis, Method, MethodChoice, Multiplicity, Spin, System, Triples, calculate,
    write_cube,
};
use mm_sim::{PointCharges, Uff};
use mm_space::{
    AllAtom, CLASH_TOLERANCE, Conformer, Lattice, Vec3, Volume, WATER, add_hydrogens, clashes,
    isosurface, surface,
};

use crate::structures::{self, Format};

/// The colour scheme for the atoms of a drawing.
#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum Colour {
    /// Colour each atom by its element
    Element,
    /// Colour each atom by its partial charge: red for negative, blue for
    /// positive
    Charge,
}

/// The electrons that a correlation method correlates.
#[derive(Clone, Copy, PartialEq, Eq, Debug, ValueEnum)]
pub(crate) enum Correlated {
    /// All electrons except the core electrons of each atom
    Frozen,
    /// All electrons
    All,
}

impl From<Correlated> for Core {
    fn from(correlated: Correlated) -> Core {
        match correlated {
            Correlated::Frozen => Core::Frozen,
            Correlated::All => Core::All,
        }
    }
}

/// Returns the correlation method that the values of `--mp2`, `--ccsd` and
/// `--ccsd-t` select. The parser accepts at most one of the three.
pub(crate) fn correlation(
    mp2: Option<Correlated>,
    ccsd: Option<Correlated>,
    ccsd_t: Option<Correlated>,
) -> Correlation {
    let cluster = |core: Correlated, triples| {
        Correlation::CoupledCluster(CcOptions {
            core: core.into(),
            triples,
            ..CcOptions::default()
        })
    };
    mp2.map(|core| Correlation::Mp2(core.into()))
        .or(ccsd.map(|core| cluster(core, Triples::None)))
        .or(ccsd_t.map(|core| cluster(core, Triples::Perturbative)))
        .unwrap_or(Correlation::None)
}

/// Returns the number of frozen core orbitals in words.
fn frozen_core(frozen: usize) -> String {
    match frozen {
        0 => "all electrons".to_owned(),
        1 => "1 core orbital frozen".to_owned(),
        n => format!("{n} core orbitals frozen"),
    }
}

/// Returns the parser of the `--basis` argument. The value is the
/// [`key`](IncludedBasis::key) of a basis set.
pub(crate) fn basis_parser() -> impl TypedValueParser<Value = IncludedBasis> {
    PossibleValuesParser::new(
        IncludedBasis::ALL.map(|basis| PossibleValue::new(basis.key()).help(basis_help(basis))),
    )
    .map(|key| IncludedBasis::from_key(&key).expect("the parser accepts only the keys"))
}

/// Returns the help text of a basis set for the `--basis` argument.
fn basis_help(basis: IncludedBasis) -> &'static str {
    match basis {
        IncludedBasis::Sto3g => "The smallest basis set. Its calculation is the fastest",
        IncludedBasis::Pople631g => {
            "Two functions for each valence orbital. The calculation is about four times \
             slower than with sto-3g"
        }
        IncludedBasis::Pople631gStar => {
            "6-31g with d functions on each atom except hydrogen and helium. The calculation \
             is about thirty times slower than with sto-3g"
        }
        IncludedBasis::CcPvdz => {
            "Two functions for each valence orbital, with spherical d functions, and p \
             functions on hydrogen"
        }
        IncludedBasis::Def2Tzvp => {
            "Three functions for each valence orbital, with spherical d and f functions"
        }
        IncludedBasis::CcPvtz => {
            "Three functions for each valence orbital, with spherical d and f functions, and d \
             functions on hydrogen. This basis set is the largest, and its calculation is the \
             slowest"
        }
    }
}

/// The settings of the Hartree–Fock calculation of a report.
#[derive(Clone, Copy)]
struct Quantum<'a> {
    basis: IncludedBasis,
    /// The spin multiplicity, or `None` for the lowest.
    multiplicity: Option<Multiplicity>,
    /// How the calculation selects the method from the multiplicity.
    method: MethodChoice,
    /// The correlation method.
    correlation: Correlation,
    /// The cube file for the electron density.
    density: Option<&'a Path>,
    /// The surface of constant electron density.
    surface: Option<Surface<'a>>,
}

/// A surface of constant electron density, for a file in the OBJ format.
#[derive(Clone, Copy)]
struct Surface<'a> {
    /// The OBJ file.
    path: &'a Path,
    /// The electron density on the surface, in electrons per cubic bohr.
    level: f64,
}

/// Returns the spin multiplicity from the text of an argument.
///
/// # Errors
///
/// Returns a message if the text is not a positive integer.
pub(crate) fn multiplicity(text: &str) -> Result<Multiplicity, String> {
    text.parse::<u32>()
        .ok()
        .and_then(Multiplicity::new)
        .ok_or_else(|| format!("{text} is not a positive integer"))
}

/// Returns the level of a surface from the text of an argument.
///
/// # Errors
///
/// Returns a message if the text is not a positive finite number.
pub(crate) fn positive_level(text: &str) -> Result<f64, String> {
    text.parse::<f64>()
        .map_err(|e| e.to_string())
        .and_then(|level| match level.is_finite() && level > 0.0 {
            true => Ok(level),
            false => Err(format!("{level} is not a positive number")),
        })
}

/// The distance from the atoms to the faces of the lattice of a cube file,
/// in ångströms. The electron density at this distance is negligible.
const CUBE_MARGIN: f64 = 3.0;
/// The distance between the points of the lattice of a cube file, in
/// ångströms.
const CUBE_SPACING: f64 = 0.2;

#[derive(Args)]
pub struct ShapeArgs {
    /// A file with 3D coordinates: a CIF file of components of the
    /// Chemical Component Dictionary (`ATP.cif`), a Molfile (.mol), an SDF
    /// file (.sdf) or an XYZ file (.xyz)
    file: PathBuf,

    /// The id of the component to read, or the title of the SDF record.
    /// The default is the first in the file
    #[arg(short, long, value_name = "ID")]
    component: Option<String>,

    /// Use the model coordinates of the component (from an experimental
    /// structure) instead of the ideal coordinates
    #[arg(long)]
    model: bool,

    /// The total charge of the molecule of an XYZ file, for the guess of
    /// its bonds
    #[arg(long, default_value_t = 0, allow_negative_numbers = true)]
    charge: i32,

    /// Also calculate the energy and the charges with the Hartree–Fock
    /// method. The calculation is slow for more than about thirty atoms
    #[arg(long)]
    hartree_fock: bool,

    /// The basis set of the Hartree–Fock calculation
    #[arg(long, value_parser = basis_parser(), default_value = "sto-3g", requires = "hartree_fock")]
    basis: IncludedBasis,

    /// The spin multiplicity of the Hartree–Fock calculation: 1 for a
    /// singlet, 2 for a doublet, 3 for a triplet. The default is the lowest
    /// for the number of electrons. Every multiplicity other than a singlet
    /// uses unrestricted Hartree–Fock
    #[arg(long, value_parser = multiplicity, requires = "hartree_fock")]
    multiplicity: Option<Multiplicity>,

    /// Use unrestricted Hartree–Fock also for a singlet. Use it for a
    /// stretched bond that breaks into two radicals
    #[arg(long, requires = "hartree_fock")]
    unrestricted: bool,

    /// Also calculate the MP2 correlation energy. `frozen` leaves out the
    /// core electrons, and `all` correlates all electrons
    #[arg(
        long,
        value_enum,
        num_args = 0..=1,
        default_missing_value = "frozen",
        requires = "hartree_fock"
    )]
    mp2: Option<Correlated>,

    /// Also calculate the CCSD correlation energy: the coupled-cluster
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

    /// Also calculate the CCSD(T) correlation energy: CCSD and the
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

    /// Write the electron density of the Hartree–Fock calculation to this
    /// file, in the cube format
    #[arg(long, value_name = "FILE", requires = "hartree_fock")]
    density: Option<PathBuf>,

    /// Write the surface where the electron density of the Hartree–Fock
    /// calculation has the value of --level to this file, in the
    /// Wavefront OBJ format
    #[arg(long, value_name = "FILE", requires = "hartree_fock")]
    surface: Option<PathBuf>,

    /// The electron density on the surface of --surface, in electrons per
    /// cubic bohr. 0.002 gives a surface near the van der Waals surface
    #[arg(long, default_value_t = 0.002, value_parser = positive_level, requires = "surface")]
    level: f64,

    /// Write a ball-and-stick drawing of the molecule to this file, in SVG
    #[arg(short, long)]
    output: Option<PathBuf>,

    /// The colour scheme for the atoms of the drawing
    #[arg(long, value_enum, default_value = "element")]
    colour: Colour,

    /// Omit hydrogens from the drawing
    #[arg(long)]
    no_hydrogens: bool,
}

pub fn run(args: ShapeArgs) -> ExitCode {
    match shape(&args) {
        Ok(text) => {
            print!("{text}");
            ExitCode::SUCCESS
        }
        Err(message) => {
            eprintln!("error: {message}");
            ExitCode::FAILURE
        }
    }
}

fn shape(args: &ShapeArgs) -> Result<String, String> {
    let file = args.file.display();
    let text =
        std::fs::read_to_string(&args.file).map_err(|e| format!("cannot read {file}: {e}"))?;
    let format = Format::of(&args.file)?;
    let wanted = |title: &str| {
        args.component
            .as_ref()
            .is_none_or(|id| title.eq_ignore_ascii_case(id))
    };
    let mut out = String::new();
    // The CCD gives two sets of coordinates, so read it directly.
    let (header, conformer, names) = if format == Format::Cif {
        let components = ccd::parse(&text).map_err(|e| format!("{file}: {e}"))?;
        let component = components
            .into_iter()
            .find(|component| wanted(component.id()))
            .ok_or_else(|| format!("{file}: no such component"))?;
        let coordinates = match args.model {
            true => CoordinateSet::Model,
            false => CoordinateSet::Ideal,
        };
        let positions = component
            .positions(coordinates)
            .cloned()
            .ok_or_else(|| format!("{}: no such coordinates", component.id()))?;
        let header = format!(
            "{}  {}",
            component.id(),
            component.name().unwrap_or("(no name)")
        );
        let names: Vec<String> = component
            .molecule()
            .atoms()
            .map(|atom| component.atom_name(atom.id()).to_owned())
            .collect();
        (header, (component.into_molecule(), positions), names)
    } else {
        let (entries, problems) =
            structures::read(&text, format, args.charge).map_err(|e| format!("{file}: {e}"))?;
        let Some(entry) = entries.into_iter().find(|entry| wanted(&entry.title)) else {
            let reason = problems.first().map_or("no such molecule", String::as_str);
            return Err(format!("{file}: {reason}"));
        };
        let names = entry
            .molecule
            .atoms()
            .map(|atom| entry.atom_name(atom.id()))
            .collect();
        let molfile::Coordinates::Space(positions) = entry.coordinates else {
            return Err(format!("{file}: the molecule has no 3D coordinates"));
        };
        let header = match entry.title.as_str() {
            "" => "(no title)".to_owned(),
            title => title.to_owned(),
        };
        (header, (entry.molecule, positions), names)
    };
    let (molecule, positions) = &conformer;
    let conformer = Conformer::new(molecule, positions).map_err(|e| format!("{file}: {e}"))?;
    let name = |id: AtomId| names[id.index()].clone();

    let quantum = args.hartree_fock.then_some(Quantum {
        basis: args.basis,
        multiplicity: args.multiplicity,
        method: match args.unrestricted {
            true => MethodChoice::Unrestricted,
            false => MethodChoice::Automatic,
        },
        correlation: correlation(args.mp2, args.ccsd, args.ccsd_t),
        density: args.density.as_deref(),
        surface: args.surface.as_deref().map(|path| Surface {
            path,
            level: args.level,
        }),
    });
    out += &describe(&header, conformer, &name, quantum)?;
    if let Some(path) = &args.output {
        let image =
            draw(conformer, args.colour, !args.no_hydrogens).map_err(|e| format!("{file}: {e}"))?;
        std::fs::write(path, image).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
        out += &format!("drawn to {}\n", path.display());
    }
    Ok(out)
}

/// Returns an SVG drawing of the molecule, with its principal axes aligned
/// to the coordinate axes.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the atoms are coloured by charge and the
/// hydrogen count of an atom is unknown.
fn draw(
    conformer: Conformer<'_>,
    colour: Colour,
    hydrogens: bool,
) -> Result<String, UnknownHydrogens> {
    let molecule = conformer.molecule();
    let facing = conformer
        .moved(&conformer.broadside())
        .expect("a turn about the middle moves nothing far");
    let paint = match colour {
        Colour::Element => Paint::Element,
        Colour::Charge => {
            let charges = mm_algo::partial_charges(molecule.as_checked()?);
            Paint::Each(
                charges
                    .values()
                    .iter()
                    .map(|&q| Rgb::of_charge(q, 0.5))
                    .collect(),
            )
        }
    };
    let style = ModelStyle {
        hydrogens,
        paint,
        ..ModelStyle::default()
    };
    Ok(mm_draw::model_with(facing.conformer(), &style))
}

/// Returns the text report for the molecule with the coordinates of
/// `conformer`. `header` is the first line, and `atom_name` names each
/// atom of the molecule. If `quantum` is given, the report includes a
/// Hartree–Fock calculation.
///
/// # Errors
///
/// Returns a message if the cube file or the surface file of `quantum`
/// cannot be written.
fn describe(
    header: &str,
    conformer: Conformer<'_>,
    atom_name: &dyn Fn(AtomId) -> String,
    quantum: Option<Quantum<'_>>,
) -> Result<String, String> {
    let molecule = conformer.molecule();
    let mut out = String::new();
    out += &format!("{header}\n");
    out += &format!(
        "{}, {} atom{}\n",
        Formula::of(molecule),
        molecule.len(),
        if molecule.len() == 1 { "" } else { "s" }
    );

    // Report the size of the molecule along each axis, the largest first.
    if let Ok(facing) = conformer.moved(&conformer.broadside())
        && let Some((low, high)) = facing.bounds()
    {
        let mut size: [f64; 3] = (high - low).into();
        size.sort_by(|a, b| b.total_cmp(a));
        out += &format!(
            "size      {:.1} × {:.1} × {:.1} Å between the atoms furthest apart each way\n",
            size[0], size[1], size[2]
        );
    }
    let open: f64 = surface(conformer, WATER, 200)
        .iter()
        .map(|dot| dot.area)
        .sum();
    out += &format!("surface   {open:.0} Å² that water can reach\n");
    let found = clashes(conformer, CLASH_TOLERANCE);
    match found.first() {
        None => out.push_str("clashes   none\n"),
        Some(worst) => {
            let (a, b) = worst.atoms;
            out += &format!(
                "clashes   {}, the worst {} and {} {:.2} Å apart\n",
                found.len(),
                atom_name(a),
                atom_name(b),
                worst.distance
            );
        }
    }

    // The energy needs every hydrogen as an atom. Most components have
    // them. For the others, add the hydrogens if possible.
    let with_hydrogens;
    let all_atom = match AllAtom::new(conformer) {
        Ok(all_atom) => all_atom,
        Err(_) => match add_hydrogens(conformer) {
            Ok(added) => {
                with_hydrogens = added;
                out += &format!(
                    "hydrogens {} given places\n",
                    with_hydrogens.molecule().len() - molecule.len()
                );
                with_hydrogens.all_atom()
            }
            Err(_) => {
                out.push_str("energy    none: not every atom's hydrogens are known\n");
                return Ok(out);
            }
        },
    };
    // Returns the name of an atom in the component, or "an added H".
    let name = |id: AtomId| match id.index() < molecule.len() {
        true => atom_name(id),
        false => "an added H".to_owned(),
    };
    let extremes = |charges: &AtomMap<f64>| -> Option<String> {
        // The charges of symmetry-equivalent atoms can differ in the last
        // bit, and the difference depends on the machine. So compare the
        // charges as shown, rounded to 0.01, and name the first atom of
        // those that tie.
        let shown = |charge: &f64| (charge * 100.0).round();
        let (low, lowest) = charges
            .iter()
            .min_by(|a, b| shown(a.1).total_cmp(&shown(b.1)))?;
        let (high, highest) = charges
            .iter()
            .min_by(|a, b| shown(b.1).total_cmp(&shown(a.1)))?;
        Some(match low == high {
            true => format!("{lowest:+.2} on {}", name(low)),
            false => format!(
                "from {lowest:+.2} on {} to {highest:+.2} on {}",
                name(low),
                name(high)
            ),
        })
    };

    match Uff::assign(all_atom) {
        Ok(mut uff) => {
            let terms = uff.terms(all_atom.as_slice());
            out += &format!(
                "energy    {:.1} kcal/mol by UFF: bonds {:.1}, angles {:.1}, torsions {:.1}, \
                 inversions {:.1}, van der Waals {:.1}\n",
                terms.total(),
                terms.bonds,
                terms.angles,
                terms.torsions,
                terms.inversions,
                terms.van_der_waals
            );
        }
        Err(e) => {
            out += &format!("energy    none by UFF: {e}\n");
        }
    }
    // The dipole of an ion depends on its origin, so state the origin.
    // Both methods use the centre of the atoms.
    let net: i32 = all_atom
        .molecule()
        .atoms()
        .map(|atom| i32::from(atom.charge))
        .sum();
    let dipole = |dipole: Vec3| match net {
        0 => format!("dipole {:.2} D", dipole.length() * E_ANGSTROM_IN_DEBYE),
        _ => format!(
            "charge {net:+}, and dipole {:.2} D about its middle",
            dipole.length() * E_ANGSTROM_IN_DEBYE
        ),
    };
    let charges = PointCharges::gasteiger(all_atom);
    out += &format!(
        "charges   {}, by Gasteiger's method; {}\n",
        extremes(charges.charges()).unwrap_or_else(|| "none".to_owned()),
        dipole(charges.dipole())
    );

    if let Some(quantum) = quantum {
        let basis = quantum.basis.basis_set();
        out += &format!("Hartree–Fock in the {} basis\n", basis.name());
        let options = HfOptions {
            basis: quantum.basis.into(),
            method: quantum.method,
            correlation: quantum.correlation,
            ..HfOptions::default()
        };
        let found = System::new(all_atom)
            .and_then(|system| match quantum.multiplicity {
                Some(multiplicity) => system.with_multiplicity(multiplicity),
                None => Ok(system),
            })
            .map_err(CalculationError::from)
            .and_then(|system| calculate(system, &options));
        // A result that did not converge is reported, with a note.
        let (found, settled) = match found {
            Err(CalculationError::NotConverged(last)) => (Ok(*last), ", and not yet settled"),
            found => (found, ""),
        };
        match found {
            Err(e) => {
                out += &format!("  none: {e}\n");
            }
            Ok(calculated) => {
                let total = calculated.energy();
                let Calculated {
                    hartree_fock: found,
                    correlation,
                } = calculated;
                out += &format!(
                    "  energy    {:.6} hartree after {} rounds{settled}\n",
                    found.energy, found.rounds
                );
                if let Some(mp2) = correlation.mp2() {
                    out += &format!(
                        "  MP2       {:.6} hartree, {}; correlation {:.6}: {:.6} from the same spin and {:.6} from opposite spins\n",
                        total,
                        frozen_core(mp2.frozen),
                        mp2.correlation,
                        mp2.same_spin,
                        mp2.opposite_spin
                    );
                }
                if let Some(cluster) = correlation.coupled_cluster() {
                    let (name, triples) = match cluster.triples {
                        Some(triples) => ("CCSD(T)", format!(", triples {triples:.6}")),
                        None => ("CCSD   ", String::new()),
                    };
                    out += &format!(
                        "  {name}   {:.6} hartree, {}; correlation {:.6}: MP2 {:.6}, CCSD {:.6}{triples}; {} rounds, T1 diagnostic {:.4}\n",
                        total,
                        frozen_core(cluster.frozen),
                        cluster.correlation(),
                        cluster.mp2,
                        cluster.ccsd,
                        cluster.rounds,
                        cluster.t1_diagnostic
                    );
                }
                let (alpha, beta) = (found.orbitals(Spin::Alpha), found.orbitals(Spin::Beta));
                if found.method() == Method::Unrestricted {
                    out += &format!(
                        "  spin      {} by unrestricted Hartree–Fock, ⟨S²⟩ {:.3}; spin population {}\n",
                        found.system().multiplicity(),
                        found.spin_squared(),
                        extremes(&found.mulliken_spins()).unwrap_or_else(|| "none".to_owned()),
                    );
                    out += &format!(
                        "  orbitals  {} alpha and {} beta of {} filled",
                        alpha.occupied,
                        beta.occupied,
                        alpha.energies.len()
                    );
                } else {
                    out += &format!(
                        "  orbitals  {} of {} filled",
                        alpha.occupied,
                        alpha.energies.len()
                    );
                }
                if let (Some(homo), Some(lumo)) = (found.homo(), found.lumo()) {
                    out += &format!(
                        "; the highest filled at {homo:+.3} hartree and the lowest empty at {lumo:+.3}"
                    );
                }
                out.push('\n');
                out += &format!(
                    "  charges   {}, as Mulliken shares them; {}\n",
                    extremes(&found.mulliken_charges()).unwrap_or_else(|| "none".to_owned()),
                    dipole(found.dipole())
                );
                if quantum.density.is_none() && quantum.surface.is_none() {
                    return Ok(out);
                }
                let atoms = all_atom.as_slice().iter().copied();
                let lattice = Lattice::around(atoms, CUBE_MARGIN, CUBE_SPACING)
                    .map_err(|e| format!("cannot make the lattice for the density: {e}"))?;
                let density = Volume::of(lattice, |point| found.density_at(point));
                let [x, y, z] = lattice.counts();
                if let Some(path) = quantum.density {
                    let title = format!(
                        "{header}: electron density by Hartree-Fock in the {} basis",
                        basis.name()
                    );
                    let mut values = density.values().iter().copied();
                    std::fs::File::create(path)
                        .map(std::io::BufWriter::new)
                        .and_then(|file| {
                            write_cube(file, &title, found.system(), lattice, |_| {
                                values.next().expect(
                                    "the volume has one value for each point of the lattice",
                                )
                            })
                        })
                        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
                    out += &format!(
                        "  density   written to {}, in electrons per cubic bohr at {x} × {y} × {z} \
                         points {CUBE_SPACING} Å apart\n",
                        path.display()
                    );
                }
                if let Some(Surface { path, level }) = quantum.surface {
                    let mesh = isosurface(&density, level)
                        .map_err(|e| format!("cannot make the surface: {e}"))?;
                    std::fs::File::create(path)
                        .map(std::io::BufWriter::new)
                        .and_then(|file| mesh.write_obj(file))
                        .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
                    out += &format!(
                        "  surface   written to {}, {} triangles where the density is {level} \
                         electrons per cubic bohr\n",
                        path.display(),
                        mesh.triangles().len()
                    );
                }
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    const WATER_FILE: &str = include_str!("../../parse/tests/data/HOH.cif");
    const CHLORIDE: &str = include_str!("../../parse/tests/data/CL.cif");
    const ALANINE: &str = include_str!("../../parse/tests/data/ALA.cif");

    fn described(cif: &str, quantum: bool) -> String {
        let quantum = quantum.then_some(Quantum {
            basis: IncludedBasis::Sto3g,
            multiplicity: None,
            method: MethodChoice::Automatic,
            correlation: Correlation::None,
            density: None,
            surface: None,
        });
        described_with(cif, quantum).unwrap()
    }

    fn described_with(cif: &str, quantum: Option<Quantum<'_>>) -> Result<String, String> {
        let component = &ccd::parse(cif).unwrap()[0];
        let header = format!("{}  {}", component.id(), component.name().unwrap());
        let name = |id: AtomId| component.atom_name(id).to_owned();
        describe(
            &header,
            component.conformer(CoordinateSet::Ideal).unwrap(),
            &name,
            quantum,
        )
    }

    #[test]
    fn reads_a_molfile_and_an_xyz_file() {
        let directory = std::env::temp_dir().join(format!("mm-shape-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let component = &ccd::parse(WATER_FILE).unwrap()[0];
        let conformer = component.conformer(CoordinateSet::Ideal).unwrap();
        let files = [
            (
                "water.mol",
                molfile::write_space(
                    conformer,
                    molfile::Header {
                        title: "water",
                        comment: "",
                    },
                )
                .unwrap(),
            ),
            ("water.xyz", mm_parse::xyz::write(conformer, "water")),
        ];
        for (name, text) in files {
            let file = directory.join(name);
            std::fs::write(&file, text).unwrap();
            let args = ShapeArgs {
                file,
                component: None,
                model: false,
                charge: 0,
                hartree_fock: false,
                basis: IncludedBasis::Sto3g,
                multiplicity: None,
                unrestricted: false,
                mp2: None,
                ccsd: None,
                ccsd_t: None,
                density: None,
                surface: None,
                level: 0.002,
                output: None,
                colour: Colour::Element,
                no_hydrogens: false,
            };
            let report = shape(&args).unwrap();
            assert!(report.starts_with("water\nH2O, 3 atoms\n"), "{report}");
            assert!(report.contains("O1"), "{report}");
        }
        std::fs::remove_dir_all(&directory).unwrap();
    }

    #[test]
    fn a_shape_report_gives_size_surface_energy_and_charges() {
        assert_eq!(
            described(WATER_FILE, true),
            "HOH  WATER\n\
             H2O, 3 atoms\n\
             size      1.6 × 0.6 × 0.0 Å between the atoms furthest apart each way\n\
             surface   115 Å² that water can reach\n\
             clashes   none\n\
             energy    0.7 kcal/mol by UFF: bonds 0.6, angles 0.1, torsions 0.0, \
             inversions 0.0, van der Waals 0.0\n\
             charges   from -0.41 on O to +0.21 on H1, by Gasteiger's method; dipole 1.14 D\n\
             Hartree–Fock in the STO-3G basis\n  \
               energy    -74.963042 hartree after 7 rounds\n  \
               orbitals  5 of 7 filled; the highest filled at -0.389 hartree and the lowest \
             empty at +0.592\n  \
               charges   from -0.36 on O to +0.18 on H1, as Mulliken shares them; dipole 1.70 D\n"
        );
    }

    #[test]
    fn the_density_goes_to_a_cube_file_in_the_given_basis() {
        let directory = std::env::temp_dir().join(format!("mm-shape-cube-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let file = directory.join("water.cube");
        let quantum = Quantum {
            basis: IncludedBasis::Pople631gStar,
            multiplicity: None,
            method: MethodChoice::Automatic,
            correlation: Correlation::None,
            density: Some(&file),
            surface: None,
        };
        let text = described_with(WATER_FILE, Some(quantum)).unwrap();
        assert!(
            text.contains("Hartree–Fock in the 6-31G* basis\n"),
            "{text}"
        );
        assert!(text.contains("energy    -76.0"), "{text}");
        assert!(text.contains("  density   written to "), "{text}");
        let cube = std::fs::read_to_string(&file).unwrap();
        std::fs::remove_dir_all(&directory).unwrap();
        let mut lines = cube.lines();
        assert_eq!(
            lines.next(),
            Some("HOH  WATER: electron density by Hartree-Fock in the 6-31G* basis")
        );
        // The third line starts with the number of atoms.
        assert_eq!(lines.nth(1).unwrap().split_whitespace().next(), Some("3"));

        let missing = directory.join("water.cube");
        let quantum = Quantum {
            basis: IncludedBasis::Sto3g,
            multiplicity: None,
            method: MethodChoice::Automatic,
            correlation: Correlation::None,
            density: Some(&missing),
            surface: None,
        };
        let error = described_with(WATER_FILE, Some(quantum)).unwrap_err();
        assert!(error.starts_with("cannot write "), "{error}");
    }

    #[test]
    fn mp2_adds_a_line_with_the_correlation_energy() {
        let quantum = Quantum {
            basis: IncludedBasis::Sto3g,
            multiplicity: None,
            method: MethodChoice::Automatic,
            correlation: Correlation::Mp2(Core::Frozen),
            density: None,
            surface: None,
        };
        let text = described_with(WATER_FILE, Some(quantum)).unwrap();
        assert!(
            text.contains(
                "  energy    -74.963042 hartree after 7 rounds\n  \
                 MP2       -74.998867 hartree, 1 core orbital frozen; correlation -0.035826: \
                 -0.002005 from the same spin and -0.033821 from opposite spins\n"
            ),
            "{text}"
        );
        let all = Quantum {
            correlation: Correlation::Mp2(Core::All),
            ..quantum
        };
        let text = described_with(WATER_FILE, Some(all)).unwrap();
        assert!(
            text.contains("hartree, all electrons; correlation"),
            "{text}"
        );
    }

    #[test]
    fn the_coupled_cluster_method_adds_a_line_with_the_correlation_energy() {
        let quantum = |triples| Quantum {
            basis: IncludedBasis::Sto3g,
            multiplicity: None,
            method: MethodChoice::Automatic,
            correlation: Correlation::CoupledCluster(CcOptions {
                triples,
                ..CcOptions::default()
            }),
            density: None,
            surface: None,
        };
        let text = described_with(WATER_FILE, Some(quantum(Triples::Perturbative))).unwrap();
        assert!(
            text.contains(
                "  CCSD(T)   -75.013207 hartree, 1 core orbital frozen; correlation -0.050165: \
                 MP2 -0.035826, CCSD -0.050092, triples -0.000073; 10 rounds, T1 diagnostic \
                 0.0073\n"
            ),
            "{text}"
        );
        let text = described_with(WATER_FILE, Some(quantum(Triples::None))).unwrap();
        assert!(
            text.contains(
                "  CCSD      -75.013134 hartree, 1 core orbital frozen; correlation -0.050092: \
                 MP2 -0.035826, CCSD -0.050092; 10 rounds, T1 diagnostic 0.0073\n"
            ),
            "{text}"
        );
    }

    #[test]
    fn the_correlation_flags_select_one_method() {
        assert_eq!(correlation(None, None, None), Correlation::None);
        assert_eq!(
            correlation(Some(Correlated::All), None, None),
            Correlation::Mp2(Core::All)
        );
        let cluster = |core, triples| {
            Correlation::CoupledCluster(CcOptions {
                core,
                triples,
                ..CcOptions::default()
            })
        };
        assert_eq!(
            correlation(None, Some(Correlated::Frozen), None),
            cluster(Core::Frozen, Triples::None)
        );
        assert_eq!(
            correlation(None, None, Some(Correlated::All)),
            cluster(Core::All, Triples::Perturbative)
        );
    }

    #[test]
    fn a_triplet_has_a_spin_line_and_the_orbitals_of_each_spin() {
        let directory =
            std::env::temp_dir().join(format!("mm-shape-triplet-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let file = directory.join("oxygen.xyz");
        std::fs::write(&file, "2\noxygen\nO 0 0 0\nO 0 0 1.21\n").unwrap();
        let args = |multiplicity| ShapeArgs {
            file: file.clone(),
            component: None,
            model: false,
            charge: 0,
            hartree_fock: true,
            basis: IncludedBasis::Sto3g,
            multiplicity: Multiplicity::new(multiplicity),
            unrestricted: false,
            mp2: None,
            ccsd: None,
            ccsd_t: None,
            density: None,
            surface: None,
            level: 0.002,
            output: None,
            colour: Colour::Element,
            no_hydrogens: false,
        };
        let triplet = shape(&args(3)).unwrap();
        assert!(
            triplet.contains("  spin      triplet by unrestricted Hartree–Fock, ⟨S²⟩ 2.003;"),
            "{triplet}"
        );
        assert!(
            triplet.contains("  orbitals  9 alpha and 7 beta of 10 filled"),
            "{triplet}"
        );
        let doublet = shape(&args(2)).unwrap();
        assert!(
            doublet.contains("  none: 16 electrons cannot make a doublet"),
            "{doublet}"
        );
        std::fs::remove_dir_all(&directory).unwrap();
    }

    #[test]
    fn the_density_surface_goes_to_an_obj_file() {
        let directory =
            std::env::temp_dir().join(format!("mm-shape-surface-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let file = directory.join("water.obj");
        let quantum = Quantum {
            basis: IncludedBasis::Sto3g,
            multiplicity: None,
            method: MethodChoice::Automatic,
            correlation: Correlation::None,
            density: None,
            surface: Some(Surface {
                path: &file,
                level: 0.002,
            }),
        };
        let text = described_with(WATER_FILE, Some(quantum)).unwrap();
        let obj = std::fs::read_to_string(&file).unwrap();
        std::fs::remove_dir_all(&directory).unwrap();
        assert!(text.contains("  surface   written to "), "{text}");
        assert!(text.contains(" where the density is 0.002 electrons per cubic bohr\n"));
        let triangles = obj.lines().filter(|line| line.starts_with("f ")).count();
        assert!(
            text.contains(&format!(", {triangles} triangles ")),
            "{text}"
        );
        assert!(triangles > 100, "{triangles}");
    }

    #[test]
    fn the_level_of_a_surface_is_a_positive_number() {
        assert_eq!(positive_level("0.01"), Ok(0.01));
        assert!(positive_level("0").is_err());
        assert!(positive_level("-0.002").is_err());
        assert!(positive_level("inf").is_err());
        assert!(positive_level("dense").is_err());
    }

    #[test]
    fn the_multiplicity_is_a_positive_integer() {
        assert_eq!(multiplicity("3"), Ok(Multiplicity::TRIPLET));
        assert!(multiplicity("0").is_err());
        assert!(multiplicity("-1").is_err());
        assert!(multiplicity("triplet").is_err());
    }

    #[test]
    fn a_spherical_basis_set_counts_five_functions_for_a_d_shell() {
        // cc-pVDZ gives the oxygen 3 s, 2 p and 1 d shells, and each
        // hydrogen 2 s and 1 p shells: 3 + 6 + 5 + 2 × (2 + 3) = 24
        // spherical functions.
        let quantum = Quantum {
            basis: IncludedBasis::CcPvdz,
            multiplicity: None,
            method: MethodChoice::Automatic,
            correlation: Correlation::None,
            density: None,
            surface: None,
        };
        let text = described_with(WATER_FILE, Some(quantum)).unwrap();
        assert!(
            text.contains("Hartree–Fock in the cc-pVDZ basis\n"),
            "{text}"
        );
        assert!(text.contains("  orbitals  5 of 24 filled;"), "{text}");
    }

    #[test]
    fn an_ion_has_its_charge_and_one_atom_one_charge() {
        let text = described(CHLORIDE, true);
        assert!(text.contains("Cl, 1 atom\n"), "{text}");
        assert!(
            text.contains("charges   -1.00 on CL, by Gasteiger's method; charge -1, and dipole 0.00 D about its middle\n"),
            "{text}"
        );
        assert!(text.contains("orbitals  9 of 9 filled\n"), "{text}");
    }

    #[test]
    fn draws_every_atom_or_all_but_the_hydrogens() {
        let component = &ccd::parse(ALANINE).unwrap()[0];
        let conformer = component.conformer(CoordinateSet::Ideal).unwrap();
        let image = draw(conformer, Colour::Element, true).unwrap();
        assert_eq!(image.matches("<circle").count(), 13);
        let image = draw(conformer, Colour::Charge, false).unwrap();
        assert_eq!(image.matches("<circle").count(), 6);
        // No two atoms of alanine have exactly the same charge, but there
        // are fewer colours than atoms, so some atoms share a colour.
        assert!(image.matches("<radialGradient").count() > 3);
    }
}
