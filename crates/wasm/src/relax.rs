//! Energy minimisation of a molecule from SMILES, one group of steps at a
//! time, for a web page to show as it runs: [`Relaxation`].
//!
//! A SMILES string has no coordinates. [`Relaxation::start`] makes a first
//! guess from the 2D layout of the molecule
//! ([`Layout::to_3d_guess`](mm_layout::Layout::to_3d_guess)), adds every
//! hydrogen as an atom, and assigns the parameters of the Universal Force
//! Field. It also adds the electrostatic energy between the partial
//! charges of the atoms, as its [`Electrostatics`] selects.
//! [`Relaxation::step`] then moves the atoms towards the nearest
//! energy minimum and reports their positions. The relaxation converges
//! when the largest force on any atom is at or below its [`Tolerance`].

use mm_core::Molecule;
use mm_draw::Rgb;
use mm_parse::molfile::{self, Header};
use mm_parse::{sdf, smiles, xyz};
use mm_sim::uff::Bonded;
use mm_sim::{
    Coulomb, FixedPairs, LennardJones, Minimisation, NonBonded, PairTerm, PointCharges, Uff,
};
use mm_space::{Conformer, WithHydrogens, add_hydrogens};

use crate::Json;
use crate::report::smiles_error;

/// The largest force on any atom, in kcal/mol/Å, at which a relaxation
/// converges. The value is always positive and finite.
///
/// ```
/// use mm_wasm::Tolerance;
///
/// assert_eq!(Tolerance::default().get(), 0.01);
/// assert_eq!(Tolerance::new(0.1).unwrap().get(), 0.1);
/// assert!(Tolerance::new(0.0).is_err());
/// assert!(Tolerance::new(f64::NAN).is_err());
/// ```
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Tolerance(f64);

impl Tolerance {
    /// Returns a tolerance of `force` kcal/mol/Å.
    ///
    /// # Errors
    ///
    /// Returns [`InvalidTolerance`] if `force` is zero, negative, infinite
    /// or NaN. The largest force is never negative, and a tolerance of zero
    /// is never reached in floating-point arithmetic.
    pub fn new(force: f64) -> Result<Tolerance, InvalidTolerance> {
        if force.is_finite() && force > 0.0 {
            Ok(Tolerance(force))
        } else {
            Err(InvalidTolerance(force))
        }
    }

    /// Returns the tolerance in kcal/mol/Å.
    pub fn get(self) -> f64 {
        self.0
    }
}

impl Default for Tolerance {
    /// Returns 0.01 kcal/mol/Å, the force tolerance of the default
    /// [`Limits`](mm_sim::Limits) of [`mm_sim::minimise`].
    fn default() -> Tolerance {
        Tolerance(0.01)
    }
}

/// The error returned for a tolerance that is not a positive, finite
/// force. It holds the value that was given.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InvalidTolerance(pub f64);

impl std::fmt::Display for InvalidTolerance {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "the tolerance must be a positive, finite force in kcal/mol/Å, not {}",
            self.0
        )
    }
}

impl std::error::Error for InvalidTolerance {}

/// The electrostatic term that a relaxation adds to the Universal Force
/// Field, which has none.
///
/// The charges are the Gasteiger partial charges of the atoms
/// ([`PointCharges::gasteiger`]). They do not change when the atoms move.
/// The term is the energy of [`Coulomb`] between every pair of atoms that
/// are not bonded to each other or to a common atom.
///
/// ```
/// use mm_wasm::Electrostatics;
///
/// assert_eq!(Electrostatics::default(), Electrostatics::Screened);
/// assert_eq!(Electrostatics::from_code(1), Some(Electrostatics::Vacuum));
/// assert_eq!(Electrostatics::from_code(3), None);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Electrostatics {
    /// No electrostatic term. The energy is that of the Universal Force
    /// Field alone.
    None,
    /// Coulomb's law in vacuum. Two groups with opposite formal charges
    /// attract each other strongly, and a flexible molecule can fold until
    /// they touch.
    Vacuum,
    /// Coulomb's law in a medium whose relative permittivity is 4
    /// multiplied by the distance between the two charges in ångströms
    /// ([`Coulomb::in_distance_dielectric`]). This is a simple model of a
    /// solvent that is not there, and it is the default.
    #[default]
    Screened,
}

impl Electrostatics {
    /// The relative permittivity of [`Screened`](Self::Screened) at a
    /// distance of 1 Å.
    const SLOPE: f64 = 4.0;

    /// Returns the electrostatics for a code of the module's interface: 0
    /// for `None`, 1 for `Vacuum` and 2 for `Screened`. Returns `None`
    /// for any other code.
    pub fn from_code(code: u32) -> Option<Electrostatics> {
        match code {
            0 => Some(Electrostatics::None),
            1 => Some(Electrostatics::Vacuum),
            2 => Some(Electrostatics::Screened),
            _ => None,
        }
    }

    /// Returns the name in a report: `none`, `vacuum` or `screened`.
    fn name(self) -> &'static str {
        match self {
            Electrostatics::None => "none",
            Electrostatics::Vacuum => "vacuum",
            Electrostatics::Screened => "screened",
        }
    }

    /// Returns the electrostatic term for `charges`, or `None` if there
    /// is no term.
    fn term(self, charges: &PointCharges<'_>) -> Option<Coulomb> {
        let vacuum = || Coulomb::new(charges);
        match self {
            Electrostatics::None => None,
            Electrostatics::Vacuum => Some(vacuum()),
            Electrostatics::Screened => Some(vacuum().in_distance_dielectric(Self::SLOPE)),
        }
    }
}

/// The energy that a relaxation minimises: the bonded terms of the
/// Universal Force Field, and its van der Waals term with the
/// electrostatic term, if there is one, between every pair of atoms.
type ForceField = (
    Bonded,
    NonBonded<(LennardJones, Option<Coulomb>), FixedPairs>,
);

/// A minimisation in progress: a molecule with every hydrogen as an atom,
/// the state of the minimisation, and the tolerance at which it converges.
#[derive(Debug, Clone)]
pub struct Relaxation {
    molecule: Molecule,
    /// The title after the SMILES, or an empty string.
    title: String,
    minimisation: Minimisation<ForceField>,
    tolerance: Tolerance,
}

/// The file formats of [`Relaxation::export`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Export {
    /// One SDF record with 3D coordinates.
    Sdf,
    /// One XYZ frame.
    Xyz,
}

/// The state of a relaxation, as a frame reports it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum State {
    /// The largest force is above the tolerance.
    Running,
    /// The largest force is at or below the tolerance.
    Converged,
    /// The energy or a coordinate is not finite. Further steps do not
    /// change the state.
    Diverged,
}

/// A molecule from SMILES, with every hydrogen as an atom and a first
/// guess of the 3D positions.
pub(crate) struct Guess {
    /// The name after the SMILES, if the input has one.
    pub name: Option<String>,
    /// The number of atoms that the SMILES states. The atoms after them
    /// are the hydrogens that [`guess`] adds.
    pub stated: usize,
    /// The molecule and the positions of its atoms.
    pub with_hydrogens: WithHydrogens,
}

/// Parses `input`, a SMILES string with an optional name after it, and
/// returns the molecule with a 3D guess of its positions from its layout.
/// Each implicit hydrogen becomes an atom with a position.
///
/// # Errors
///
/// Returns a JSON object with `ok` set to `false`. If `input` is not
/// SMILES, the object is the same as the error report of
/// [`describe`](crate::describe). Otherwise, `error` has only a `message`.
pub(crate) fn guess(input: &str) -> Result<Guess, Json> {
    let input = input.trim();
    let parsed = smiles::parse(input).map_err(|e| smiles_error(input, &e))?;
    let molecule = parsed.molecule();
    let guess = mm_layout::layout(molecule)
        .to_3d_guess()
        .map_err(|e| failed(input, format!("cannot make a 3D guess: {e}")))?;
    // The guess agrees with the stated stereo, so this fails only for a
    // molecule with a wildcard atom.
    let conformer = Conformer::new(molecule, &guess)
        .map_err(|e| failed(input, format!("cannot make a 3D guess: {e}")))?;
    let with_hydrogens = add_hydrogens(conformer)
        .map_err(|e| failed(input, format!("cannot add hydrogens: {e}")))?;
    Ok(Guess {
        name: parsed.name().map(str::to_owned),
        stated: molecule.len(),
        with_hydrogens,
    })
}

/// Returns the report of a failure for `input`: `ok` is `false`, and
/// `error` has only a `message`.
pub(crate) fn failed(input: &str, message: String) -> Json {
    Json::object([
        ("ok", false.into()),
        ("input", input.into()),
        ("error", Json::object([("message", message.into())])),
    ])
}

/// Returns the bonds of `molecule` for the 3D view of the demo page:
/// the indices `a` and `b` of the atoms, the `order` and whether the
/// SMILES states the bond as `aromatic`.
pub(crate) fn bonds(molecule: &Molecule) -> Json {
    Json::array(molecule.bonds().map(|bond| {
        let (a, b) = bond.atoms();
        Json::object([
            ("a", a.index().into()),
            ("b", b.index().into()),
            ("order", bond.order().valence().into()),
            ("aromatic", bond.is_stated_aromatic().into()),
        ])
    }))
}

impl Relaxation {
    /// Parses `input`, a SMILES string with an optional title after it,
    /// and starts a relaxation of the molecule. The relaxation converges
    /// when the largest force on any atom is at or below `tolerance`. The
    /// energy is that of the Universal Force Field, with the electrostatic
    /// term that `electrostatics` selects.
    ///
    /// The return value is the relaxation and a JSON object that describes
    /// it: the atoms, including the hydrogens that the method adds, the
    /// bonds, the name of the electrostatic term, and the first frame (see
    /// [`step`](Self::step)). Each atom has its partial charge, also when
    /// there is no electrostatic term. The positions
    /// are rotated so that a view along z shows the largest projection of
    /// the molecule.
    ///
    /// # Errors
    ///
    /// Returns a JSON object with `ok` set to `false`. If `input` is not
    /// SMILES, the object is the same as the error report of
    /// [`describe`](crate::describe). Otherwise, `error` has only a
    /// `message`: the 3D guess does not show the stereochemistry of the
    /// molecule, or the force field has no parameters for an atom.
    pub fn start(
        input: &str,
        tolerance: Tolerance,
        electrostatics: Electrostatics,
    ) -> Result<(Relaxation, Json), Json> {
        let input = input.trim();
        let failed = |message: String| failed(input, message);
        let Guess {
            name,
            stated,
            with_hydrogens,
        } = guess(input)?;
        let uff = Uff::assign(with_hydrogens.all_atom()).map_err(|e| failed(e.to_string()))?;
        let charges = PointCharges::gasteiger(with_hydrogens.all_atom());
        let coulomb = electrostatics.term(&charges);
        let positions = with_hydrogens.positions();
        let facing = positions
            .moved(&positions.broadside())
            .map_err(|e| failed(e.to_string()))?;

        let atoms = Json::array(with_hydrogens.molecule().atoms().map(|atom| {
            let id = atom.id();
            let element = with_hydrogens.all_atom().element(id);
            Json::object([
                ("index", id.index().into()),
                ("symbol", atom.symbol().into()),
                ("radius", element.van_der_waals_radius().into()),
                ("colour", Rgb::of(element).css().into()),
                ("type", uff.types()[id].into()),
                ("charge", charges.charge(id).into()),
                ("added", (id.index() >= stated).into()),
            ])
        }));
        let bonds = bonds(with_hydrogens.molecule());
        let (bonded, van_der_waals) = uff.into_parts();
        let (van_der_waals, pairs) = van_der_waals.into_parts();
        let non_bonded = (van_der_waals, coulomb).over(pairs);
        // The force field cannot fail: its error type is `Infallible`.
        let Ok(minimisation) = Minimisation::new((bonded, non_bonded), &facing);
        let relaxation = Relaxation {
            minimisation,
            molecule: with_hydrogens.into_parts().0,
            title: name.clone().unwrap_or_default(),
            tolerance,
        };
        let report = Json::object([
            ("ok", true.into()),
            ("input", input.into()),
            ("name", name.into()),
            ("formula", relaxation.molecule.formula().to_string().into()),
            ("atoms", atoms),
            ("bonds", bonds),
            ("electrostatics", electrostatics.name().into()),
            ("frame", relaxation.frame()),
        ]);
        Ok((relaxation, report))
    }

    /// Takes up to `steps` steps of minimisation and returns a frame: a
    /// JSON object with the positions of the atoms and the state of the
    /// relaxation.
    ///
    /// The relaxation takes no step after it converges or diverges, so the
    /// frame can show fewer steps than were asked for.
    pub fn step(&mut self, steps: usize) -> Json {
        for _ in 0..steps {
            if self.state() != State::Running {
                break;
            }
            // The force field cannot fail: its error type is `Infallible`.
            let Ok(()) = self.minimisation.step();
        }
        self.frame()
    }

    /// Changes the tolerance at which the relaxation converges. A
    /// relaxation that has converged runs again if the largest force is
    /// above the new tolerance. A relaxation that is running converges at
    /// once if the largest force is at or below it.
    pub fn set_tolerance(&mut self, tolerance: Tolerance) {
        self.tolerance = tolerance;
    }

    /// Returns the tolerance at which the relaxation converges.
    pub fn tolerance(&self) -> Tolerance {
        self.tolerance
    }

    /// Returns the molecule at its current positions as the text of a file
    /// in `format`, with the title of the SMILES.
    ///
    /// # Errors
    ///
    /// Returns a message if a position is not finite, if the positions no
    /// longer show the stereo of the molecule, or if the molecule has too
    /// many atoms or bonds for a Molfile.
    pub fn export(&self, format: Export) -> Result<String, String> {
        let positions = self.minimisation.positions().map_err(|e| e.to_string())?;
        let conformer = Conformer::new(&self.molecule, &positions).map_err(|e| e.to_string())?;
        match format {
            Export::Sdf => {
                let header = Header {
                    title: &self.title,
                    comment: "",
                };
                let text = molfile::write_space(conformer, header).map_err(|e| e.to_string())?;
                Ok(sdf::write([(text.as_str(), &[][..])]))
            }
            Export::Xyz => Ok(xyz::write(conformer, &self.title)),
        }
    }

    fn state(&self) -> State {
        if !self.minimisation.energy().is_finite()
            || !self.minimisation.points().iter().all(|p| p.is_finite())
        {
            State::Diverged
        } else if self.minimisation.force() <= self.tolerance.get() {
            State::Converged
        } else {
            State::Running
        }
    }

    /// Returns the current frame, without a step. `positions` lists x, y
    /// and z for each atom in turn. `stereoKept` is `false` if a
    /// tetrahedral centre or a double bond no longer has the configuration
    /// that the SMILES states. `tolerance` is the tolerance in kcal/mol/Å.
    pub fn frame(&self) -> Json {
        let state = self.state();
        let positions = self.minimisation.positions().ok();
        let stereo_kept = positions
            .as_ref()
            .is_some_and(|positions| Conformer::new(&self.molecule, positions).is_ok());
        let points = self
            .minimisation
            .points()
            .iter()
            .flat_map(|p| [p.x, p.y, p.z]);
        Json::object([
            ("steps", self.minimisation.steps().into()),
            ("energy", self.minimisation.energy().into()),
            ("force", self.minimisation.force().into()),
            ("tolerance", self.tolerance.get().into()),
            (
                "state",
                match state {
                    State::Running => "running",
                    State::Converged => "converged",
                    State::Diverged => "diverged",
                }
                .into(),
            ),
            ("stereoKept", stereo_kept.into()),
            ("positions", Json::array(points)),
        ])
    }
}

#[cfg(test)]
mod tests {
    use mm_sim::Limits;

    use super::*;

    /// Starts a relaxation of `input` with the default electrostatics.
    fn start(input: &str, tolerance: Tolerance) -> Relaxation {
        Relaxation::start(input, tolerance, Electrostatics::default())
            .unwrap()
            .0
    }

    /// Runs a relaxation of `input` with `electrostatics` until it
    /// converges, and returns it.
    fn settled(input: &str, electrostatics: Electrostatics) -> Relaxation {
        let (mut relaxation, _) =
            Relaxation::start(input, Tolerance::default(), electrostatics).unwrap();
        while relaxation.state() == State::Running {
            relaxation.step(500);
        }
        assert_eq!(relaxation.state(), State::Converged);
        relaxation
    }

    /// Returns the largest distance between two atoms of `relaxation`.
    fn extent(relaxation: &Relaxation) -> f64 {
        let points = relaxation.minimisation.points();
        points
            .iter()
            .flat_map(|a| points.iter().map(|b| a.distance(*b)))
            .fold(0.0, f64::max)
    }

    #[test]
    fn the_report_names_the_electrostatics_and_gives_each_atom_a_charge() {
        for (electrostatics, name) in [
            (Electrostatics::None, "none"),
            (Electrostatics::Vacuum, "vacuum"),
            (Electrostatics::Screened, "screened"),
        ] {
            let (_, report) =
                Relaxation::start("CCO", Tolerance::default(), electrostatics).unwrap();
            let report = report.to_string();
            assert!(
                report.contains(&format!(r#""electrostatics":"{name}""#)),
                "{report}"
            );
            assert_eq!(report.matches(r#""charge":"#).count(), 9, "{report}");
        }
    }

    #[test]
    fn the_electrostatic_term_changes_the_energy_of_a_polar_molecule() {
        let energy = |electrostatics| settled("OCCO", electrostatics).minimisation.energy();
        let [none, vacuum, screened] = [
            Electrostatics::None,
            Electrostatics::Vacuum,
            Electrostatics::Screened,
        ]
        .map(energy);
        assert!((none - vacuum).abs() > 1.0, "{none} {vacuum}");
        assert!((none - screened).abs() > 0.1, "{none} {screened}");
        // The screened term is weaker than the term in vacuum.
        assert!((none - screened).abs() < (none - vacuum).abs());
    }

    #[test]
    fn opposite_charges_fold_a_zwitterion_in_vacuum_but_not_when_screened() {
        // Lysine with a charged side chain and a charged carboxylate.
        let lysine = "N[C@@H](CCCC[NH3+])C(=O)[O-]";
        let [none, vacuum, screened] = [
            Electrostatics::None,
            Electrostatics::Vacuum,
            Electrostatics::Screened,
        ]
        .map(|electrostatics| extent(&settled(lysine, electrostatics)));
        assert!(vacuum < none - 1.0, "{vacuum} {none}");
        assert!((screened - none).abs() < 0.5, "{screened} {none}");
    }

    #[test]
    fn a_relaxation_starts_with_every_hydrogen_as_an_atom() {
        let (_, report) = Relaxation::start(
            "CCO ethanol",
            Tolerance::default(),
            Electrostatics::default(),
        )
        .unwrap();
        let report = report.to_string();
        assert!(
            report.starts_with(
                r#"{"ok":true,"input":"CCO ethanol","name":"ethanol","formula":"C2H6O","#
            ),
            "{report}"
        );
        assert_eq!(report.matches(r#""symbol":"#).count(), 9);
        assert_eq!(report.matches(r#""added":true"#).count(), 6);
        assert!(report.contains(r#""type":"O_3""#), "{report}");
        assert!(report.contains(r#""state":"running""#), "{report}");
    }

    #[test]
    fn the_positions_export_as_sdf_and_xyz() {
        let mut relaxation = start("N[C@@H](C)C(=O)O alanine", Tolerance::default());
        relaxation.step(100);
        let sdf = relaxation.export(Export::Sdf).unwrap();
        let record = mm_parse::sdf::parse(&sdf).unwrap().remove(0);
        assert_eq!(record.molfile.title(), "alanine");
        let alanine = smiles::molecule("N[C@@H](C)C(=O)O").unwrap();
        assert!(record.molfile.molecule().is_same_molecule(&alanine));
        let xyz = relaxation.export(Export::Xyz).unwrap();
        assert!(xyz.starts_with("13\nalanine\n"), "{xyz}");
    }

    #[test]
    fn steps_lower_the_energy_until_the_relaxation_converges() {
        let mut relaxation = start("CC(=O)O", Tolerance::default());
        let start = relaxation.minimisation.energy();
        relaxation.step(50);
        assert!(relaxation.minimisation.energy() < start);
        while relaxation.state() == State::Running {
            relaxation.step(500);
        }
        assert_eq!(relaxation.state(), State::Converged);
        let frame = relaxation.step(10).to_string();
        assert!(
            frame.contains(r#""state":"converged","stereoKept":true"#),
            "{frame}"
        );
    }

    #[test]
    fn the_default_tolerance_is_the_one_minimise_uses() {
        assert_eq!(Tolerance::default().get(), Limits::default().force);
    }

    #[test]
    fn a_looser_tolerance_converges_in_fewer_steps() {
        let steps = |force| {
            let mut relaxation = start("CCCCCC", Tolerance::new(force).unwrap());
            while relaxation.state() == State::Running {
                relaxation.step(100);
            }
            assert!(relaxation.minimisation.force() <= force);
            relaxation.minimisation.steps()
        };
        assert!(steps(0.5) < steps(0.01));
    }

    #[test]
    fn a_tighter_tolerance_makes_a_converged_relaxation_run_again() {
        let mut relaxation = start("CCO", Tolerance::new(1.0).unwrap());
        while relaxation.state() == State::Running {
            relaxation.step(100);
        }
        assert_eq!(relaxation.state(), State::Converged);
        let force = relaxation.minimisation.force();

        relaxation.set_tolerance(Tolerance::new(force / 10.0).unwrap());
        assert_eq!(relaxation.state(), State::Running);
        while relaxation.state() == State::Running {
            relaxation.step(100);
        }
        assert!(relaxation.minimisation.force() <= force / 10.0);
    }

    #[test]
    fn a_frame_has_three_coordinates_for_each_atom() {
        let relaxation = start("O", Tolerance::default());
        let Json::Object(members) = relaxation.frame() else {
            panic!("a frame is an object")
        };
        let positions = members.iter().find(|(key, _)| *key == "positions").unwrap();
        assert!(matches!(&positions.1, Json::Array(items) if items.len() == 9));
    }

    #[test]
    fn what_is_not_smiles_is_the_same_error_as_describe_gives() {
        let error =
            Relaxation::start("CC(C", Tolerance::default(), Electrostatics::default()).unwrap_err();
        assert_eq!(error, crate::describe("CC(C"));
    }
}
