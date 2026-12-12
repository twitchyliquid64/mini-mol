//! Energy minimisation of a molecule from SMILES, one group of steps at a
//! time, for a web page to show as it runs: [`Relaxation`].
//!
//! A SMILES string has no coordinates. [`Relaxation::start`] makes a first
//! guess from the 2D layout of the molecule
//! ([`Layout::to_3d_guess`](mm_layout::Layout::to_3d_guess)), adds every
//! hydrogen as an atom, and assigns the parameters of the Universal Force
//! Field. [`Relaxation::step`] then moves the atoms towards the nearest
//! energy minimum and reports their positions. The relaxation converges
//! when the largest force on any atom is at or below its [`Tolerance`].

use mm_core::Molecule;
use mm_draw::Rgb;
use mm_parse::molfile::{self, Header};
use mm_parse::{sdf, smiles, xyz};
use mm_sim::{Fire, Uff};
use mm_space::{Conformer, add_hydrogens};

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

/// A minimisation in progress: a molecule with every hydrogen as an atom,
/// the state of the minimisation, and the tolerance at which it converges.
#[derive(Debug, Clone)]
pub struct Relaxation {
    molecule: Molecule,
    /// The title after the SMILES, or an empty string.
    title: String,
    fire: Fire<Uff>,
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

impl Relaxation {
    /// Parses `input`, a SMILES string with an optional title after it,
    /// and starts a relaxation of the molecule. The relaxation converges
    /// when the largest force on any atom is at or below `tolerance`.
    ///
    /// The return value is the relaxation and a JSON object that describes
    /// it: the atoms, including the hydrogens that the method adds, the
    /// bonds, and the first frame (see [`step`](Self::step)). The positions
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
    pub fn start(input: &str, tolerance: Tolerance) -> Result<(Relaxation, Json), Json> {
        let input = input.trim();
        let parsed = smiles::parse(input).map_err(|e| smiles_error(input, &e))?;
        let failed = |message: String| {
            Json::object([
                ("ok", false.into()),
                ("input", input.into()),
                ("error", Json::object([("message", message.into())])),
            ])
        };
        let molecule = parsed.molecule();
        let guess = mm_layout::layout(molecule)
            .to_3d_guess()
            .map_err(|e| failed(format!("cannot make a 3D guess: {e}")))?;
        let conformer = Conformer::new(molecule, &guess).expect("to_3d_guess checks the stereo");
        let with_hydrogens =
            add_hydrogens(conformer).map_err(|e| failed(format!("cannot add hydrogens: {e}")))?;
        let uff = Uff::assign(with_hydrogens.all_atom()).map_err(|e| failed(e.to_string()))?;
        let positions = with_hydrogens.positions();
        let facing = positions
            .moved(&positions.broadside())
            .map_err(|e| failed(e.to_string()))?;

        let atoms = Json::array(with_hydrogens.molecule().atoms().map(|atom| {
            let id = atom.id();
            Json::object([
                ("index", id.index().into()),
                ("symbol", atom.element.symbol().into()),
                ("radius", atom.element.van_der_waals_radius().into()),
                ("colour", Rgb::of(atom.element).css().into()),
                ("type", uff.types()[id].into()),
                ("added", (id.index() >= molecule.len()).into()),
            ])
        }));
        let bonds = Json::array(with_hydrogens.molecule().bonds().map(|bond| {
            let (a, b) = bond.atoms();
            Json::object([
                ("a", a.index().into()),
                ("b", b.index().into()),
                ("order", bond.order().valence().into()),
                ("aromatic", bond.is_aromatic().into()),
            ])
        }));
        let relaxation = Relaxation {
            fire: Fire::new(uff, &facing),
            molecule: with_hydrogens.into_parts().0,
            title: parsed.name().unwrap_or("").to_owned(),
            tolerance,
        };
        let report = Json::object([
            ("ok", true.into()),
            ("input", input.into()),
            ("name", parsed.name().into()),
            ("formula", relaxation.molecule.formula().to_string().into()),
            ("atoms", atoms),
            ("bonds", bonds),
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
            self.fire.step();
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
        let positions = self.fire.positions().map_err(|e| e.to_string())?;
        let conformer = Conformer::new(&self.molecule, &positions).map_err(|e| e.to_string())?;
        match format {
            Export::Sdf => {
                let header = Header {
                    title: &self.title,
                    comment: "",
                };
                let text = molfile::write_space(conformer, &header).map_err(|e| e.to_string())?;
                Ok(sdf::write([(text.as_str(), &[][..])]))
            }
            Export::Xyz => Ok(xyz::write(conformer, &self.title)),
        }
    }

    fn state(&self) -> State {
        if !self.fire.energy().is_finite() || !self.fire.points().iter().all(|p| p.is_finite()) {
            State::Diverged
        } else if self.fire.force() <= self.tolerance.get() {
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
        let positions = self.fire.positions().ok();
        let stereo_kept = positions
            .as_ref()
            .is_some_and(|positions| Conformer::new(&self.molecule, positions).is_ok());
        let points = self.fire.points().iter().flat_map(|p| [p.x, p.y, p.z]);
        Json::object([
            ("steps", self.fire.steps().into()),
            ("energy", self.fire.energy().into()),
            ("force", self.fire.force().into()),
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

    #[test]
    fn a_relaxation_starts_with_every_hydrogen_as_an_atom() {
        let (_, report) = Relaxation::start("CCO ethanol", Tolerance::default()).unwrap();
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
        let (mut relaxation, _) =
            Relaxation::start("N[C@@H](C)C(=O)O alanine", Tolerance::default()).unwrap();
        relaxation.step(100);
        let sdf = relaxation.export(Export::Sdf).unwrap();
        let record = mm_parse::sdf::parse(&sdf).unwrap().remove(0);
        assert_eq!(record.molfile.title(), "alanine");
        let alanine = smiles::parse("N[C@@H](C)C(=O)O").unwrap().into_molecule();
        assert!(record.molfile.molecule().is_same_molecule(&alanine));
        let xyz = relaxation.export(Export::Xyz).unwrap();
        assert!(xyz.starts_with("13\nalanine\n"), "{xyz}");
    }

    #[test]
    fn steps_lower_the_energy_until_the_relaxation_converges() {
        let (mut relaxation, _) = Relaxation::start("CC(=O)O", Tolerance::default()).unwrap();
        let start = relaxation.fire.energy();
        relaxation.step(50);
        assert!(relaxation.fire.energy() < start);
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
            let (mut relaxation, _) =
                Relaxation::start("CCCCCC", Tolerance::new(force).unwrap()).unwrap();
            while relaxation.state() == State::Running {
                relaxation.step(100);
            }
            assert!(relaxation.fire.force() <= force);
            relaxation.fire.steps()
        };
        assert!(steps(0.5) < steps(0.01));
    }

    #[test]
    fn a_tighter_tolerance_makes_a_converged_relaxation_run_again() {
        let (mut relaxation, _) = Relaxation::start("CCO", Tolerance::new(1.0).unwrap()).unwrap();
        while relaxation.state() == State::Running {
            relaxation.step(100);
        }
        assert_eq!(relaxation.state(), State::Converged);
        let force = relaxation.fire.force();

        relaxation.set_tolerance(Tolerance::new(force / 10.0).unwrap());
        assert_eq!(relaxation.state(), State::Running);
        while relaxation.state() == State::Running {
            relaxation.step(100);
        }
        assert!(relaxation.fire.force() <= force / 10.0);
    }

    #[test]
    fn a_frame_has_three_coordinates_for_each_atom() {
        let (relaxation, _) = Relaxation::start("O", Tolerance::default()).unwrap();
        let Json::Object(members) = relaxation.frame() else {
            panic!("a frame is an object")
        };
        let positions = members.iter().find(|(key, _)| *key == "positions").unwrap();
        assert!(matches!(&positions.1, Json::Array(items) if items.len() == 9));
    }

    #[test]
    fn what_is_not_smiles_is_the_same_error_as_describe_gives() {
        let error = Relaxation::start("CC(C", Tolerance::default()).unwrap_err();
        assert_eq!(error, crate::describe("CC(C"));
    }
}
