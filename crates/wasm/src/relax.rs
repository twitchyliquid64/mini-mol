//! Energy minimisation of a molecule from SMILES, one group of steps at a
//! time, for a web page to show as it runs: [`Relaxation`].
//!
//! A SMILES string has no coordinates. [`Relaxation::start`] makes a first
//! guess from the 2D layout of the molecule
//! ([`Layout::to_3d_guess`](mm_layout::Layout::to_3d_guess)), adds every
//! hydrogen as an atom, and assigns the parameters of the Universal Force
//! Field. [`Relaxation::step`] then moves the atoms towards the nearest
//! energy minimum and reports their positions.

use mm_core::Molecule;
use mm_draw::Rgb;
use mm_parse::smiles;
use mm_sim::{Fire, Uff};
use mm_space::{Conformer, add_hydrogens};

use crate::Json;
use crate::report::smiles_error;

/// The largest force on any atom, in kcal/mol/Å, at which a relaxation is
/// complete. It is the force tolerance of the default
/// [`Limits`](mm_sim::Limits) of
/// [`mm_sim::minimise`].
const TOLERANCE: f64 = 0.01;

/// A minimisation in progress: a molecule with every hydrogen as an atom,
/// and the state of the minimisation.
#[derive(Debug, Clone)]
pub struct Relaxation {
    molecule: Molecule,
    fire: Fire<Uff>,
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
    /// and starts a relaxation of the molecule.
    ///
    /// The return value is the relaxation and a JSON object that describes
    /// it: the atoms, including the hydrogens that the method adds, the
    /// bonds, and the first frame (see [`step`](Self::step)). The positions
    /// are turned so that a view along z shows the largest projection of
    /// the molecule.
    ///
    /// # Errors
    ///
    /// Returns a JSON object with `ok` set to `false`. If `input` is not
    /// SMILES, the object is the same as the error report of
    /// [`describe`](crate::describe). Otherwise, `error` has only a
    /// `message`: the 3D guess does not show the stereochemistry of the
    /// molecule, or the force field has no parameters for an atom.
    pub fn start(input: &str) -> Result<(Relaxation, Json), Json> {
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
        let positions = &with_hydrogens.positions;
        let facing = positions
            .moved(&positions.broadside())
            .map_err(|e| failed(e.to_string()))?;

        let atoms = Json::array(with_hydrogens.molecule.atoms().map(|atom| {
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
        let bonds = Json::array(with_hydrogens.molecule.bonds().map(|bond| {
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
            molecule: with_hydrogens.molecule,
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

    fn state(&self) -> State {
        if !self.fire.energy().is_finite() || !self.fire.points().iter().all(|p| p.is_finite()) {
            State::Diverged
        } else if self.fire.force() <= TOLERANCE {
            State::Converged
        } else {
            State::Running
        }
    }

    /// Returns the current frame. `positions` lists x, y and z for each
    /// atom in turn. `stereoKept` is `false` if a tetrahedral centre or a
    /// double bond no longer has the configuration that the SMILES states.
    fn frame(&self) -> Json {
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
        let (_, report) = Relaxation::start("CCO ethanol").unwrap();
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
    fn steps_lower_the_energy_until_the_relaxation_converges() {
        let (mut relaxation, _) = Relaxation::start("CC(=O)O").unwrap();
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
    fn the_tolerance_is_the_one_minimise_uses() {
        assert_eq!(TOLERANCE, Limits::default().force);
    }

    #[test]
    fn a_frame_has_three_coordinates_for_each_atom() {
        let (relaxation, _) = Relaxation::start("O").unwrap();
        let Json::Object(members) = relaxation.frame() else {
            panic!("a frame is an object")
        };
        let positions = members.iter().find(|(key, _)| *key == "positions").unwrap();
        assert!(matches!(&positions.1, Json::Array(items) if items.len() == 9));
    }

    #[test]
    fn what_is_not_smiles_is_the_same_error_as_describe_gives() {
        let error = Relaxation::start("CC(C").unwrap_err();
        assert_eq!(error, crate::describe("CC(C"));
    }
}
