//! A molecule in three dimensions, as one [`Json`] value for a page to
//! draw: [`shape`].
//!
//! The scene is the page's to build. This gives it where every atom is,
//! the bonds between them, and the field of the atoms' charges at dots
//! on the molecule's surface.

use mm_core::{Formula, Molecule};
use mm_draw::Rgb;
use mm_parse::ccd::{self, Coordinates};
use mm_sim::{PointCharges, Potential, Uff};
use mm_space::{AllAtom, Conformer, Positions, WATER, add_hydrogens, surface};

use crate::Json;

/// How many dots each atom's sphere is given, before those inside other
/// atoms are taken away.
const DOTS: usize = 120;

/// The partial charge at which an atom's colour for its charge is at its
/// strongest.
const FULL_CHARGE: f64 = 0.5;

/// One elementary charge times one ångström, in debye.
const DEBYE: f64 = 4.803_204_27;

/// Reads `input`, a component of the PDB's Chemical Component
/// Dictionary as CIF, and says where its atoms are and what follows
/// from that.
///
/// The value is an object. Its `ok` is `true` and the rest is the
/// shape, or `ok` is `false` and `error` says why there is none. The
/// form of it is written down for JavaScript in `js/mini-mol.d.ts`.
///
/// The first component of the input is the one read, in its ideal
/// coordinates, or the ones it had in a structure if it has no ideal
/// ones. The atoms are given turned broadside on
/// ([`Positions::broadside`]): x across, y up and z towards whoever is
/// looking. Hydrogens the component only counts are made atoms and
/// given places where that can be done.
///
/// ```
/// let report = mm_wasm::shape("not a file").to_string();
/// assert!(report.starts_with(r#"{"ok":false,"error":""#));
/// ```
pub fn shape(input: &str) -> Json {
    match read(input) {
        Ok(shape) => shape,
        Err(error) => Json::object([("ok", false.into()), ("error", error.into())]),
    }
}

fn read(input: &str) -> Result<Json, String> {
    let components = ccd::parse(input).map_err(|e| e.to_string())?;
    let component = components
        .first()
        .ok_or("there is no component in this file")?;
    let (coordinates, conformer) = [Coordinates::Ideal, Coordinates::Model]
        .into_iter()
        .find_map(|set| Some((set, component.conformer(set).ok()?)))
        .ok_or_else(|| format!("{} has no coordinates for every atom", component.id()))?;

    // Every hydrogen an atom, if that can be: as most components have
    // them already.
    let added = match AllAtom::new(conformer) {
        Ok(_) => None,
        Err(_) => add_hydrogens(conformer).ok(),
    };
    let (molecule, positions): (&Molecule, &Positions) = match &added {
        Some(added) => (&added.molecule, &added.positions),
        None => (conformer.molecule(), conformer.positions()),
    };
    let facing = positions
        .moved(&positions.broadside())
        .map_err(|e| e.to_string())?;
    let conformer = Conformer::new(molecule, &facing).map_err(|e| e.to_string())?;
    let all_atom = AllAtom::new(conformer).ok();

    // The field wants every hydrogen's charge to have a place.
    let charges = all_atom.map(PointCharges::gasteiger);
    let named = component.molecule().len();
    let atoms = Json::array(molecule.atoms().map(|atom| {
        let id = atom.id();
        let at = conformer.position(id);
        Json::object([
            ("index", id.index().into()),
            (
                "name",
                match id.index() < named {
                    true => component.atom_name(id).into(),
                    false => Json::Null,
                },
            ),
            ("symbol", atom.element.symbol().into()),
            ("x", at.x.into()),
            ("y", at.y.into()),
            ("z", at.z.into()),
            ("radius", atom.element.van_der_waals_radius().into()),
            ("colour", Rgb::of(atom.element).css().into()),
            ("formalCharge", i32::from(atom.charge).into()),
            ("charge", charges.as_ref().map(|c| c.charge(id)).into()),
            (
                "chargeColour",
                charges
                    .as_ref()
                    .map(|c| Rgb::of_charge(c.charge(id), FULL_CHARGE).css())
                    .into(),
            ),
        ])
    }));
    let bonds = Json::array(molecule.bonds().map(|bond| {
        let (a, b) = bond.atoms();
        Json::object([
            ("a", a.index().into()),
            ("b", b.index().into()),
            ("order", bond.order().valence().into()),
            ("aromatic", bond.is_aromatic().into()),
        ])
    }));

    let outside = surface(conformer, WATER, DOTS);
    let area: f64 = outside.iter().map(|dot| dot.area).sum();
    let field = charges.as_ref().map(|charges| {
        let potentials: Vec<f64> = outside
            .iter()
            .map(|dot| charges.potential_at(dot.at))
            .collect();
        // Coloured against the strongest there is, so a molecule with
        // little charge anywhere still shows where it has most.
        let strongest = potentials.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let dots = outside.iter().zip(&potentials).map(|(dot, &potential)| {
            Json::object([
                ("x", dot.at.x.into()),
                ("y", dot.at.y.into()),
                ("z", dot.at.z.into()),
                ("atom", dot.atom.index().into()),
                ("potential", potential.into()),
                (
                    "colour",
                    Rgb::of_charge(potential, strongest.max(f64::MIN_POSITIVE))
                        .css()
                        .into(),
                ),
            ])
        });
        Json::object([
            ("probe", WATER.into()),
            ("strongest", strongest.into()),
            ("dots", Json::array(dots)),
        ])
    });
    let energy = all_atom
        .and_then(|all_atom| Uff::assign(all_atom).ok())
        .map(|uff| uff.energy(facing.as_slice()));
    let net: i32 = molecule.atoms().map(|atom| i32::from(atom.charge)).sum();
    let dipole = charges
        .as_ref()
        .filter(|_| net == 0)
        .map(|charges| charges.dipole().length() * DEBYE);
    let (low, high) = facing.bounds().unwrap_or_default();
    let size: [f64; 3] = (high - low).into();

    Ok(Json::object([
        ("ok", true.into()),
        ("id", component.id().into()),
        ("name", component.name().into()),
        ("formula", Formula::of(molecule).to_string().into()),
        (
            "coordinates",
            match coordinates {
                Coordinates::Ideal => "ideal",
                Coordinates::Model => "model",
            }
            .into(),
        ),
        (
            "hydrogensAdded",
            (molecule.len() - component.molecule().len()).into(),
        ),
        ("atoms", atoms),
        ("bonds", bonds),
        ("size", Json::array(size)),
        ("surfaceArea", area.into()),
        ("charge", net.into()),
        ("dipole", dipole.into()),
        ("energy", energy.into()),
        ("field", field.into()),
    ]))
}

#[cfg(test)]
mod tests {
    use super::*;

    const ALANINE: &str = include_str!("../../parse/tests/data/ALA.cif");

    #[test]
    fn a_component_is_given_with_places_bonds_and_a_field() {
        let report = shape(ALANINE).to_string();
        assert!(
            report.starts_with(
                r#"{"ok":true,"id":"ALA","name":"ALANINE","formula":"C3H7NO2","coordinates":"ideal","hydrogensAdded":0,"atoms":[{"index":0,"name":"N","symbol":"N","x":"#
            ),
            "{report}"
        );
        assert_eq!(report.matches(r#""symbol":"#).count(), 13);
        assert_eq!(report.matches(r#""order":"#).count(), 12);
        assert_eq!(report.matches(r#""order":2"#).count(), 1);
        assert!(report.contains(r#""charge":0,"dipole":1."#), "{report}");
        // Dots where water can be, each with the potential there.
        assert!(report.matches(r#""potential":"#).count() > 100);
        assert!(report.contains(r#""potential":-"#) && report.contains(r#""potential":"#));
        assert!(!report.contains("null"), "{report}");
    }

    #[test]
    fn what_is_not_a_component_is_an_error() {
        assert_eq!(
            shape("").to_string(),
            r#"{"ok":false,"error":"there is no component in this file"}"#
        );
        let report = shape("data_nothing\n#\n").to_string();
        assert!(report.contains("no _chem_comp category"), "{report}");
        assert!(
            shape("CCO")
                .to_string()
                .starts_with(r#"{"ok":false,"error":""#)
        );
    }
}
