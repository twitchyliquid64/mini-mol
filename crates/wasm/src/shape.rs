//! A molecule with 3D coordinates as one [`Json`] value, for a web page to
//! draw: [`shape`].
//!
//! The web page builds and renders the scene. This module supplies the
//! position of every atom, the bonds, and the electrostatic potential of
//! the partial charges at dots on the surface of the molecule.

use mm_core::Formula;
use mm_draw::Rgb;
use mm_parse::ccd::{self, CoordinateSet};
use mm_sim::{PointCharges, Potential, Uff};
use mm_space::{AllAtom, WATER, add_hydrogens, surface};

use crate::Json;

/// The number of dots on the sphere of each atom, before the dots inside
/// other atoms are removed.
const DOTS: usize = 120;

/// The magnitude of partial charge that gives an atom the most saturated
/// charge colour.
const FULL_CHARGE: f64 = 0.5;

/// One elementary charge times one ångström, in debye.
const DEBYE: f64 = 4.803_204_27;

/// Parses `input`, a component of the PDB Chemical Component Dictionary in
/// CIF format, and returns its 3D coordinates and the properties calculated
/// from them.
///
/// The return value is a JSON object. If `ok` is `true`, the other members
/// describe the molecule. If `ok` is `false`, `error` gives the reason.
/// `js/mini-mol.d.ts` declares the type of the object for JavaScript.
///
/// The function reads the first component in the input. It uses the ideal
/// coordinates, or the model coordinates if the component has no ideal
/// coordinates. It aligns the principal axes of the molecule with the
/// coordinate axes
/// ([`Positions::broadside`](mm_space::Positions::broadside)): x to the
/// right, y up and z towards the viewer. If the component has implicit
/// hydrogens, the function makes them explicit and gives them positions
/// where possible.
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
    let (coordinates, conformer) = [CoordinateSet::Ideal, CoordinateSet::Model]
        .into_iter()
        .find_map(|set| Some((set, component.conformer(set).ok()?)))
        .ok_or_else(|| format!("{} has no coordinates for every atom", component.id()))?;

    // Make every hydrogen an atom if possible. Most components already
    // have all hydrogens as atoms.
    let added = match AllAtom::new(conformer) {
        Ok(_) => None,
        Err(_) => add_hydrogens(conformer).ok(),
    };
    let conformer = match &added {
        Some(added) => added.all_atom().conformer(),
        None => conformer,
    };
    let molecule = conformer.molecule();
    let facing = conformer
        .moved(&conformer.broadside())
        .map_err(|e| e.to_string())?;
    let conformer = facing.conformer();
    let all_atom = AllAtom::new(conformer).ok();

    // The field needs a position for the charge of every hydrogen.
    let charges = all_atom.map(PointCharges::gasteiger);
    let named = component.molecule().len();
    let atoms = Json::array(molecule.atoms().map(|atom| {
        let id = atom.id();
        let element = atom.element().expect("a conformer has no wildcard atom");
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
            ("symbol", atom.symbol().into()),
            ("x", at.x.into()),
            ("y", at.y.into()),
            ("z", at.z.into()),
            ("radius", element.van_der_waals_radius().into()),
            ("colour", Rgb::of(element).css().into()),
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
            ("aromatic", bond.is_stated_aromatic().into()),
        ])
    }));

    let outside = surface(conformer, WATER, DOTS);
    let area: f64 = outside.iter().map(|dot| dot.area).sum();
    let field = charges.as_ref().map(|charges| {
        let potentials: Vec<f64> = outside
            .iter()
            .map(|dot| charges.potential_at(dot.at))
            .collect();
        // Scale the colours to the strongest potential. Then a molecule with
        // little charge still shows where its charge is largest.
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
        .map(|mut uff| uff.energy(facing.as_slice()));
    let net: i32 = molecule.atoms().map(|atom| i32::from(atom.charge)).sum();
    let dipole = charges
        .as_ref()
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
                CoordinateSet::Ideal => "ideal",
                CoordinateSet::Model => "model",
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
    fn a_component_has_positions_bonds_and_a_field() {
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
        // Each dot on the solvent-accessible surface has a potential.
        assert!(report.matches(r#""potential":"#).count() > 100);
        // Some dots have a negative potential and some have a positive one.
        let signs: Vec<bool> = report
            .split(r#""potential":"#)
            .skip(1)
            .map(|rest| rest.starts_with('-'))
            .collect();
        assert!(signs.contains(&true) && signs.contains(&false), "{report}");
        assert!(!report.contains("null"), "{report}");
    }

    #[test]
    fn a_component_with_no_ideal_coordinates_uses_the_model_coordinates() {
        // Each atom row has 21 fields. Fields 15 to 17 are the ideal
        // coordinates. A `?` marks a value that is not given.
        let model_only: Vec<String> = ALANINE
            .lines()
            .map(|line| {
                let fields: Vec<&str> = line.split_whitespace().collect();
                if fields.len() == 21 && fields[0] == "ALA" {
                    fields
                        .iter()
                        .enumerate()
                        .map(|(i, field)| if (15..18).contains(&i) { "?" } else { field })
                        .collect::<Vec<_>>()
                        .join(" ")
                } else {
                    line.to_owned()
                }
            })
            .collect();
        let report = shape(&model_only.join("\n")).to_string();
        assert!(
            report.contains(
                r#""id":"ALA","name":"ALANINE","formula":"C3H7NO2","coordinates":"model""#
            ),
            "{report}"
        );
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
