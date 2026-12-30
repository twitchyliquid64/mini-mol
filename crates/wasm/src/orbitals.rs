//! The electron density and the orbitals of a small molecule, for a web
//! page to draw as surfaces: [`Calculation`].
//!
//! A calculation runs Hartree–Fock once. Each call of
//! [`Calculation::surface`] then samples the density, the spin density or
//! one orbital on a lattice and makes the triangles of its surface. A new
//! level or a new orbital does not run Hartree–Fock again.

use std::collections::HashMap;

use mm_draw::Rgb;
use mm_qm::{
    Calculated, CalculationError, CcOptions, Core, Correlation, E_ANGSTROM_IN_DEBYE,
    HARTREE_IN_KCAL_PER_MOL, HartreeFock, HfOptions, IncludedBasis, Integrals, Method,
    MethodChoice, Multiplicity, Spin, System, Triples,
};
use mm_sim::{self as sim, Uff, minimise};
use mm_space::{Lattice, Mesh, Point3, Volume, isosurface};

use crate::Json;
use crate::relax::{Guess, bonds, failed, guess};

/// The largest number of Cartesian functions of a calculation. The stored
/// two-electron integrals of 100 functions need about 100 MB, and the
/// calculation takes some seconds. A spherical basis set has fewer basis
/// functions than Cartesian functions, but the two-electron integrals are
/// over the Cartesian functions.
pub const MAX_FUNCTIONS: usize = 100;

/// The largest number of basis functions of a coupled-cluster calculation
/// with the restricted method. The method keeps the integrals over four
/// empty orbitals, and WebAssembly runs it on one thread. CCSD(T) of
/// butane in 6-31G*, which has 80 basis functions, takes about 30 seconds
/// and about 300 MB.
pub const MAX_CLUSTER_FUNCTIONS: usize = 80;

/// The largest number of basis functions of a coupled-cluster calculation
/// with the unrestricted method. Its tensors are over spin orbitals, so
/// they take 16 times the memory of those of the restricted method.
/// CCSD(T) of the ethyl radical in 6-31G*, which has 40 basis functions,
/// takes about 20 seconds.
pub const MAX_UNRESTRICTED_CLUSTER_FUNCTIONS: usize = 40;

/// The distance from the atoms to the faces of the lattice, in ångströms.
/// The density and the orbitals at this distance are below the usual
/// levels of a surface.
const MARGIN: f64 = 3.5;

/// The smallest spacing of the lattice, in ångströms. A smaller spacing
/// gives too many points for a web page.
pub const MIN_SPACING: f64 = 0.1;

/// The magnitude of partial charge that gives an atom the most saturated
/// charge colour.
const FULL_CHARGE: f64 = 0.5;

/// The spacing of the lattice on which [`Calculation`] calculates the
/// electrostatic potential for a surface, in ångströms.
const POTENTIAL_SPACING: f64 = 0.3;

/// The number of decimal places of the coordinates and normals of a mesh in
/// the JSON. 10⁻⁴ Å is much less than a pixel.
const PLACES: f64 = 1e4;

/// Returns the basis set with the code `code`: the index of the basis set
/// in [`IncludedBasis::ALL`]. The codes are 0 for STO-3G, 1 for 6-31G, 2
/// for 6-31G*, 3 for cc-pVDZ, 4 for def2-TZVP and 5 for cc-pVTZ. Returns
/// `None` for any other code.
pub fn basis_from_code(code: u32) -> Option<IncludedBasis> {
    usize::try_from(code)
        .ok()
        .and_then(|code| IncludedBasis::ALL.get(code).copied())
}

/// The values that a surface of the density has at its vertices, in
/// addition to the positions and the normals.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Shading {
    /// No other values.
    Plain,
    /// The electrostatic potential at each vertex.
    Potential,
}

/// The field of a surface.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Field {
    /// The electron density.
    Density(Shading),
    /// The spin density: the density of the alpha electrons minus the
    /// density of the beta electrons.
    SpinDensity,
    /// The orbital of the spin with this index, in the order of the
    /// orbital energies of that spin.
    Orbital(Spin, usize),
}

impl Field {
    /// Returns the field with the code `code`: −1 for the density, −2 for
    /// the density with the electrostatic potential at each vertex, −3 for
    /// the spin density, and the index of an orbital for 0 or more. `spin`
    /// selects the orbitals of an orbital: 0 for alpha and 1 for beta.
    /// Returns `None` for any other code, or for a `spin` other than 0 or
    /// 1.
    pub fn from_code(code: i32, spin: u32) -> Option<Field> {
        let spin = match spin {
            0 => Spin::Alpha,
            1 => Spin::Beta,
            _ => return None,
        };
        match code {
            -1 => Some(Field::Density(Shading::Plain)),
            -2 => Some(Field::Density(Shading::Potential)),
            -3 => Some(Field::SpinDensity),
            index => usize::try_from(index)
                .ok()
                .map(|index| Field::Orbital(spin, index)),
        }
    }
}

/// Returns the correlation method with the code `code`: 0 for none, 1 for
/// MP2, 3 for CCSD and 5 for CCSD(T), each with the frozen core. The next
/// code of each method, 2, 4 or 6, is the method with all electrons.
/// Returns `None` for any other code.
pub fn correlation_from_code(code: u32) -> Option<Correlation> {
    let cluster = |core, triples| {
        Correlation::CoupledCluster(CcOptions {
            core,
            triples,
            ..CcOptions::default()
        })
    };
    match code {
        0 => Some(Correlation::None),
        1 => Some(Correlation::Mp2(Core::Frozen)),
        2 => Some(Correlation::Mp2(Core::All)),
        3 => Some(cluster(Core::Frozen, Triples::None)),
        4 => Some(cluster(Core::All, Triples::None)),
        5 => Some(cluster(Core::Frozen, Triples::Perturbative)),
        6 => Some(cluster(Core::All, Triples::Perturbative)),
        _ => None,
    }
}

/// Returns the method choice with the code `code`: 0 for
/// [`MethodChoice::Automatic`] and 1 for [`MethodChoice::Unrestricted`].
/// Returns `None` for any other code.
pub fn method_from_code(code: u32) -> Option<MethodChoice> {
    match code {
        0 => Some(MethodChoice::Automatic),
        1 => Some(MethodChoice::Unrestricted),
        _ => None,
    }
}

/// A Hartree–Fock calculation of a molecule from SMILES. It keeps its
/// result, so that [`surface`](Self::surface) can make surfaces of the
/// density and of each orbital.
#[derive(Debug, Clone)]
pub struct Calculation {
    found: HartreeFock,
    /// The position of each atom, in the order of the atoms.
    positions: Vec<Point3>,
}

impl Calculation {
    /// Parses `input`, a SMILES string with an optional name after it, and
    /// runs a Hartree–Fock calculation with `options`: the basis set, the
    /// spin multiplicity, and optionally MP2 or the coupled-cluster method.
    /// A singlet uses the restricted
    /// method and every other multiplicity uses the unrestricted method.
    ///
    /// The positions of the atoms come from a 3D guess, minimised with the
    /// Universal Force Field. Hartree–Fock has no forces, so it does not
    /// change the positions. The positions are rotated so that a view along
    /// z shows the largest projection of the molecule.
    ///
    /// The return value is the calculation and a JSON object that
    /// describes it: the atoms with their positions, Mulliken charges and
    /// spin populations, the bonds, the energy, the method and the
    /// multiplicity, ⟨S²⟩, the energy of each orbital, the number of
    /// occupied orbitals, the number of basis functions, and the dipole.
    /// `orbitals` and `occupied` are those of the alpha electrons. `beta`
    /// has those of the beta electrons for the unrestricted method, and is
    /// null for the restricted method. `mp2` has the MP2 energy and its
    /// parts, or is null without MP2. `coupledCluster` has the energies of
    /// CCSD or CCSD(T), or is null without the coupled-cluster method.
    /// `js/mini-mol.d.ts` declares the type of the object.
    ///
    /// # Errors
    ///
    /// Returns a JSON object with `ok` set to `false`. If `input` is not
    /// SMILES, the object is the same as the error report of
    /// [`describe`](crate::describe). Otherwise, `error` has only a
    /// `message`. The reasons are:
    ///
    /// - the 3D guess or the force field fails;
    /// - the basis set does not cover an element;
    /// - the molecule has more than [`MAX_FUNCTIONS`] basis functions;
    /// - the options ask for the coupled-cluster method, and the molecule
    ///   has more than [`MAX_CLUSTER_FUNCTIONS`] basis functions with the
    ///   restricted method or more than
    ///   [`MAX_UNRESTRICTED_CLUSTER_FUNCTIONS`] with the unrestricted
    ///   method;
    /// - the amplitudes of the coupled-cluster method do not converge;
    /// - the number of electrons cannot have the multiplicity.
    ///
    /// `multiplicity` is the spin multiplicity, or `None` for the lowest.
    pub fn start(
        input: &str,
        multiplicity: Option<Multiplicity>,
        options: HfOptions,
    ) -> Result<(Calculation, Json), Json> {
        let input = input.trim();
        let failed = |message: String| failed(input, message);
        let Guess {
            name,
            stated,
            with_hydrogens,
        } = guess(input)?;
        let molecule = with_hydrogens.molecule();
        let uff = Uff::assign(with_hydrogens.all_atom()).map_err(|e| failed(e.to_string()))?;
        let settled = minimise(uff, with_hydrogens.positions(), sim::Limits::default())
            .map_err(|e| failed(format!("the force field failed: {e}")))?;
        let facing = settled
            .positions
            .moved(&settled.positions.broadside())
            .map_err(|e| failed(e.to_string()))?;
        let all_atom = with_hydrogens
            .all_atom()
            .with_positions(&facing)
            .map_err(|e| failed(format!("the force field changed the stereo: {e}")))?;

        let basis = options.basis.basis_set();
        let system = System::new(all_atom).and_then(|system| match multiplicity {
            Some(multiplicity) => system.with_multiplicity(multiplicity),
            None => Ok(system),
        });
        let calculation = system
            .and_then(|system| mm_qm::Calculation::new(system, &options))
            .map_err(|e| failed(e.to_string()))?;
        let integrals = calculation.integrals();
        let (functions, cartesian) = (integrals.size(), integrals.cartesian_size());
        if cartesian > MAX_FUNCTIONS {
            let count = if cartesian == functions {
                format!("{functions} basis functions")
            } else {
                format!("{functions} basis functions ({cartesian} Cartesian functions)")
            };
            return Err(failed(format!(
                "the molecule has {count} in {}, and the limit is {MAX_FUNCTIONS}: try a \
                 smaller molecule or a smaller basis set",
                basis.name()
            )));
        }
        if let Correlation::CoupledCluster(_) = options.correlation {
            let (limit, method) = match calculation.method() {
                Method::Restricted => (MAX_CLUSTER_FUNCTIONS, "restricted"),
                Method::Unrestricted => (MAX_UNRESTRICTED_CLUSTER_FUNCTIONS, "unrestricted"),
            };
            if functions > limit {
                return Err(failed(format!(
                    "the molecule has {functions} basis functions in {}, and the limit of the \
                     coupled-cluster method with the {method} method is {limit}: try a smaller \
                     molecule or a smaller basis set",
                    basis.name()
                )));
            }
        }
        // A result that did not converge is reported with `converged`
        // set to `false`.
        let (calculated, converged) = match calculation.run() {
            Ok(calculated) => (calculated, true),
            Err(CalculationError::NotConverged(last)) => (*last, false),
            Err(e) => return Err(failed(e.to_string())),
        };
        let total = calculated.energy();
        let Calculated {
            hartree_fock: found,
            correlation,
        } = calculated;
        let mp2 = correlation.mp2().map_or(Json::Null, |mp2| {
            Json::object([
                ("energy", total.into()),
                ("correlation", mp2.correlation.into()),
                ("sameSpin", mp2.same_spin.into()),
                ("oppositeSpin", mp2.opposite_spin.into()),
                ("scaled", mp2.scaled().into()),
                ("frozen", mp2.frozen.into()),
            ])
        });
        let cluster = correlation.coupled_cluster().map_or(Json::Null, |cluster| {
            Json::object([
                ("energy", total.into()),
                ("correlation", cluster.correlation().into()),
                ("mp2", cluster.mp2.into()),
                ("ccsd", cluster.ccsd.into()),
                ("triples", cluster.triples.map_or(Json::Null, Json::from)),
                ("t1Diagnostic", cluster.t1_diagnostic.into()),
                ("rounds", cluster.rounds.into()),
                ("frozen", cluster.frozen.into()),
            ])
        });

        let charges = found.mulliken_charges();
        let spins = found.mulliken_spins();
        let positions: Vec<Point3> = facing.as_slice().to_vec();
        let atoms = Json::array(molecule.atoms().map(|atom| {
            let id = atom.id();
            let element = all_atom.element(id);
            let at = positions[id.index()];
            let charge = charges[id];
            Json::object([
                ("index", id.index().into()),
                ("symbol", atom.symbol().into()),
                ("x", at.x.into()),
                ("y", at.y.into()),
                ("z", at.z.into()),
                ("radius", element.van_der_waals_radius().into()),
                ("colour", Rgb::of(element).css().into()),
                ("charge", charge.into()),
                (
                    "chargeColour",
                    Rgb::of_charge(charge, FULL_CHARGE).css().into(),
                ),
                ("added", (id.index() >= stated).into()),
                ("spin", spins[id].into()),
            ])
        }));
        let alpha = found.orbitals(Spin::Alpha);
        let (method, beta) = match found.method() {
            Method::Restricted => ("restricted", Json::Null),
            Method::Unrestricted => {
                let beta = found.orbitals(Spin::Beta);
                let beta = Json::object([
                    ("occupied", beta.occupied.into()),
                    ("orbitals", Json::array(beta.energies.iter().copied())),
                ]);
                ("unrestricted", beta)
            }
        };
        let total: i32 = molecule.atoms().map(|atom| i32::from(atom.charge)).sum();
        // The dipole of an ion depends on the origin, so the report gives
        // it only for a neutral molecule.
        let dipole = match total {
            0 => Json::from(found.dipole().length() * E_ANGSTROM_IN_DEBYE),
            _ => Json::Null,
        };
        let report = Json::object([
            ("ok", true.into()),
            ("input", input.into()),
            ("name", name.into()),
            ("formula", molecule.formula().to_string().into()),
            ("charge", total.into()),
            ("basis", basis.name().into()),
            ("functions", functions.into()),
            ("energy", found.energy.into()),
            ("converged", converged.into()),
            ("rounds", found.rounds.into()),
            ("method", method.into()),
            ("multiplicity", found.system().multiplicity().get().into()),
            ("spinSquared", found.spin_squared().into()),
            ("occupied", alpha.occupied.into()),
            ("orbitals", Json::array(alpha.energies.iter().copied())),
            ("beta", beta),
            ("mp2", mp2),
            ("coupledCluster", cluster),
            ("dipole", dipole),
            ("atoms", atoms),
            ("bonds", bonds(molecule)),
        ]);
        Ok((Calculation { found, positions }, report))
    }

    /// Returns the surfaces where `field` has the value `level`, as JSON.
    ///
    /// The values of the field are sampled on a lattice with a distance of
    /// `spacing` Å between its points, to 3.5 Å from the atoms. The level
    /// of the density and of the spin density is in electrons per cubic
    /// bohr. A density level of 0.002 gives the usual surface of a
    /// molecule. The level of an orbital is in bohr^−3/2. The usual level
    /// is 0.05.
    ///
    /// The object has `meshes`: one for the density, and two for an
    /// orbital or the spin density. Each mesh has the `sign` of the values
    /// inside it (1 or −1), and three flat arrays: `positions` (x, y and z
    /// of each vertex, in ångströms), `normals` (a unit vector out of the
    /// surface at each vertex) and `triangles` (three indices of vertices
    /// for each triangle, counter-clockwise when you look at the outside).
    /// A mesh can be empty.
    ///
    /// For [`Shading::Potential`], the mesh of the density also has
    /// `potential`: the electrostatic potential at each vertex, in
    /// kcal/mol for a unit positive charge. The object then has
    /// `strongest`, the largest magnitude of these values. Otherwise
    /// `potential` and `strongest` are null.
    ///
    /// # Errors
    ///
    /// Returns a message if:
    ///
    /// - the calculation has no orbital with the index of `field`;
    /// - `level` is not a positive finite number;
    /// - `spacing` is not a finite number of at least [`MIN_SPACING`].
    pub fn surface(&self, field: Field, level: f64, spacing: f64) -> Result<Json, String> {
        if !(level.is_finite() && level > 0.0) {
            return Err(format!("the level {level} is not a positive number"));
        }
        if !(spacing.is_finite() && spacing >= MIN_SPACING) {
            return Err(format!(
                "the spacing {spacing} is not a number of at least {MIN_SPACING} Å"
            ));
        }
        let orbitals = self.found.orbitals(Spin::Alpha).energies.len();
        if let Field::Orbital(_, index) = field
            && index >= orbitals
        {
            return Err(format!(
                "there is no orbital {index}: the orbitals are 0 to {}",
                orbitals - 1
            ));
        }
        let lattice = Lattice::around(self.positions.iter().copied(), MARGIN, spacing)
            .map_err(|e| e.to_string())?;
        let meshes = match field {
            Field::Density(shading) => {
                let volume = Volume::of(lattice, |point| self.found.density_at(point));
                let mesh = isosurface(&volume, level).map_err(|e| e.to_string())?;
                let potential = match shading {
                    Shading::Plain => None,
                    Shading::Potential => Some(self.potentials(mesh.vertices())),
                };
                vec![(1, mesh, potential)]
            }
            Field::SpinDensity => {
                let positive = Volume::of(lattice, |point| self.found.spin_density_at(point));
                both_signs(&positive, level)?
            }
            Field::Orbital(spin, index) => {
                let positive = Volume::of(lattice, |point| {
                    self.found
                        .orbital_at(spin, index, point)
                        .expect("the index is less than the number of orbitals")
                });
                both_signs(&positive, level)?
            }
        };
        let strongest = meshes
            .iter()
            .filter_map(|(_, _, potential)| potential.as_ref())
            .flatten()
            .map(|value| value.abs())
            .reduce(f64::max);
        let (kind, orbital, spin) = match field {
            Field::Density(_) => ("density", Json::Null, Json::Null),
            Field::SpinDensity => ("spin density", Json::Null, Json::Null),
            Field::Orbital(spin, index) => ("orbital", index.into(), spin_name(spin).into()),
        };
        Ok(Json::object([
            ("ok", true.into()),
            ("field", kind.into()),
            ("orbital", orbital),
            ("spin", spin),
            ("level", level.into()),
            ("spacing", spacing.into()),
            ("points", lattice.len().into()),
            ("strongest", strongest.into()),
            (
                "meshes",
                Json::array(
                    meshes.iter().map(|(sign, mesh, potential)| {
                        mesh_json(*sign, mesh, potential.as_deref())
                    }),
                ),
            ),
        ]))
    }
}

/// Returns the name of `spin` in the JSON: `alpha` or `beta`.
fn spin_name(spin: Spin) -> &'static str {
    match spin {
        Spin::Alpha => "alpha",
        Spin::Beta => "beta",
    }
}

/// A surface: the sign of the values inside it, its mesh, and the
/// potential at each vertex, if the surface has one.
type SignedMesh = (i32, Mesh, Option<Vec<f64>>);

/// Returns a volume with the negative of each value of `volume`.
fn negated(volume: &Volume) -> Volume {
    let mut values = volume.values().iter();
    Volume::of(*volume.lattice(), |_| {
        -values
            .next()
            .expect("`Volume::of` visits the points in the order of `Volume::values`")
    })
}

/// Returns the two surfaces of a field with both signs at `level`: the
/// surface of the positive values with the sign 1, and the surface of the
/// negative values with the sign −1. Neither has a potential.
fn both_signs(positive: &Volume, level: f64) -> Result<Vec<SignedMesh>, String> {
    let surface = |volume: &Volume| isosurface(volume, level).map_err(|e| e.to_string());
    Ok(vec![
        (1, surface(positive)?, None),
        (-1, surface(&negated(positive))?, None),
    ])
}

impl Calculation {
    /// Returns the electrostatic potential at each of `points`, in
    /// kcal/mol for a unit positive charge.
    ///
    /// The exact potential costs an integral over each pair of basis
    /// functions, which is too slow for each vertex of a surface. The
    /// potential is smooth on the surface of the density, so this function
    /// calculates it at the corners of the cubes of a coarse lattice that
    /// contain the points, and interpolates linearly along each axis
    /// (trilinear interpolation). Adjacent points share corners, so each
    /// corner is calculated once.
    fn potentials(&self, points: &[Point3]) -> Vec<f64> {
        let mut corners: HashMap<[i64; 3], f64> = HashMap::new();
        let mut at = |corner: [i64; 3]| {
            *corners.entry(corner).or_insert_with(|| {
                let [x, y, z] = corner.map(|i| i as f64 * POTENTIAL_SPACING);
                self.found.potential_at(Point3::new(x, y, z)) * HARTREE_IN_KCAL_PER_MOL
            })
        };
        points
            .iter()
            .map(|&point| {
                let scaled = <[f64; 3]>::from(point).map(|x| x / POTENTIAL_SPACING);
                let low = scaled.map(|x| x.floor() as i64);
                let fraction = [0, 1, 2].map(|k| scaled[k] - low[k] as f64);
                (0..8)
                    .map(|bits: usize| {
                        let corner = [0, 1, 2].map(|k| low[k] + ((bits >> k) & 1) as i64);
                        let weight: f64 = [0, 1, 2]
                            .map(|k| match (bits >> k) & 1 {
                                1 => fraction[k],
                                _ => 1.0 - fraction[k],
                            })
                            .iter()
                            .product();
                        weight * at(corner)
                    })
                    .sum()
            })
            .collect()
    }
}

/// Returns `mesh` as JSON, with `sign` the sign of the values inside it
/// and `potential` the electrostatic potential at each vertex, if there is
/// one.
fn mesh_json(sign: i32, mesh: &Mesh, potential: Option<&[f64]>) -> Json {
    let rounded = |x: f64| (x * PLACES).round() / PLACES;
    let positions = mesh.vertices().iter().flat_map(|vertex| {
        let [x, y, z]: [f64; 3] = (*vertex).into();
        [x, y, z].map(rounded)
    });
    let normals = mesh.normals().iter().flat_map(|normal| {
        let [x, y, z]: [f64; 3] = normal.vector().into();
        [x, y, z].map(rounded)
    });
    let triangles = mesh.triangles().iter().flatten().copied();
    Json::object([
        ("sign", sign.into()),
        ("positions", Json::array(positions)),
        ("normals", Json::array(normals)),
        ("triangles", Json::array(triangles)),
        (
            "potential",
            potential
                .map(|values| {
                    Json::array(values.iter().map(|value| (value * 100.0).round() / 100.0))
                })
                .unwrap_or(Json::Null),
        ),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;
    use mm_qm::Multiplicity;

    /// Returns the member `key` of the object `json`.
    fn member<'a>(json: &'a Json, key: &str) -> &'a Json {
        match json {
            Json::Object(members) => {
                &members
                    .iter()
                    .find(|(name, _)| *name == key)
                    .unwrap_or_else(|| panic!("no member {key} in {json}"))
                    .1
            }
            other => panic!("not an object: {other}"),
        }
    }

    fn items(json: &Json) -> &[Json] {
        match json {
            Json::Array(items) => items,
            other => panic!("not an array: {other}"),
        }
    }

    fn number(json: &Json) -> f64 {
        match json {
            Json::Number(value) => *value,
            other => panic!("not a number: {other}"),
        }
    }

    fn message(report: &Json) -> String {
        member(member(report, "error"), "message").to_string()
    }

    fn water() -> Calculation {
        Calculation::start("O water", None, HfOptions::default())
            .unwrap()
            .0
    }

    #[test]
    fn the_report_of_water_has_the_atoms_orbitals_and_energy() {
        let (_, report) = Calculation::start("O water", None, HfOptions::default()).unwrap();
        assert_eq!(member(&report, "basis"), &Json::from("STO-3G"));
        assert_eq!(member(&report, "functions"), &Json::from(7));
        assert_eq!(member(&report, "occupied"), &Json::from(5));
        assert_eq!(items(member(&report, "orbitals")).len(), 7);
        let Json::Number(energy) = member(&report, "energy") else {
            panic!("{report}")
        };
        // The UFF geometry differs a little from the reference geometry.
        assert!((energy - -74.96).abs() < 0.05, "{energy}");
        let atoms = items(member(&report, "atoms"));
        assert_eq!(atoms.len(), 3);
        let added: Vec<&Json> = atoms.iter().map(|atom| member(atom, "added")).collect();
        assert_eq!(added, [&Json::from(false), &true.into(), &true.into()]);
        assert_eq!(items(member(&report, "bonds")).len(), 2);
        assert_eq!(member(&report, "name"), &Json::from("water"));
    }

    #[test]
    fn a_molecule_with_too_many_basis_functions_is_refused() {
        // Benzene in 6-31G* has 6 × 15 + 6 × 2 = 102 functions.
        let report = Calculation::start(
            "c1ccccc1",
            None,
            HfOptions {
                basis: IncludedBasis::Pople631gStar.into(),
                ..HfOptions::default()
            },
        )
        .unwrap_err();
        assert!(message(&report).contains("102 basis functions"), "{report}");
        assert!(Calculation::start("c1ccccc1", None, HfOptions::default()).is_ok());
        // Ethane in def2-TZVP has 2 × 31 + 6 × 6 = 98 spherical functions.
        // The limit applies to its 2 × 36 + 6 × 6 = 108 Cartesian functions.
        let report = Calculation::start(
            "CC",
            None,
            HfOptions {
                basis: IncludedBasis::Def2Tzvp.into(),
                ..HfOptions::default()
            },
        )
        .unwrap_err();
        assert!(
            message(&report).contains("98 basis functions (108 Cartesian functions)"),
            "{report}"
        );
    }

    #[test]
    fn text_that_is_not_smiles_is_refused() {
        let text = Calculation::start("C(", None, HfOptions::default()).unwrap_err();
        assert!(text.to_string().contains(r#""offset":"#), "{text}");
    }

    #[test]
    fn the_density_has_one_mesh_with_arrays_of_matching_sizes() {
        let surface = water()
            .surface(Field::Density(Shading::Plain), 0.002, 0.3)
            .unwrap();
        let meshes = items(member(&surface, "meshes"));
        assert_eq!(meshes.len(), 1);
        let mesh = &meshes[0];
        assert_eq!(member(mesh, "sign"), &Json::from(1));
        let [positions, normals, triangles] =
            ["positions", "normals", "triangles"].map(|key| items(member(mesh, key)).len());
        assert!(triangles > 0 && triangles % 3 == 0);
        assert!(positions > 0 && positions % 3 == 0);
        assert_eq!(positions, normals);
    }

    #[test]
    fn the_potential_on_the_density_of_water_is_negative_at_the_oxygen() {
        let water = water();
        let surface = water
            .surface(Field::Density(Shading::Potential), 0.002, 0.3)
            .unwrap();
        let mesh = &items(member(&surface, "meshes"))[0];
        let positions: Vec<f64> = items(member(mesh, "positions"))
            .iter()
            .map(number)
            .collect();
        let potential: Vec<f64> = items(member(mesh, "potential"))
            .iter()
            .map(number)
            .collect();
        assert_eq!(positions.len(), 3 * potential.len());
        // The vertex nearest to each atom. The oxygen is the first atom.
        let nearest = |atom: Point3| {
            positions
                .chunks(3)
                .zip(&potential)
                .min_by(|(a, _), (b, _)| {
                    let distance = |p: &[f64]| atom.distance(Point3::new(p[0], p[1], p[2]));
                    distance(a).total_cmp(&distance(b))
                })
                .map(|(_, &value)| value)
                .unwrap()
        };
        assert!(nearest(water.positions[0]) < -10.0);
        assert!(nearest(water.positions[1]) > 10.0);
        let strongest = number(member(&surface, "strongest"));
        let largest = potential.iter().map(|v| v.abs()).fold(0.0, f64::max);
        assert!((strongest - largest).abs() < 0.01);

        let plain = water
            .surface(Field::Density(Shading::Plain), 0.002, 0.3)
            .unwrap();
        assert_eq!(member(&plain, "strongest"), &Json::Null);
    }

    #[test]
    fn the_interpolated_potential_agrees_with_the_exact_potential() {
        let water = water();
        let lattice = Lattice::around(water.positions.iter().copied(), MARGIN, 0.2).unwrap();
        let volume = Volume::of(lattice, |point| water.found.density_at(point));
        let mesh = isosurface(&volume, 0.002).unwrap();
        let interpolated = water.potentials(mesh.vertices());
        let worst = mesh
            .vertices()
            .iter()
            .zip(&interpolated)
            .map(|(&vertex, value)| {
                (water.found.potential_at(vertex) * HARTREE_IN_KCAL_PER_MOL - value).abs()
            })
            .fold(0.0, f64::max);
        // The potential on the surface is from about −48 to +38 kcal/mol.
        assert!(worst < 2.0, "{worst}");
    }

    #[test]
    fn the_homo_of_water_has_a_positive_and_a_negative_lobe() {
        // The HOMO is the lone pair of the oxygen, perpendicular to the
        // plane of the molecule.
        let surface = water()
            .surface(Field::Orbital(Spin::Alpha, 4), 0.05, 0.3)
            .unwrap();
        let meshes = items(member(&surface, "meshes"));
        let signs: Vec<&Json> = meshes.iter().map(|mesh| member(mesh, "sign")).collect();
        assert_eq!(signs, [&Json::from(1), &Json::from(-1)]);
        assert!(
            meshes
                .iter()
                .all(|mesh| !items(member(mesh, "triangles")).is_empty())
        );
    }

    #[test]
    fn surface_rejects_values_that_are_not_valid() {
        let water = water();
        let error = water
            .surface(Field::Orbital(Spin::Alpha, 7), 0.05, 0.3)
            .unwrap_err();
        assert!(error.contains("0 to 6"), "{error}");
        assert!(
            water
                .surface(Field::Density(Shading::Plain), 0.0, 0.3)
                .is_err()
        );
        assert!(
            water
                .surface(Field::Density(Shading::Plain), 0.002, 0.05)
                .is_err()
        );
        assert!(
            water
                .surface(Field::Density(Shading::Plain), 0.002, f64::NAN)
                .is_err()
        );
    }

    #[test]
    fn the_codes_of_the_basis_sets_and_the_fields() {
        assert_eq!(basis_from_code(2), Some(IncludedBasis::Pople631gStar));
        assert_eq!(basis_from_code(5), Some(IncludedBasis::CcPvtz));
        assert_eq!(basis_from_code(6), None);
        assert_eq!(
            Field::from_code(-1, 0),
            Some(Field::Density(Shading::Plain))
        );
        assert_eq!(
            Field::from_code(-2, 0),
            Some(Field::Density(Shading::Potential))
        );
        assert_eq!(Field::from_code(4, 0), Some(Field::Orbital(Spin::Alpha, 4)));
        assert_eq!(Field::from_code(4, 1), Some(Field::Orbital(Spin::Beta, 4)));
        assert_eq!(Field::from_code(-3, 1), Some(Field::SpinDensity));
        assert_eq!(Field::from_code(-4, 0), None);
        assert_eq!(Field::from_code(0, 2), None);
    }

    #[test]
    fn a_radical_has_a_doublet_and_the_orbitals_of_each_spin() {
        let (methyl, report) =
            Calculation::start("[CH3] methyl", None, HfOptions::default()).unwrap();
        assert_eq!(member(&report, "method"), &Json::from("unrestricted"));
        assert_eq!(member(&report, "multiplicity"), &Json::from(2));
        let spin_squared = number(member(&report, "spinSquared"));
        assert!((0.75..0.8).contains(&spin_squared), "{spin_squared}");
        // Nine electrons: five alpha and four beta.
        let beta = member(&report, "beta");
        assert_eq!(member(&report, "occupied"), &Json::from(5));
        assert_eq!(member(beta, "occupied"), &Json::from(4));
        assert_eq!(items(member(beta, "orbitals")).len(), 8);
        // The unpaired electron is mostly on the carbon.
        let spins: Vec<f64> = items(member(&report, "atoms"))
            .iter()
            .map(|atom| number(member(atom, "spin")))
            .collect();
        assert!((spins.iter().sum::<f64>() - 1.0).abs() < 1e-6);
        assert!(spins[0] > 1.0, "{spins:?}");

        // The spin density of the methyl radical is mostly positive, on
        // the carbon.
        let surface = methyl.surface(Field::SpinDensity, 0.005, 0.3).unwrap();
        assert_eq!(member(&surface, "field"), &Json::from("spin density"));
        let meshes = items(member(&surface, "meshes"));
        assert_eq!(meshes.len(), 2);
        assert!(!items(member(&meshes[0], "triangles")).is_empty());
        let beta = methyl
            .surface(Field::Orbital(Spin::Beta, 3), 0.05, 0.3)
            .unwrap();
        assert_eq!(member(&beta, "spin"), &Json::from("beta"));
    }

    #[test]
    fn a_closed_shell_molecule_has_no_beta_orbitals_and_no_spin() {
        let (water, report) = Calculation::start("O water", None, HfOptions::default()).unwrap();
        assert_eq!(member(&report, "method"), &Json::from("restricted"));
        assert_eq!(member(&report, "beta"), &Json::Null);
        assert_eq!(number(member(&report, "spinSquared")), 0.0);
        // The spin density is zero everywhere, so it has no surface.
        let surface = water.surface(Field::SpinDensity, 0.005, 0.3).unwrap();
        let meshes = items(member(&surface, "meshes"));
        assert!(
            meshes
                .iter()
                .all(|mesh| items(member(mesh, "triangles")).is_empty())
        );
    }

    #[test]
    fn mp2_adds_the_correlation_energy_to_the_report() {
        let (_, plain) = Calculation::start("O water", None, HfOptions::default()).unwrap();
        assert_eq!(member(&plain, "mp2"), &Json::Null);
        let options = HfOptions {
            correlation: Correlation::Mp2(Core::Frozen),
            ..HfOptions::default()
        };
        let (_, report) = Calculation::start("O water", None, options.clone()).unwrap();
        let mp2 = member(&report, "mp2");
        let correlation = number(member(mp2, "correlation"));
        let parts = number(member(mp2, "sameSpin")) + number(member(mp2, "oppositeSpin"));
        assert!(correlation < 0.0 && (correlation - parts).abs() < 1e-12);
        let energy = number(member(&report, "energy"));
        assert!((number(member(mp2, "energy")) - energy - correlation).abs() < 1e-9);
        assert_eq!(member(mp2, "frozen"), &Json::from(1));
        // The radical uses the unrestricted method.
        let (_, radical) = Calculation::start("[CH3]", None, options).unwrap();
        assert!(number(member(member(&radical, "mp2"), "correlation")) < 0.0);
    }

    #[test]
    fn the_coupled_cluster_method_adds_its_energies_to_the_report() {
        let options = |code| HfOptions {
            correlation: correlation_from_code(code).unwrap(),
            ..HfOptions::default()
        };
        let (_, report) = Calculation::start("O water", None, options(5)).unwrap();
        assert_eq!(member(&report, "mp2"), &Json::Null);
        let cluster = member(&report, "coupledCluster");
        let (ccsd, triples) = (
            number(member(cluster, "ccsd")),
            number(member(cluster, "triples")),
        );
        assert!(ccsd < number(member(cluster, "mp2")) && triples < 0.0);
        let correlation = number(member(cluster, "correlation"));
        assert!((correlation - ccsd - triples).abs() < 1e-12);
        let energy = number(member(&report, "energy"));
        assert!((number(member(cluster, "energy")) - energy - correlation).abs() < 1e-9);
        assert_eq!(member(cluster, "frozen"), &Json::from(1));
        assert!(number(member(cluster, "t1Diagnostic")) > 0.0);

        // CCSD has no triples correction.
        let (_, report) = Calculation::start("O water", None, options(4)).unwrap();
        let cluster = member(&report, "coupledCluster");
        assert_eq!(member(cluster, "triples"), &Json::Null);
        assert_eq!(member(cluster, "frozen"), &Json::from(0));
        // The radical uses the unrestricted method.
        let (_, radical) = Calculation::start("[CH3]", None, options(5)).unwrap();
        assert!(number(member(member(&radical, "coupledCluster"), "triples")) < 0.0);
    }

    #[test]
    fn the_coupled_cluster_method_refuses_a_molecule_that_is_too_large() {
        let options = |code| HfOptions {
            basis: IncludedBasis::Pople631gStar.into(),
            correlation: correlation_from_code(code).unwrap(),
            ..HfOptions::default()
        };
        let message = |input: &str, code| {
            message(&Calculation::start(input, None, options(code)).unwrap_err())
        };
        // Pentane has 99 basis functions in 6-31G*, which is below the
        // limit of Hartree–Fock.
        let pentane = message("CCCCC", 5);
        assert!(
            pentane.contains(
                "99 basis functions in 6-31G*, and the limit of the coupled-cluster method \
                 with the restricted method is 80"
            ),
            "{pentane}"
        );
        // The propyl radical has 59 basis functions.
        let radical = message("CC[CH2]", 3);
        assert!(
            radical.contains(
                "59 basis functions in 6-31G*, and the limit of the coupled-cluster method \
                 with the unrestricted method is 40"
            ),
            "{radical}"
        );
        // Benzene has 102 basis functions, which is above the limit of
        // Hartree–Fock.
        let benzene = message("c1ccccc1", 5);
        assert!(benzene.contains("and the limit is 100"), "{benzene}");
    }

    #[test]
    fn the_codes_of_the_correlation_methods() {
        let cluster = |core, triples| {
            Correlation::CoupledCluster(CcOptions {
                core,
                triples,
                ..CcOptions::default()
            })
        };
        assert_eq!(correlation_from_code(0), Some(Correlation::None));
        assert_eq!(
            correlation_from_code(1),
            Some(Correlation::Mp2(Core::Frozen))
        );
        assert_eq!(correlation_from_code(2), Some(Correlation::Mp2(Core::All)));
        assert_eq!(
            correlation_from_code(3),
            Some(cluster(Core::Frozen, Triples::None))
        );
        assert_eq!(
            correlation_from_code(4),
            Some(cluster(Core::All, Triples::None))
        );
        assert_eq!(
            correlation_from_code(5),
            Some(cluster(Core::Frozen, Triples::Perturbative))
        );
        assert_eq!(
            correlation_from_code(6),
            Some(cluster(Core::All, Triples::Perturbative))
        );
        assert_eq!(correlation_from_code(7), None);
    }

    #[test]
    fn oxygen_can_be_a_triplet_but_methyl_cannot_be_a_singlet() {
        let (_, triplet) =
            Calculation::start("O=O oxygen", Multiplicity::new(3), HfOptions::default()).unwrap();
        let (_, singlet) = Calculation::start("O=O oxygen", None, HfOptions::default()).unwrap();
        assert_eq!(member(&triplet, "method"), &Json::from("unrestricted"));
        assert!(number(member(&triplet, "energy")) < number(member(&singlet, "energy")));
        let wrong =
            Calculation::start("[CH3]", Multiplicity::new(1), HfOptions::default()).unwrap_err();
        assert!(
            message(&wrong).contains("9 electrons cannot make a singlet"),
            "{wrong}"
        );
    }
}
