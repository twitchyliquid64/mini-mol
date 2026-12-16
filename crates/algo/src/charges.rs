//! Gasteiger partial charges, calculated from electronegativity only:
//! [`partial_charges`].

use mm_core::{AtomMap, AtomRef, BondOrder, Element, Hybridisation, Molecule, UnknownHydrogens};

/// The number of charge-transfer iterations. Each iteration transfers half
/// as much as the previous one, so the charges converge to four decimal
/// places.
const ROUNDS: i32 = 12;

/// Calculates the partial charge of each atom of `mol`, in units of the
/// elementary charge.
///
/// Uses the method of Gasteiger and Marsili (*Tetrahedron* 1980, **36**,
/// 3219), which they named the partial equalisation of orbital
/// electronegativity.
///
/// Every atom starts with its formal charge. In each iteration, each bond
/// transfers a small amount of charge to the more electronegative of its
/// two atoms. The electronegativity of an atom increases as it loses
/// electrons and decreases as it gains them, so the difference decreases.
/// The charge of a carbon therefore depends on its environment: +0.08 in
/// fluoromethane and +0.38 in trifluoromethane.
///
/// The returned charge is that of the atom alone. The charge of an
/// implicit hydrogen ([`Atom::hydrogens`](mm_core::Atom::hydrogens)) is
/// calculated but not returned. The charges of a molecule with implicit
/// hydrogens therefore do not sum to its formal charge.
///
/// Only σ bonds are considered. No charge moves through a π system, so the
/// oxygen of an amide is no more negative than the oxygen of a ketone.
/// [`pi_systems`](crate::pi_systems) calculates the π part. There is one
/// exception: the charge of a carboxylate or a nitro group is first
/// divided equally between its oxygens.
///
/// The elements with parameters are H, B, C, N, O, F, Si, P, S, Cl, Br and
/// I. An atom of any other element keeps its formal charge and takes no
/// part in the transfers. A wildcard atom also keeps its formal charge and
/// takes no part in the transfers.
///
/// The parameters, the twelve iterations and the division between oxygens
/// are those of RDKit's `ComputeGasteigerCharges`. The charges agree with
/// RDKit to four decimal places for molecules where both assign the same
/// hybridisation to every atom.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the hydrogen count of an atom is
/// unknown. The charge of an atom depends on its hydrogens.
///
/// ```
/// use mm_algo::partial_charges;
///
/// let ethanol = mm_parse::smiles::molecule("CCO").unwrap();
/// let charges = partial_charges(&ethanol).unwrap();
/// let [methyl, methylene, oxygen] = charges.values() else { panic!() };
/// assert!(*oxygen < -0.3);
/// assert!(methylene > methyl);
/// ```
pub fn partial_charges(mol: &Molecule) -> Result<AtomMap<f64>, UnknownHydrogens> {
    mol.check_hydrogens()?;
    let start: AtomMap<f64> = mol.atoms().map(|atom| f64::from(atom.charge)).collect();
    Ok(partial_charges_from(mol, start))
}

/// Calculates the partial charges of `mol` as [`partial_charges`] does, but
/// each atom starts with its charge in `start`, not with its formal charge.
/// The hydrogen counts of `mol` must be known.
pub(crate) fn partial_charges_from(mol: &Molecule, start: AtomMap<f64>) -> AtomMap<f64> {
    let params: AtomMap<Option<Params>> = mol.atoms().map(parameters).collect();
    let hydrogens: AtomMap<f64> = mol
        .atoms()
        .map(|atom| f64::from(atom.hydrogens.expect("every count was checked")))
        .collect();
    let mut charge = start;
    share_between_oxygens(mol, &mut charge);
    // The charge on each counted hydrogen of an atom. All hydrogens of one
    // atom have the same charge.
    let mut on_hydrogen = AtomMap::new(mol, 0.0_f64);

    let mut damping = 1.0;
    for _ in 0..ROUNDS {
        damping *= 0.5;
        let mut moved = AtomMap::new(mol, 0.0_f64);
        let mut moved_hydrogen = AtomMap::new(mol, 0.0_f64);
        for bond in mol.bonds() {
            let (a, b) = bond.atoms();
            let (Some(pa), Some(pb)) = (params[a], params[b]) else {
                continue;
            };
            // Positive when electrons go from `b` to `a`.
            let shift = damping * transfer(pa, charge[a], pb, charge[b]);
            moved[a] -= shift;
            moved[b] += shift;
        }
        for atom in mol.atoms() {
            let id = atom.id();
            let Some(pa) = params[id] else { continue };
            if hydrogens[id] == 0.0 {
                continue;
            }
            let shift = damping * transfer(pa, charge[id], HYDROGEN, on_hydrogen[id]);
            moved[id] -= shift * hydrogens[id];
            moved_hydrogen[id] += shift;
        }
        for id in charge.ids() {
            charge[id] += moved[id];
            on_hydrogen[id] += moved_hydrogen[id];
        }
    }
    charge
}

/// The electronegativity of an atom as a quadratic in its charge,
/// `a + bq + cq²`, and the electronegativity of its cation. The cation
/// value scales a transfer of electrons away from the atom.
#[derive(Debug, Clone, Copy)]
struct Params {
    a: f64,
    b: f64,
    c: f64,
    cation: f64,
}

const fn params(a: f64, b: f64, c: f64) -> Params {
    Params {
        a,
        b,
        c,
        cation: a + b + c,
    }
}

/// The parameters for hydrogen. The hydrogen cation has no electron to
/// donate, so its `cation` value is a separate constant and not the value
/// of the quadratic.
const HYDROGEN: Params = Params {
    cation: 20.02,
    ..params(7.17, 6.24, -0.56)
};

impl Params {
    fn electronegativity(self, charge: f64) -> f64 {
        self.a + self.b * charge + self.c * charge * charge
    }
}

/// Returns the number of electrons that move from `b` to `a` in one
/// undamped step. The value is negative if they move from `a` to `b`.
fn transfer(a: Params, charge_a: f64, b: Params, charge_b: f64) -> f64 {
    let (xa, xb) = (a.electronegativity(charge_a), b.electronegativity(charge_b));
    if xa >= xb {
        (xa - xb) / b.cation
    } else {
        (xa - xb) / a.cation
    }
}

/// Returns the Gasteiger parameters for `atom`, selected by its element
/// and hybridisation, or `None` if the element has no parameters. A
/// wildcard has no element, so it has no parameters.
fn parameters(atom: AtomRef<'_>) -> Option<Params> {
    use Hybridisation::{Sp, Sp2, Sp3};
    let element = atom.element()?;
    // An atom with an expanded octet, such as the sulfur of a sulfone, has
    // no hybridisation. Treat it as sp³. Treat the nitrogen of a nitro
    // group with two N=O bonds as sp².
    let hybridisation = match atom.hybridisation() {
        Some(hybridisation) => hybridisation,
        None if is_nitro_past_octet(atom) => Sp2,
        None => Sp3,
    };
    Some(match (element, hybridisation) {
        (Element::Hydrogen, _) => HYDROGEN,
        (Element::Carbon, Sp) => params(10.39, 9.45, 0.73),
        (Element::Carbon, Sp2) => params(8.79, 9.32, 1.51),
        (Element::Carbon, _) => params(7.98, 9.18, 1.88),
        (Element::Nitrogen, Sp) => params(15.68, 11.70, -0.27),
        (Element::Nitrogen, Sp2) => params(12.87, 11.15, 0.85),
        (Element::Nitrogen, _) => params(11.54, 10.82, 1.36),
        (Element::Oxygen, Sp2) => params(17.07, 13.79, 0.47),
        (Element::Oxygen, _) => params(14.18, 12.92, 1.39),
        (Element::Fluorine, _) => params(14.66, 13.85, 2.31),
        (Element::Chlorine, _) => params(11.00, 9.69, 1.35),
        (Element::Bromine, _) => params(10.08, 8.47, 1.16),
        (Element::Iodine, _) => params(9.90, 7.96, 0.96),
        (Element::Sulfur, Sp2) => params(10.88, 9.49, 1.33),
        (Element::Sulfur, _) => params(10.14, 9.13, 1.38),
        (Element::Phosphorus, _) => params(8.90, 8.24, 0.96),
        (Element::Silicon, _) => params(7.30, 6.567, 0.657),
        (Element::Boron, Sp2) => params(6.42, 6.807, 1.322),
        (Element::Boron, _) => params(5.98, 6.82, 1.605),
        _ => return None,
    })
}

/// Divides the charge of an O⁻ equally among the terminal oxygens on the
/// same carbon or nitrogen. The two oxygens of a carboxylate or a nitro
/// group are equivalent, whichever one has the charge in the input. A
/// nitro group written with two N=O bonds gets the charge-separated form:
/// +1 on the nitrogen and −0.5 on each oxygen.
fn share_between_oxygens(mol: &Molecule, charge: &mut AtomMap<f64>) {
    for centre in mol.atoms() {
        if !matches!(centre.element(), Some(Element::Carbon | Element::Nitrogen)) {
            continue;
        }
        let ends: Vec<AtomRef<'_>> = centre
            .neighbours()
            .filter(|to| to.is(Element::Oxygen) && to.degree() == 1 && to.hydrogens == Some(0))
            .collect();
        if ends.len() < 2 {
            continue;
        }
        if is_nitro_past_octet(centre) {
            charge[centre.id()] = 1.0;
            for o in &ends {
                charge[o.id()] = -0.5;
            }
        } else if ends.iter().any(|o| o.charge != 0) {
            let total: f64 = ends.iter().map(|o| f64::from(o.charge)).sum();
            for o in &ends {
                charge[o.id()] = total / ends.len() as f64;
            }
        }
    }
}

/// Returns `true` for an uncharged nitrogen with two N=O double bonds.
/// This form has one bond more than nitrogen has valence orbitals for.
pub(crate) fn is_nitro_past_octet(atom: AtomRef<'_>) -> bool {
    atom.is(Element::Nitrogen)
        && atom.charge == 0
        && atom
            .bonds()
            .filter(|(bond, to)| bond.order() == BondOrder::Double && to.is(Element::Oxygen))
            .count()
            == 2
}
