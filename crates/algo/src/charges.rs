//! Partial charges from electronegativity alone: [`partial_charges`].

use mm_core::{AtomMap, AtomRef, BondOrder, Element, Hybridisation, Molecule};

/// How many rounds of moving charge. Each moves half what the last did, so
/// the charges have settled to four places by the end.
const ROUNDS: i32 = 12;

/// The partial charge on each atom of `mol`, in units of the elementary
/// charge, by Gasteiger and Marsili's method (*Tetrahedron* 1980, **36**,
/// 3219), which they called the partial equalisation of orbital
/// electronegativity.
///
/// Every atom starts with its formal charge. Then, round after round, each
/// bond moves a little charge to the more electronegative of its two atoms,
/// where an atom's electronegativity rises as it loses electrons and falls
/// as it gains them, so the pull evens out. A carbon's charge so comes from
/// everything near it: that of fluoromethane is +0.08, and that of
/// trifluoromethane +0.38.
///
/// The charge given is the atom's own. That on a hydrogen held as a count
/// ([`Atom::hydrogens`](mm_core::Atom::hydrogens)) is worked out with the
/// rest but not given, so the charges of a molecule written without its
/// hydrogens as atoms do not sum to its charge. Hydrogens not yet known are
/// taken as none.
///
/// Only σ bonds are counted: nothing moves through a π system, so the
/// oxygen of an amide comes out no more negative than that of a ketone.
/// [`pi_systems`](crate::pi_systems) has that half. The one exception is
/// that the charge of a carboxylate or a nitro group starts shared between
/// its oxygens. An element with no parameters, which is any but H, B, C, N,
/// O, F, Si, P, S, Cl, Br and I, keeps its formal charge and takes no part.
///
/// The parameters, the twelve rounds and the sharing are those of RDKit's
/// `ComputeGasteigerCharges`, and the charges agree with it to four places
/// for molecules whose atoms the two give the same hybridisation.
///
/// ```
/// use mm_algo::partial_charges;
///
/// let ethanol = mm_parse::smiles::parse("CCO").unwrap().into_molecule();
/// let charges = partial_charges(&ethanol);
/// let [methyl, methylene, oxygen] = charges.values() else { panic!() };
/// assert!(*oxygen < -0.3);
/// assert!(methylene > methyl);
/// ```
pub fn partial_charges(mol: &Molecule) -> AtomMap<f64> {
    let params: AtomMap<Option<Params>> = mol.atoms().map(parameters).collect();
    let hydrogens: AtomMap<f64> = mol
        .atoms()
        .map(|atom| f64::from(atom.hydrogens.unwrap_or(0)))
        .collect();
    let mut charge: AtomMap<f64> = mol.atoms().map(|atom| f64::from(atom.charge)).collect();
    share_between_oxygens(mol, &mut charge);
    // The charge on each one of an atom's counted hydrogens, which are all
    // alike.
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

/// An atom's electronegativity as a quadratic in its charge, `a + bq + cq²`,
/// and its electronegativity as a cation, which is what a transfer of
/// electrons away from it is scaled by.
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

/// Hydrogen's cation has no electron left to give, and takes a value of its
/// own in place of the quadratic's.
const HYDROGEN: Params = Params {
    cation: 20.02,
    ..params(7.17, 6.24, -0.56)
};

impl Params {
    fn electronegativity(self, charge: f64) -> f64 {
        self.a + self.b * charge + self.c * charge * charge
    }
}

/// The electrons that move from `b` to `a` in one undamped step, negative
/// if they go the other way.
fn transfer(a: Params, charge_a: f64, b: Params, charge_b: f64) -> f64 {
    let (xa, xb) = (a.electronegativity(charge_a), b.electronegativity(charge_b));
    if xa >= xb {
        (xa - xb) / b.cation
    } else {
        (xa - xb) / a.cation
    }
}

/// Gasteiger's parameters for `atom`, by its element and hybridisation.
fn parameters(atom: AtomRef<'_>) -> Option<Params> {
    use Hybridisation::{Sp, Sp2, Sp3};
    // An atom drawn past its octet, as a sulfone's sulfur, has no
    // hybridisation and is taken as sp³.
    let hybridisation = match atom.hybridisation() {
        Some(hybridisation) => hybridisation,
        None if is_nitro_past_octet(atom) => Sp2,
        None => Sp3,
    };
    Some(match (atom.element, hybridisation) {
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

/// Shares the charge of an O⁻ with the other oxygens that are on the same
/// carbon or nitrogen and bonded to nothing else, as the two of a
/// carboxylate or a nitro group are alike however they are written. A
/// nitro group written with two N=O is given the charges it has written
/// apart.
fn share_between_oxygens(mol: &Molecule, charge: &mut AtomMap<f64>) {
    for centre in mol.atoms() {
        if !matches!(centre.element, Element::Carbon | Element::Nitrogen) {
            continue;
        }
        let ends: Vec<AtomRef<'_>> = centre
            .neighbours()
            .filter(|to| {
                to.element == Element::Oxygen && to.degree() == 1 && to.hydrogens == Some(0)
            })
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

/// A nitrogen written with two N=O, which is one bond more than it has
/// orbitals for.
pub(crate) fn is_nitro_past_octet(atom: AtomRef<'_>) -> bool {
    atom.element == Element::Nitrogen
        && atom.charge == 0
        && atom
            .bonds()
            .filter(|(bond, to)| bond.order() == BondOrder::Double && to.element == Element::Oxygen)
            .count()
            == 2
}
