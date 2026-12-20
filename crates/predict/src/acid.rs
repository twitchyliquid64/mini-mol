//! The acids of the generator rules: the acid sites of a molecule, and the
//! conjugate base that the molecule gives without their hydrogens.

use mm_core::{Atom, AtomId, CheckedMolecule, Element};
use mm_react::{Potential, Reactant, acidity};

/// The highest pKa of an acid that gives hydrogen with each metal that its
/// potential allows. The limit includes the carboxylic acids (4.76) and
/// excludes carbonic acid, phenols, water and alcohols. A weaker acid
/// reacts only with a metal that reacts with cold water.
pub(crate) const ACID_LIMIT: f64 = 5.0;

/// The acidic hydrogens of a molecule that a metal replaces: the conjugate
/// base without them, and the potential of the acid as an oxidant.
pub(crate) struct AcidHydrogens {
    pub(crate) conjugate_base: CheckedMolecule,
    /// The pKa of the weakest of the sites, or 0 if it is below 0.
    pub(crate) pka: f64,
    pub(crate) potential: Potential,
}

/// An acid site of a molecule: the atom, its pKa, and whether the atom is
/// an oxygen.
#[derive(Clone, Copy)]
pub(crate) struct AcidSite {
    atom: AtomId,
    pub(crate) pka: f64,
    pub(crate) oxygen: bool,
}

/// Returns the acid sites of `molecule`, or none if the molecule has more
/// than one component or a charge.
pub(crate) fn acid_sites(molecule: &CheckedMolecule) -> Vec<AcidSite> {
    if mm_algo::components(molecule).len() != 1 || molecule.formula().charge() != 0 {
        return Vec::new();
    }
    acidity(&Reactant::new(molecule))
        .acids()
        .iter()
        .map(|site| AcidSite {
            atom: site.atom(),
            pka: site.pka().value(),
            oxygen: molecule.atom(site.atom()).is(Element::Oxygen),
        })
        .collect()
}

/// Returns the acidic hydrogens of `molecule` at `sites`: one hydrogen of
/// each site. Returns `None` if `sites` is empty.
///
/// The potential is that of the weakest of the sites. A pKa below 0 counts
/// as 0: water levels a strong acid to the hydronium ion.
pub(crate) fn acid_hydrogens(
    molecule: &CheckedMolecule,
    sites: &[AcidSite],
) -> Option<AcidHydrogens> {
    let weakest = sites.iter().map(|site| site.pka).reduce(f64::max)?.max(0.0);
    let conjugate_base = molecule
        .with_atoms(|atom| {
            Some(if sites.iter().any(|site| site.atom == atom.id()) {
                Atom {
                    charge: atom.charge - 1,
                    hydrogens: atom.hydrogens.map(|count| count.saturating_sub(1)),
                    ..*atom
                }
            } else {
                *atom
            })
        })
        .checked()
        .ok()?;
    Some(AcidHydrogens {
        conjugate_base,
        pka: weakest,
        potential: Potential::of_acid(mm_algo::Pka::new(weakest)?),
    })
}
