//! The polyatomic ions that [`particles`](crate::particles) recognises.
//!
//! Each row is an ion and the ways to write it as SMILES. A row has more
//! than one SMILES if two usual forms are different molecules for
//! [`Molecule::is_same_molecule`](mm_core::Molecule::is_same_molecule):
//! the nitrate ion has a form with a charged nitrogen and a form with a
//! nitrogen of valence five. The first SMILES is the form that
//! [`Ion::molecule`](crate::Ion::molecule) returns.

use crate::ions::PolyatomicIon::{self, *};

pub(crate) const POLYATOMIC_IONS: &[(PolyatomicIon, &[&str])] = &[
    (Ammonium, &["[NH4+]"]),
    (Hydroxide, &["[OH-]"]),
    (Nitrate, &["[O-][N+](=O)[O-]", "[O-]N(=O)=O"]),
    (Sulfate, &["[O-]S(=O)(=O)[O-]"]),
    (HydrogenSulfate, &["OS(=O)(=O)[O-]"]),
    (Sulfite, &["[O-]S(=O)[O-]"]),
    (Carbonate, &["[O-]C(=O)[O-]"]),
    (HydrogenCarbonate, &["OC(=O)[O-]"]),
    (Phosphate, &["[O-]P(=O)([O-])[O-]"]),
    (Acetate, &["CC(=O)[O-]"]),
];
