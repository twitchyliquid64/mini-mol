//! The common solvents that [`solvent_class`](crate::solvent_class)
//! recognises, with the class of each.
//!
//! A protic solvent has a hydrogen on oxygen or nitrogen. An aprotic
//! solvent is polar if its relative permittivity (dielectric constant) at
//! 20 to 25 °C is 15 or more, and nonpolar if not. This is the division of
//! the usual textbook tables. Ethers, dichloromethane and chloroform are
//! therefore nonpolar here, although some tables call them polar aprotic
//! solvents of low polarity.

use crate::conditions::SolventClass::{self, *};

/// The solvents: the name, a SMILES, and the class.
pub(crate) const SOLVENTS: &[(&str, &str, SolventClass)] = &[
    // Protic.
    ("water", "O", Protic),
    ("methanol", "CO", Protic),
    ("ethanol", "CCO", Protic),
    ("isopropanol", "CC(C)O", Protic),
    ("tert-butanol", "CC(C)(C)O", Protic),
    ("acetic acid", "CC(=O)O", Protic),
    ("formic acid", "OC=O", Protic),
    ("ammonia", "N", Protic),
    ("trifluoroethanol", "OCC(F)(F)F", Protic),
    // Polar aprotic.
    ("dimethyl sulfoxide", "CS(C)=O", PolarAprotic),
    ("N,N-dimethylformamide", "CN(C)C=O", PolarAprotic),
    ("N,N-dimethylacetamide", "CN(C)C(C)=O", PolarAprotic),
    ("N-methylpyrrolidone", "CN1CCCC1=O", PolarAprotic),
    ("acetonitrile", "CC#N", PolarAprotic),
    ("acetone", "CC(C)=O", PolarAprotic),
    ("HMPA", "CN(C)P(=O)(N(C)C)N(C)C", PolarAprotic),
    ("nitromethane", "C[N+](=O)[O-]", PolarAprotic),
    // Nonpolar.
    ("tetrahydrofuran", "C1CCOC1", Nonpolar),
    ("diethyl ether", "CCOCC", Nonpolar),
    ("1,4-dioxane", "C1COCCO1", Nonpolar),
    ("dichloromethane", "ClCCl", Nonpolar),
    ("chloroform", "ClC(Cl)Cl", Nonpolar),
    ("carbon tetrachloride", "ClC(Cl)(Cl)Cl", Nonpolar),
    ("ethyl acetate", "CCOC(C)=O", Nonpolar),
    ("hexane", "CCCCCC", Nonpolar),
    ("pentane", "CCCCC", Nonpolar),
    ("cyclohexane", "C1CCCCC1", Nonpolar),
    ("benzene", "c1ccccc1", Nonpolar),
    ("toluene", "Cc1ccccc1", Nonpolar),
];
