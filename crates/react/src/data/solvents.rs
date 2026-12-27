//! The common solvents that [`Solvent`](crate::Solvent) recognises, with
//! the measured properties of each.
//!
//! A protic solvent has a hydrogen on oxygen or nitrogen. An aprotic
//! solvent is polar if its relative permittivity (dielectric constant) at
//! 20 to 25 °C is 15 or more, and nonpolar if not. This is the division of
//! the usual textbook tables. Ethers, dichloromethane and chloroform are
//! therefore nonpolar here, although some tables call them polar aprotic
//! solvents of low polarity.
//!
//! The values α and π* are the Kamlet–Taft parameters of the scale of
//! M. J. Kamlet, J.-L. M. Abboud, M. H. Abraham and R. W. Taft, J. Org.
//! Chem. 1983, 48, 2877. They are the values of the compilation of
//! R. Stenutz, <https://stenutz.eu/chem/solv26.php>. That compilation has
//! no value for ammonia.
//!
//! The value Y is the Grunwald–Winstein ionising power, from the rate of
//! solvolysis of tert-butyl chloride at 25 °C. The source is A. H. Fainberg
//! and S. Winstein, J. Am. Chem. Soc. 1956, 78, 2770. A solvent has a Y
//! only if tert-butyl chloride ionises in it at a measured rate, so most
//! aprotic solvents have none.
//!
//! The density is that of the table of solvents of H. J. Reich,
//! <https://organicchemistrydata.org/solvents/>, which is near 20 °C. That
//! table has no density for five solvents. Their densities are those of
//! the table of solvents of Wikipedia,
//! <https://en.wikipedia.org/wiki/Solvent>: formic acid, ammonia (the
//! liquid at −33.3 °C), trifluoroethanol, N,N-dimethylacetamide and
//! nitromethane.

use crate::conditions::SolventClass::{self, *};

/// One solvent of [`SOLVENTS`].
pub(crate) struct SolventData {
    pub(crate) name: &'static str,
    pub(crate) smiles: &'static str,
    pub(crate) class: SolventClass,
    /// The Kamlet–Taft α: the strength of the solvent as a donor of
    /// hydrogen bonds.
    pub(crate) alpha: Option<f64>,
    /// The Kamlet–Taft π*: the dipolarity and polarisability of the
    /// solvent.
    pub(crate) pi_star: Option<f64>,
    /// The Grunwald–Winstein Y.
    pub(crate) y: Option<f64>,
    /// The density of the liquid, in g/mL.
    pub(crate) density: f64,
}

/// Returns a solvent with the Kamlet–Taft values `alpha` and `pi_star`,
/// the density `density` and no Y.
const fn solvent(
    name: &'static str,
    smiles: &'static str,
    class: SolventClass,
    alpha: f64,
    pi_star: f64,
    density: f64,
) -> SolventData {
    SolventData {
        name,
        smiles,
        class,
        alpha: Some(alpha),
        pi_star: Some(pi_star),
        y: None,
        density,
    }
}

impl SolventData {
    /// Returns the solvent with the Grunwald–Winstein value `y`.
    const fn y(self, y: f64) -> SolventData {
        SolventData { y: Some(y), ..self }
    }
}

/// The solvents.
pub(crate) const SOLVENTS: &[SolventData] = &[
    // Protic.
    solvent("water", "O", Protic, 1.17, 1.09, 0.998).y(3.493),
    solvent("methanol", "CO", Protic, 0.98, 0.60, 0.791).y(-1.090),
    solvent("ethanol", "CCO", Protic, 0.86, 0.54, 0.789).y(-2.033),
    solvent("isopropanol", "CC(C)O", Protic, 0.76, 0.48, 0.785),
    solvent("tert-butanol", "CC(C)(C)O", Protic, 0.42, 0.41, 0.7887),
    solvent("acetic acid", "CC(=O)O", Protic, 1.12, 0.64, 1.0446).y(-1.639),
    solvent("formic acid", "OC=O", Protic, 1.23, 0.65, 1.21),
    SolventData {
        name: "ammonia",
        smiles: "N",
        class: Protic,
        alpha: None,
        pi_star: None,
        y: None,
        density: 0.674,
    },
    solvent("trifluoroethanol", "OCC(F)(F)F", Protic, 1.51, 0.73, 1.393),
    // Polar aprotic.
    solvent(
        "dimethyl sulfoxide",
        "CS(C)=O",
        PolarAprotic,
        0.00,
        1.00,
        1.092,
    ),
    solvent(
        "N,N-dimethylformamide",
        "CN(C)C=O",
        PolarAprotic,
        0.00,
        0.88,
        0.9445,
    ),
    solvent(
        "N,N-dimethylacetamide",
        "CN(C)C(C)=O",
        PolarAprotic,
        0.00,
        0.88,
        0.937,
    ),
    solvent(
        "N-methylpyrrolidone",
        "CN1CCCC1=O",
        PolarAprotic,
        0.00,
        0.92,
        1.033,
    ),
    solvent("acetonitrile", "CC#N", PolarAprotic, 0.19, 0.75, 0.7857),
    solvent("acetone", "CC(C)=O", PolarAprotic, 0.08, 0.71, 0.7845),
    solvent(
        "HMPA",
        "CN(C)P(=O)(N(C)C)N(C)C",
        PolarAprotic,
        0.00,
        0.87,
        1.03,
    ),
    solvent(
        "nitromethane",
        "C[N+](=O)[O-]",
        PolarAprotic,
        0.22,
        0.85,
        1.1371,
    ),
    // Nonpolar.
    solvent("tetrahydrofuran", "C1CCOC1", Nonpolar, 0.00, 0.58, 0.8833),
    solvent("diethyl ether", "CCOCC", Nonpolar, 0.00, 0.27, 0.713),
    solvent("1,4-dioxane", "C1COCCO1", Nonpolar, 0.00, 0.55, 1.033),
    solvent("dichloromethane", "ClCCl", Nonpolar, 0.13, 0.82, 1.326),
    solvent("chloroform", "ClC(Cl)Cl", Nonpolar, 0.20, 0.58, 1.4788),
    solvent(
        "carbon tetrachloride",
        "ClC(Cl)(Cl)Cl",
        Nonpolar,
        0.00,
        0.28,
        1.594,
    ),
    solvent("ethyl acetate", "CCOC(C)=O", Nonpolar, 0.00, 0.55, 0.895),
    solvent("hexane", "CCCCCC", Nonpolar, 0.00, -0.04, 0.659),
    solvent("pentane", "CCCCC", Nonpolar, 0.00, -0.08, 0.626),
    solvent("cyclohexane", "C1CCCCC1", Nonpolar, 0.00, 0.00, 0.7739),
    solvent("benzene", "c1ccccc1", Nonpolar, 0.00, 0.59, 0.8765),
    solvent("toluene", "Cc1ccccc1", Nonpolar, 0.00, 0.54, 0.867),
];

/// Other names of the solvents: the other name, and the name in
/// [`SOLVENTS`].
pub(crate) const OTHER_NAMES: &[(&str, &str)] = &[
    ("H2O", "water"),
    ("MeOH", "methanol"),
    ("EtOH", "ethanol"),
    ("iPrOH", "isopropanol"),
    ("IPA", "isopropanol"),
    ("2-propanol", "isopropanol"),
    ("tBuOH", "tert-butanol"),
    ("AcOH", "acetic acid"),
    ("TFE", "trifluoroethanol"),
    ("DMSO", "dimethyl sulfoxide"),
    ("DMF", "N,N-dimethylformamide"),
    ("DMA", "N,N-dimethylacetamide"),
    ("DMAc", "N,N-dimethylacetamide"),
    ("NMP", "N-methylpyrrolidone"),
    ("MeCN", "acetonitrile"),
    ("THF", "tetrahydrofuran"),
    ("ether", "diethyl ether"),
    ("Et2O", "diethyl ether"),
    ("dioxane", "1,4-dioxane"),
    ("DCM", "dichloromethane"),
    ("CH2Cl2", "dichloromethane"),
    ("CHCl3", "chloroform"),
    ("CCl4", "carbon tetrachloride"),
    ("EtOAc", "ethyl acetate"),
];
