//! The conditions of a reaction: [`Conditions`] and [`solvent_class`].

use std::sync::LazyLock;

use mm_core::{Element, Molecule};
use mm_parse::smiles;

use crate::data::solvents::SOLVENTS;

/// The class of a solvent.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SolventClass {
    /// A solvent with a hydrogen on oxygen or nitrogen: water, an alcohol,
    /// a carboxylic acid. It solvates anions by hydrogen bonds, which
    /// favours SN1 and E1 reactions.
    Protic,
    /// A polar solvent with no hydrogen on oxygen or nitrogen: DMSO, DMF,
    /// acetone, acetonitrile. It leaves anions free, which favours SN2
    /// reactions.
    PolarAprotic,
    /// A solvent of low polarity with no hydrogen on oxygen or nitrogen:
    /// hexane, benzene, an ether, dichloromethane.
    Nonpolar,
}

impl SolventClass {
    /// Returns the name of the class, for example `polar aprotic`.
    pub const fn name(self) -> &'static str {
        match self {
            SolventClass::Protic => "protic",
            SolventClass::PolarAprotic => "polar aprotic",
            SolventClass::Nonpolar => "nonpolar",
        }
    }
}

/// The temperature of a reaction, as the textbook rules use it.
///
/// The order is from cold to heated.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
pub enum Temperature {
    /// Below room temperature, for example −78 °C or 0 °C.
    Cold,
    /// Room temperature.
    #[default]
    Ambient,
    /// Heated, for example at reflux.
    Heated,
}

/// The conditions of a reaction.
///
/// Whether the medium is acidic or basic is not a field. It follows from the
/// reagents, and a field could disagree with them.
///
/// The default is no stated solvent, ambient temperature, no light and no
/// ignition.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct Conditions {
    /// The class of the solvent, or `None` if no solvent is stated.
    pub solvent: Option<SolventClass>,
    pub temperature: Temperature,
    /// Whether light (hν) irradiates the reaction.
    pub light: bool,
    /// Whether a flame or a spark ignites the mixture, as for a
    /// combustion.
    pub ignition: bool,
}

/// Returns the class of the solvent `molecule`.
///
/// A table of common solvents gives the class. For a molecule that is not
/// in the table, returns [`SolventClass::Protic`] if the molecule has a
/// hydrogen on oxygen or nitrogen, and `None` if not. An unknown hydrogen
/// count counts as no hydrogen.
///
/// ```
/// use mm_react::{SolventClass, solvent_class};
///
/// let dmso = mm_parse::smiles::molecule("CS(C)=O").unwrap();
/// assert_eq!(solvent_class(&dmso), Some(SolventClass::PolarAprotic));
/// let butanol = mm_parse::smiles::molecule("CCCCO").unwrap();
/// assert_eq!(solvent_class(&butanol), Some(SolventClass::Protic));
/// ```
pub fn solvent_class(molecule: &Molecule) -> Option<SolventClass> {
    TABLE
        .iter()
        .find(|(solvent, _)| solvent.is_same_molecule(molecule))
        .map(|&(_, class)| class)
        .or_else(|| {
            molecule
                .atoms()
                .any(|atom| {
                    matches!(atom.element(), Some(Element::Oxygen | Element::Nitrogen))
                        && atom.hydrogen_count() > 0
                })
                .then_some(SolventClass::Protic)
        })
}

/// The solvents of [`SOLVENTS`], with each SMILES read.
static TABLE: LazyLock<Vec<(Molecule, SolventClass)>> = LazyLock::new(|| {
    SOLVENTS
        .iter()
        .map(|&(name, input, class)| {
            let molecule = smiles::parse(input)
                .unwrap_or_else(|error| panic!("the SMILES of {name} is not valid: {error}"))
                .into_molecule();
            (molecule, class)
        })
        .collect()
});
