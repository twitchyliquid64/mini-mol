//! The conditions of a reaction: [`Conditions`], [`Solvent`] and
//! [`solvent_class`].

use std::sync::LazyLock;

use mm_core::{CheckedMolecule, Element, Molecule};
use mm_parse::smiles;

use crate::data::solvents::{OTHER_NAMES, SOLVENTS, SolventData};

/// A solvent of the table of common solvents, with its measured
/// properties.
///
/// A property is a number on a continuous scale, because the effect of a
/// solvent on a rate is a matter of degree. Water and ethanol are both
/// protic, but water ionises tert-butyl chloride about 10⁵ times faster.
/// The [`SolventClass`] is only a label.
///
/// ```
/// use mm_react::Solvent;
///
/// let water = Solvent::of(&mm_parse::smiles::molecule("O").unwrap()).unwrap();
/// let ethanol = Solvent::of(&mm_parse::smiles::molecule("CCO").unwrap()).unwrap();
/// assert_eq!(water.name(), "water");
/// assert!(water.ionising_power() > ethanol.ionising_power());
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Solvent {
    /// The position of the solvent in [`SOLVENTS`].
    index: usize,
}

impl Solvent {
    /// Returns the solvents of the table.
    pub fn all() -> impl Iterator<Item = Solvent> {
        (0..SOLVENTS.len()).map(|index| Solvent { index })
    }

    /// Returns the solvent that is the same molecule as `molecule`, or
    /// `None` if the table does not have it.
    pub fn of(molecule: &Molecule) -> Option<Solvent> {
        TABLE
            .iter()
            .position(|solvent| solvent.is_same_molecule(molecule))
            .map(|index| Solvent { index })
    }

    /// Returns the solvent with the name `name`, or `None` if the table
    /// does not have it. The name is the name of [`Solvent::name`] or a
    /// usual short name, such as `DMSO`, `THF` or `EtOH`. Upper and lower
    /// case are equal.
    ///
    /// ```
    /// use mm_react::Solvent;
    ///
    /// assert_eq!(Solvent::named("dmso"), Solvent::named("dimethyl sulfoxide"));
    /// assert_eq!(Solvent::named("brine"), None);
    /// ```
    pub fn named(name: &str) -> Option<Solvent> {
        let name = name.trim();
        let listed = OTHER_NAMES
            .iter()
            .find(|(other, _)| other.eq_ignore_ascii_case(name))
            .map_or(name, |&(_, listed)| listed);
        SOLVENTS
            .iter()
            .position(|data| data.name.eq_ignore_ascii_case(listed))
            .map(|index| Solvent { index })
    }

    /// Returns the name of the solvent, for example `dimethyl sulfoxide`.
    pub fn name(self) -> &'static str {
        self.data().name
    }

    /// Returns the molecule of the solvent.
    pub fn molecule(self) -> &'static CheckedMolecule {
        &TABLE[self.index]
    }

    /// Returns the amount of the solvent in one litre of the pure liquid,
    /// in mol: its density divided by its molar mass. Water has 55.4 mol.
    pub fn concentration(self) -> f64 {
        let hydrogen = Element::Hydrogen.standard_weight();
        let molar_mass: f64 = self
            .molecule()
            .atoms()
            .map(|atom| {
                let hydrogens =
                    u32::try_from(atom.hydrogen_count()).expect("an atom has few hydrogens");
                atom.element().map_or(0.0, Element::standard_weight)
                    + f64::from(hydrogens) * hydrogen
            })
            .sum();
        1000.0 * self.data().density / molar_mass
    }

    /// Returns the class of the solvent.
    pub fn class(self) -> SolventClass {
        self.data().class
    }

    /// Returns the strength of the solvent as a donor of hydrogen bonds:
    /// the Kamlet–Taft parameter α. It is 0 for a solvent that donates no
    /// hydrogen bond and 1.17 for water. Returns `None` if the table has
    /// no measured value.
    pub fn hydrogen_bond_donor(self) -> Option<f64> {
        self.data().alpha
    }

    /// Returns the dipolarity and polarisability of the solvent: the
    /// Kamlet–Taft parameter π*. It is 0 for cyclohexane and 1 for
    /// dimethyl sulfoxide. Returns `None` if the table has no measured
    /// value.
    pub fn polarity(self) -> Option<f64> {
        self.data().pi_star
    }

    /// Returns the ionising power of the solvent: the Grunwald–Winstein
    /// value Y. It is the log₁₀ of the rate of solvolysis of tert-butyl
    /// chloride in the solvent at 25 °C, relative to the rate in 80 %
    /// aqueous ethanol. Returns `None` if the table has no measured value.
    pub fn ionising_power(self) -> Option<f64> {
        self.data().y
    }

    /// Returns the row of the solvent in the table.
    fn data(self) -> &'static SolventData {
        &SOLVENTS[self.index]
    }
}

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
    /// The solvent, or `None` if no solvent is stated.
    pub solvent: Option<Solvent>,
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
    Solvent::of(molecule).map(Solvent::class).or_else(|| {
        molecule
            .atoms()
            .any(|atom| {
                matches!(atom.element(), Some(Element::Oxygen | Element::Nitrogen))
                    && atom.hydrogen_count() > 0
            })
            .then_some(SolventClass::Protic)
    })
}

/// The molecules of [`SOLVENTS`], in the same order.
static TABLE: LazyLock<Vec<CheckedMolecule>> = LazyLock::new(|| {
    SOLVENTS
        .iter()
        .map(|data| {
            smiles::molecule(data.smiles)
                .unwrap_or_else(|error| panic!("the SMILES of {} is not valid: {error}", data.name))
        })
        .collect()
});
