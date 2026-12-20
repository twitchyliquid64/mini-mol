//! Standard reduction potentials and the reactions of the metals:
//! [`Metal`], [`Potential`] and [`halogen_potential`].

use mm_core::Element;

use crate::data::potentials::{self, HALOGENS, METALS, MetalRow};
use crate::ions::Ion;

/// A standard reduction potential E°, in volts, in water at 298.15 K,
/// against the standard hydrogen electrode.
///
/// An oxidant with a higher potential oxidises the reduced form of a
/// couple with a lower potential.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Potential(f64);

impl Potential {
    /// The couple H⁺/H₂ at pH 0: 0 V by definition.
    pub const HYDROGEN: Potential = Potential(potentials::HYDROGEN);

    /// The couple H₂O/H₂ at pH 14: the potential of water as an oxidant.
    pub const WATER: Potential = Potential(potentials::WATER);

    /// The couple NO₃⁻/NO at pH 0: the potential of dilute nitric acid as
    /// an oxidant.
    pub const NITRATE: Potential = Potential(potentials::NITRATE);

    /// The couple O₂/H₂O at pH 0.
    pub const OXYGEN: Potential = Potential(potentials::OXYGEN);

    /// The change of a potential for each unit of pH or of log₁₀ of an
    /// activity, for one electron, at 298.15 K: RT ln 10 / F, in volts.
    pub const NERNST_SLOPE: f64 = 0.05916;

    /// Returns the potential of the couple of an acid with the pKa `pka`
    /// and hydrogen, HA/H₂ with A⁻: `−0.05916 × pka` volts. It is the
    /// potential of the couple H⁺/H₂ at the pH that is equal to the pKa.
    ///
    /// ```
    /// use mm_react::Potential;
    ///
    /// // Water has the pKa 14.
    /// let water = Potential::of_acid(mm_algo::Pka::new(13.996).unwrap());
    /// assert!((water.volts() - Potential::WATER.volts()).abs() < 1e-3);
    /// ```
    pub fn of_acid(pka: mm_algo::Pka) -> Potential {
        Potential(potentials::HYDROGEN - Potential::NERNST_SLOPE * pka.value())
    }

    /// Returns the potential in volts.
    pub const fn volts(self) -> f64 {
        self.0
    }

    /// Returns the log₁₀ of the equilibrium constant of the reaction in
    /// which this couple takes `electrons` electrons from the reduced form
    /// of a couple with the potential `reductant`:
    /// `electrons × (E° − E°(reductant)) / 0.05916`.
    pub fn log_k(self, reductant: Potential, electrons: u32) -> f64 {
        f64::from(electrons) * (self.0 - reductant.0) / Potential::NERNST_SLOPE
    }
}

/// The reaction of a metal with water.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum WaterReaction {
    /// The metal reacts with water at room temperature, and gives the
    /// hydroxide and hydrogen.
    Cold,
    /// The metal reacts only with hot water, and gives the hydroxide and
    /// hydrogen.
    Hot,
    /// The metal does not react with water at a useful rate.
    NoReaction,
}

/// A metal of the table of metals: its ion in water, the standard
/// potential of the couple of the ion and the metal, and the facts about
/// its reactions that the potential does not give.
#[derive(Debug, Clone, Copy)]
pub struct Metal(&'static MetalRow);

impl Metal {
    /// Returns the metal `element`, or `None` if the table does not have
    /// it.
    ///
    /// ```
    /// use mm_core::Element;
    /// use mm_react::Metal;
    ///
    /// let zinc = Metal::of(Element::Zinc).unwrap();
    /// let copper = Metal::of(Element::Copper).unwrap();
    /// // Zinc reduces the copper ion.
    /// assert!(copper.potential() > zinc.potential());
    /// assert_eq!(zinc.ion().charge(), 2);
    /// assert!(Metal::of(Element::Carbon).is_none());
    /// ```
    pub fn of(element: Element) -> Option<Metal> {
        METALS.iter().find(|row| row.element == element).map(Metal)
    }

    /// Returns the metal that `ion` is the ion of, or `None` if the table
    /// has no metal with this ion. The iron(III) ion is not the ion of
    /// iron in the table.
    pub fn of_ion(ion: Ion) -> Option<Metal> {
        Metal::all().find(|metal| metal.ion() == ion)
    }

    /// Returns the metals of the table, in order of potential, the lowest
    /// first.
    pub fn all() -> impl Iterator<Item = Metal> {
        METALS.iter().map(Metal)
    }

    /// Returns the element.
    pub fn element(self) -> Element {
        self.0.element
    }

    /// Returns the ion that the metal gives in water with an acid, with
    /// water or with the ion of another metal.
    pub fn ion(self) -> Ion {
        Ion::monatomic(self.0.element, self.0.charge).expect("each charge of the table is not 0")
    }

    /// Returns the standard potential of the couple of the ion and the
    /// metal.
    pub fn potential(self) -> Potential {
        Potential(self.0.potential)
    }

    /// Returns the standard potential of the couple of an ion with a
    /// higher charge and [`ion`](Self::ion), if the table has one: Fe³⁺/Fe²⁺
    /// for iron, and tin(IV)/Sn²⁺ for tin. An oxidant with a higher
    /// potential oxidises the metal further than [`ion`](Self::ion).
    pub fn further_oxidation(self) -> Option<Potential> {
        self.0.further.map(Potential)
    }

    /// Returns the reaction of the metal with water.
    pub fn water(self) -> WaterReaction {
        self.0.water
    }

    /// Returns the ion of the metal in the oxide that forms when the
    /// metal is heated in oxygen, or `None` if the table has no such
    /// oxide.
    pub fn oxide_ion(self) -> Option<Ion> {
        self.0
            .oxide
            .and_then(|charge| Ion::monatomic(self.0.element, charge))
    }

    /// Returns `true` if the metal reacts as a reductant in water. Lead
    /// does not: an insoluble salt covers the metal and stops the
    /// reaction. This is a limit of the model.
    pub fn reacts_in_water(self) -> bool {
        self.0.reacts
    }

    /// Returns the source of the values of the metal.
    pub fn source(self) -> &'static str {
        self.0.source
    }
}

/// Returns the standard potential of the couple of the halogen `element`
/// and its halide ion, X₂/X⁻, or `None` if `element` is not fluorine,
/// chlorine, bromine or iodine.
///
/// ```
/// use mm_core::Element;
/// use mm_react::halogen_potential;
///
/// // Chlorine oxidises the bromide ion.
/// let chlorine = halogen_potential(Element::Chlorine).unwrap();
/// let bromine = halogen_potential(Element::Bromine).unwrap();
/// assert!(chlorine > bromine);
/// ```
pub fn halogen_potential(element: Element) -> Option<Potential> {
    HALOGENS
        .iter()
        .find(|&&(halogen, _, _)| halogen == element)
        .map(|&(_, potential, _)| Potential(potential))
}
