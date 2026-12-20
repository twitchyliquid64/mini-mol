//! The state of a product at 25 °C: [`State`].

use std::fmt;
use std::sync::LazyLock;

use mm_core::{CheckedMolecule, Element};
use mm_parse::smiles;
use mm_react::{Ion, Particle, Solubility, particles, solubility};

/// The state of a substance at 25 °C and 1 bar, or in water.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum State {
    /// A solid, such as a metal or a precipitate.
    Solid,
    /// A liquid, such as water.
    Liquid,
    /// A gas, such as hydrogen.
    Gas,
    /// Dissolved in water, as the ions of a soluble salt are.
    Aqueous,
}

impl State {
    /// Returns the symbol that follows a formula in an equation: `s`, `l`,
    /// `g` or `aq`.
    pub const fn symbol(self) -> &'static str {
        match self {
            State::Solid => "s",
            State::Liquid => "l",
            State::Gas => "g",
            State::Aqueous => "aq",
        }
    }

    /// Returns the name of the state, for example `aqueous`.
    pub const fn name(self) -> &'static str {
        match self {
            State::Solid => "solid",
            State::Liquid => "liquid",
            State::Gas => "gas",
            State::Aqueous => "aqueous",
        }
    }

    /// Returns the state of `molecule` as a product, or `None` if the
    /// rules below do not give it. Most organic molecules have no state.
    ///
    /// - A substance of the table of states has the state of the table:
    ///   H₂, N₂, O₂, F₂, Cl₂, CO, CO₂, CH₄, NH₃, NO, NO₂, SO₂ and the
    ///   hydrocarbons with two to four carbons of the table are gases,
    ///   water, bromine and mercury are liquids, and iodine is a solid.
    /// - Each other metal is a solid.
    /// - A salt with the oxide ion is a solid: MgO, Na₂O. The source is
    ///   OpenStax, *Chemistry 2e*, section 18.9, which writes MgO(s),
    ///   Li₂O(s), Na₂O(s) and CaO(s) in its equations.
    /// - A salt of one cation and one anion that [`mm_react::solubility`]
    ///   calls insoluble is a solid: AgCl, BaSO₄.
    /// - A molecule in which each component is an ion of
    ///   [`mm_react::particles`] is in water. The model has no solvent for
    ///   an ion other than water.
    ///
    /// ```
    /// use mm_predict::State;
    ///
    /// let state = |input: &str| State::of(&mm_parse::smiles::molecule(input).unwrap());
    /// assert_eq!(state("[H][H]"), Some(State::Gas));
    /// assert_eq!(state("[Cu]"), Some(State::Solid));
    /// assert_eq!(state("[Na+]"), Some(State::Aqueous));
    /// assert_eq!(state("CCO"), None);
    /// ```
    pub fn of(molecule: &CheckedMolecule) -> Option<State> {
        let listed = TABLE
            .iter()
            .find(|(substance, _)| substance.is_same_molecule(molecule))
            .map(|&(_, state)| state);
        listed.or_else(|| {
            let found = particles(molecule);
            let oxide = Ion::monatomic(Element::Oxygen, -2);
            match found.as_slice() {
                [Particle::Metal(_)] => Some(State::Solid),
                [_, _, ..] if found.iter().any(|particle| particle.ion() == oxide) => {
                    Some(State::Solid)
                }
                [_, _, ..] if is_insoluble(&found) => Some(State::Solid),
                [_, ..] if found.iter().all(|particle| particle.ion().is_some()) => {
                    Some(State::Aqueous)
                }
                _ => None,
            }
        })
    }
}

/// Returns `true` if `particles` are the ions of one salt that
/// [`mm_react::solubility`] calls insoluble: one cation and one anion,
/// each one or more times.
fn is_insoluble(particles: &[Particle]) -> bool {
    let ions: Option<Vec<Ion>> = particles.iter().map(Particle::ion).collect();
    let Some(ions) = ions else {
        return false;
    };
    let first = |wanted: fn(Ion) -> bool| ions.iter().copied().find(|&ion| wanted(ion));
    let (Some(cation), Some(anion)) = (first(Ion::is_cation), first(Ion::is_anion)) else {
        return false;
    };
    ions.iter().all(|&ion| ion == cation || ion == anion)
        && matches!(solubility(cation, anion), Some(Solubility::Insoluble(_)))
}

impl fmt::Display for State {
    /// Writes the symbol of the state in parentheses, for example `(aq)`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "({})", self.symbol())
    }
}

/// The states of substances at 25 °C: the SMILES and the state.
///
/// The source of each row is OpenStax, *Chemistry 2e*, Appendix G,
/// "Standard Thermodynamic Properties for Selected Substances"
/// (<https://openstax.org/books/chemistry-2e/pages/g-standard-thermodynamic-properties-for-selected-substances>,
/// read on 2026-12-19). The state is the state of the entry of the
/// substance in that table. The table has two entries for water, bromine
/// and iodine. The state is then that of the entry with the lower ΔG°f:
/// H₂O(l) −237.1 and H₂O(g) −228.59 kJ/mol, Br₂(l) 0 and Br₂(g) 3.142,
/// I₂(s) 0 and I₂(g) 19.3.
///
/// The rows of the hydrocarbons with two to four carbons are not from that
/// table. Each is a gas because its boiling point at 1 bar is below 25 °C:
/// ethane −89 °C, ethene −104 °C, ethyne −84 °C, propane −42 °C, propene
/// −48 °C, butane −0.5 °C, but-1-ene −6 °C and 2-methylpropene −7 °C. An
/// alkene that an elimination forms from a small alcohol or alkyl halide
/// therefore leaves the flask in a [`course`](crate::course).
const STATES: &[(&str, State)] = &[
    ("[H][H]", State::Gas),
    ("N#N", State::Gas),
    ("O=O", State::Gas),
    ("FF", State::Gas),
    ("ClCl", State::Gas),
    ("[C-]#[O+]", State::Gas),
    ("O=C=O", State::Gas),
    ("C", State::Gas),
    ("N", State::Gas),
    ("[N]=O", State::Gas),
    ("O=[N+][O-]", State::Gas),
    ("O=S=O", State::Gas),
    ("CC", State::Gas),
    ("C=C", State::Gas),
    ("C#C", State::Gas),
    ("CCC", State::Gas),
    ("C=CC", State::Gas),
    ("CCCC", State::Gas),
    ("C=CCC", State::Gas),
    ("C=C(C)C", State::Gas),
    ("O", State::Liquid),
    ("BrBr", State::Liquid),
    ("[Hg]", State::Liquid),
    ("II", State::Solid),
];

/// The substances of [`STATES`], with each SMILES read.
static TABLE: LazyLock<Vec<(CheckedMolecule, State)>> = LazyLock::new(|| {
    STATES
        .iter()
        .map(|&(input, state)| {
            let molecule = smiles::molecule(input)
                .unwrap_or_else(|error| panic!("the SMILES {input} is not valid: {error}"));
            (molecule, state)
        })
        .collect()
});

#[cfg(test)]
mod tests {
    use super::*;

    fn state(input: &str) -> Option<State> {
        State::of(&smiles::molecule(input).unwrap())
    }

    #[test]
    fn each_substance_of_the_table_has_its_state() {
        for &(input, expected) in STATES {
            assert_eq!(state(input), Some(expected), "{input}");
        }
    }

    #[test]
    fn a_metal_is_a_solid_and_mercury_is_a_liquid() {
        assert_eq!(state("[Zn]"), Some(State::Solid));
        assert_eq!(state("[Hg]"), Some(State::Liquid));
    }

    #[test]
    fn the_ions_of_a_salt_are_in_water() {
        assert_eq!(state("[Na+].[Cl-]"), Some(State::Aqueous));
        assert_eq!(state("[OH-]"), Some(State::Aqueous));
        assert_eq!(state("[NH4+]"), Some(State::Aqueous));
    }

    #[test]
    fn an_ionic_oxide_is_a_solid() {
        assert_eq!(state("[Mg+2].[O-2]"), Some(State::Solid));
        assert_eq!(state("[Na+].[Na+].[O-2]"), Some(State::Solid));
    }

    #[test]
    fn an_insoluble_salt_is_a_solid() {
        assert_eq!(state("[Ag+].[Cl-]"), Some(State::Solid));
        assert_eq!(state("[Pb+2].[I-].[I-]"), Some(State::Solid));
        assert_eq!(state("[Na+].[Cl-]"), Some(State::Aqueous));
    }

    #[test]
    fn an_organic_molecule_has_no_state() {
        assert_eq!(state("CC(=O)O"), None);
        assert_eq!(state("CC[O-]"), None);
    }

    #[test]
    fn a_state_is_written_as_its_symbol_in_parentheses() {
        assert_eq!(State::Aqueous.to_string(), "(aq)");
        assert_eq!(State::Gas.to_string(), "(g)");
    }
}
