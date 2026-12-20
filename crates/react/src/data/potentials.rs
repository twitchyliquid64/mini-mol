//! Standard reduction potentials, and the facts about the reactions of
//! each metal that the potentials do not give.
//!
//! # Potentials
//!
//! Each potential is in volts, in water at 298.15 K, against the standard
//! hydrogen electrode. The source of each is **Bratsch**: S. G. Bratsch,
//! "Standard Electrode Potentials and Temperature Coefficients in Water at
//! 298.15 K", J. Phys. Chem. Ref. Data 1989, 18, 1, Table 1, the column
//! "Acid Solutions (pH = 0.000)" unless the row says "basic". The values
//! were read on 2026-12-19 in the scanned copy at
//! <https://srd.nist.gov/JPCRD/jpcrd355.pdf>. The `source` of each row
//! gives the half-reaction as the table writes it, and the page.
//!
//! The table of Bratsch writes an estimated value in parentheses. The
//! `source` of a row says so.
//!
//! # Other facts
//!
//! A potential states whether a reaction is favourable. It does not state
//! whether the reaction occurs at a useful rate, or which oxide forms.
//! These facts come from **OpenStax**: P. Flowers, K. Theopold, R. Langley
//! and W. R. Robinson, *Chemistry 2e*, OpenStax, 2019, read on 2026-12-19
//! at <https://openstax.org/books/chemistry-2e/pages/>:
//!
//! - Section 18.1, "Periodicity": "The alkali metals all react vigorously
//!   with water to form hydrogen gas and a basic solution of the metal
//!   hydroxide." Figure 18.6: "Magnesium metal [...] reacts slowly with hot
//!   water [...] to yield Mg2+ and OH-".
//! - Section 18.9, "Occurrence, Preparation, and Compounds of Oxygen":
//!   "With the exception of beryllium and magnesium, the metals of groups
//!   1 and 2 react with water to form hydroxides and hydrogen gas." The
//!   equation 2 Mg(s) + O2(g) → 2 MgO(s). "With the exception of
//!   mercury(II) oxide, it is possible to produce the oxides of the metals
//!   of groups 2–15 by burning the corresponding metal in air. [...] Thus,
//!   Tl2O, PbO, and Bi2O3 form when burning thallium, lead, and bismuth,
//!   respectively. The oxides of the lighter members of each group exhibit
//!   the group oxidation state." This gives ZnO and Al2O3. The section
//!   also says that sodium gives the peroxide Na2O2 in pure oxygen, that
//!   potassium gives a peroxide or a superoxide, and that calcium and
//!   barium give peroxides. "The reaction of dilute nitric acid with
//!   copper produces NO."
//! - Section 19.1, "Occurrence, Preparation, and Properties of Transition
//!   Metals and Their Compounds": "The oxides of the first transition
//!   series can be prepared by heating the metals in air. These oxides are
//!   Sc2O3, TiO2, V2O5, Cr2O3, Mn3O4, Fe3O4, Co3O4, NiO, and CuO." "On
//!   heating, oxygen reacts with all of the transition elements except
//!   palladium, platinum, silver, and gold."
//!
//! Three choices are not from a source. The user of mini-mol made them on
//! 2026-12-19, and each is a limit of the model:
//!
//! - Sodium and oxygen give the oxide Na₂O. The flask has no amounts, so
//!   the model cannot state an excess of oxygen.
//! - Aluminium reacts as its potential states. Its oxide layer makes the
//!   real reaction slow.
//! - Lead metal does not react in the model. Its reactions with
//!   hydrochloric acid and sulfuric acid stop when insoluble PbCl₂ or PbSO₄
//!   covers the metal, and the model has no test for this.
//!
//! The table has no oxide for lithium, potassium, calcium, barium, iron
//! and tin. For lithium, no source was read. Potassium gives a peroxide
//! or a superoxide, and calcium and barium give peroxides in pure oxygen.
//! The oxide of iron, Fe₃O₄, has iron in two oxidation states, and the
//! oxide of tin, SnO₂, has tin(IV), which is not an ion of
//! [`particles`](crate::particles).

use mm_core::Element::{self, *};

use crate::redox::WaterReaction::{self, Cold, Hot, NoReaction};

/// One metal: the couple of its ion in water and the metal, and the facts
/// about its reactions.
#[derive(Debug)]
pub(crate) struct MetalRow {
    pub(crate) element: Element,
    /// The charge of the ion that the metal gives in water.
    pub(crate) charge: i8,
    /// The standard potential of the couple of the ion and the metal.
    pub(crate) potential: f64,
    /// The standard potential of the couple of an ion with a higher charge
    /// and this ion, if the table of Bratsch has one. An oxidant with a
    /// higher potential oxidises the metal further than `charge`.
    pub(crate) further: Option<f64>,
    /// The reaction of the metal with water.
    pub(crate) water: WaterReaction,
    /// The charge of the metal in the oxide that forms when the metal is
    /// heated in oxygen, or `None` if the table has no such oxide.
    pub(crate) oxide: Option<i8>,
    /// Whether the metal reacts as a reductant in water. Only lead does
    /// not.
    pub(crate) reacts: bool,
    pub(crate) source: &'static str,
}

#[allow(
    clippy::too_many_arguments,
    reason = "each argument is one column of the table, and a row is one line"
)]
const fn metal(
    element: Element,
    charge: i8,
    potential: f64,
    further: Option<f64>,
    water: WaterReaction,
    oxide: Option<i8>,
    reacts: bool,
    source: &'static str,
) -> MetalRow {
    MetalRow {
        element,
        charge,
        potential,
        further,
        water,
        oxide,
        reacts,
        source,
    }
}

/// The metals, in order of potential, the lowest first.
#[rustfmt::skip]
pub(crate) const METALS: &[MetalRow] = &[
    metal(Lithium, 1, -3.040, None, Cold, None, true,
        "Bratsch, p. 3: Li+ / Li (c). Water: OpenStax 18.1"),
    metal(Potassium, 1, -2.936, None, Cold, None, true,
        "Bratsch, p. 3: K+ / K (c). Water: OpenStax 18.1"),
    metal(Barium, 2, -2.906, None, Cold, None, true,
        "Bratsch, p. 3: Ba2+ / Ba (c). Water: OpenStax 18.9"),
    metal(Calcium, 2, -2.868, None, Cold, None, true,
        "Bratsch, p. 3: Ca2+ / Ca (c). Water: OpenStax 18.9"),
    metal(Sodium, 1, -2.7143, None, Cold, Some(1), true,
        "Bratsch, p. 3: Na+ / Na (c). Water: OpenStax 18.1. Oxide: a choice of the user"),
    metal(Magnesium, 2, -2.360, None, Hot, Some(2), true,
        "Bratsch, p. 3: Mg2+ / Mg (c). Water: OpenStax 18.1, Figure 18.6. Oxide: OpenStax 18.9"),
    metal(Aluminium, 3, -1.677, None, NoReaction, Some(3), true,
        "Bratsch, p. 12: Al3+ / Al (c). Oxide: OpenStax 18.9"),
    metal(Zinc, 2, -0.762, None, NoReaction, Some(2), true,
        "Bratsch, p. 11: Zn2+ / Zn (c). Oxide: OpenStax 18.9"),
    metal(Iron, 2, -0.44, Some(0.771), NoReaction, None, true,
        "Bratsch, p. 9: Fe2+ / Fe (c), and Fe3+ / Fe2+"),
    metal(Nickel, 2, -0.236, None, NoReaction, Some(2), true,
        "Bratsch, p. 10: Ni2+ / Ni (c). Oxide: OpenStax 19.1"),
    metal(Tin, 2, -0.141, Some(0.142), NoReaction, None, true,
        "Bratsch, p. 13: Sn2+ / Sn (c), and Sn(OH)3+, H+ / Sn2+ for tin(IV)"),
    metal(Lead, 2, -0.126, None, NoReaction, Some(2), false,
        "Bratsch, p. 13: Pb2+ / Pb (c). Oxide: OpenStax 18.9. No reaction: a choice of the user"),
    metal(Copper, 2, 0.339, None, NoReaction, Some(2), true,
        "Bratsch, p. 11: Cu2+ / Cu (c). Oxide: OpenStax 19.1"),
    metal(Silver, 1, 0.7993, None, NoReaction, None, true,
        "Bratsch, p. 11: Ag+ / Ag (c). No oxide: OpenStax 19.1"),
    metal(Gold, 3, 1.50, None, NoReaction, None, true,
        "Bratsch, p. 11: Au3+ / Au (c), an estimated value. No oxide: OpenStax 19.1"),
];

/// The couple of each halogen and its halide ion: the element, the
/// potential and the source.
pub(crate) const HALOGENS: &[(Element, f64, &str)] = &[
    (Iodine, 0.535, "Bratsch, p. 15: I2 (c) / I-"),
    (Bromine, 1.078, "Bratsch, p. 15: Br2 (liq) / Br-"),
    (Chlorine, 1.3604, "Bratsch, p. 15: Cl2 (g) / Cl-"),
    (Fluorine, 2.890, "Bratsch, p. 15: F2 (g) / F-"),
];

/// The couple of the hydrogen ion and hydrogen. Bratsch, p. 3:
/// H+ / H2 (g). The value is 0 by definition.
pub(crate) const HYDROGEN: f64 = 0.0;

/// The couple of water and hydrogen in a basic solution, at pH 13.996.
/// Bratsch, p. 3, basic: H2O (liq) / H2 (g), OH-.
pub(crate) const WATER: f64 = -0.8280;

/// The couple of the nitrate ion in acid and nitric oxide. Bratsch, p. 13:
/// NO3-, H+ / NO (g).
pub(crate) const NITRATE: f64 = 0.955;

/// The couple of oxygen in acid and water. Bratsch, p. 14:
/// O2 (g), H+ / H2O (liq).
pub(crate) const OXYGEN: f64 = 1.2291;
