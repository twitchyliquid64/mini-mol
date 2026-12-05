//! The chemical elements mini-mol knows about.
//!
//! Every element through period 6 with a stable isotope, except the
//! lanthanides: hydrogen through bismuth, less technetium and the f-block
//! (lanthanum through lutetium). Each [`Element`] is one, and its properties
//! are read off it with methods rather than looked up in a separate table.
//!
//! The property values come from the `mendeleev` Python package, one source
//! for all of them, so they agree with each other if not always with every
//! other table: Pauling electronegativities in particular vary by source.

use crate::periodic::{Block, Group, Period};

/// Defines [`Element`] and its property methods from one table, so everything known
/// about an element sits on one row rather than being spread across a `match`
/// per property.
macro_rules! elements {
    ($(
        $variant:ident {
            number: $number:literal,
            symbol: $symbol:literal,
            name: $name:literal,
            period: $period:literal,
            group: $group:literal,
            valence_electrons: $valence_electrons:literal,
            weight: $weight:literal,
            electronegativity: $electronegativity:expr,
            normal_valences: $normal_valences:expr,
            van_der_waals_radius: $van_der_waals_radius:literal,
            covalent_radius: $covalent_radius:literal,
        }
    )*) => {
        /// A chemical element. The discriminant is the atomic number.
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
        #[repr(u8)]
        pub enum Element {
            $($variant = $number,)*
        }

        impl Element {
            /// Every element, in order of atomic number.
            pub const ALL: &[Element] = &[$(Element::$variant,)*];

            /// The number of protons in the nucleus.
            pub const fn atomic_number(self) -> u8 {
                self as u8
            }

            /// The element's symbol, as written in a formula: `"C"`, `"Cl"`.
            pub const fn symbol(self) -> &'static str {
                match self { $(Element::$variant => $symbol,)* }
            }

            /// The element's IUPAC name in lowercase: `"carbon"`, `"chlorine"`.
            pub const fn name(self) -> &'static str {
                match self { $(Element::$variant => $name,)* }
            }

            /// The periodic table row, which is also the principal quantum
            /// number of the valence shell.
            pub const fn period(self) -> Period {
                match self { $(Element::$variant => Period($period),)* }
            }

            /// The periodic table column.
            pub const fn group(self) -> Group {
                match self { $(Element::$variant => Group($group),)* }
            }

            /// The number of electrons in the outermost (valence) shell of the
            /// ground-state atom. For the transition metals this counts the
            /// outer `s` electrons only, not the `d` electrons beneath them,
            /// so palladium, whose 5s is empty, has 0.
            pub const fn valence_electrons(self) -> u8 {
                match self { $(Element::$variant => $valence_electrons,)* }
            }

            /// The IUPAC conventional standard atomic weight, in daltons.
            pub const fn atomic_weight(self) -> f64 {
                match self { $(Element::$variant => $weight,)* }
            }

            /// Pauling electronegativity, or `None` for the noble gases that
            /// have none assigned.
            pub const fn electronegativity(self) -> Option<f64> {
                match self { $(Element::$variant => $electronegativity,)* }
            }

            /// The van der Waals radius, in ångströms: half of how near two
            /// atoms of the element come when they are not bonded. Two
            /// atoms nearer than the sum of theirs are in each other's way.
            pub const fn van_der_waals_radius(self) -> f64 {
                match self { $(Element::$variant => $van_der_waals_radius,)* }
            }

            /// The covalent radius, in ångströms: what the element adds to
            /// the length of a single bond. A carbon and an oxygen bonded
            /// are about the sum of theirs apart.
            ///
            /// Cordero's values, of 2008, one for each element: where he
            /// gives several, this is the 0.73 of an sp² carbon, and for
            /// a metal with a low and a high spin radius, as iron has,
            /// the mean of the two.
            pub const fn covalent_radius(self) -> f64 {
                match self { $(Element::$variant => $covalent_radius,)* }
            }

            /// The numbers of bonds a neutral atom of the element normally
            /// forms, lowest first, used to infer implicit hydrogens. A bond
            /// counts its order: a double bond is 2.
            ///
            /// For B, C, N, O, P, S and the halogens these are exactly the
            /// OpenSMILES "organic subset" valences, so inference agrees with
            /// every other SMILES reader. That is why the halogens list only 1
            /// and not the 3, 5 and 7 of their oxyacids, and nitrogen lists a
            /// 5 for nitro groups written without charges. The other main-group
            /// elements have their textbook valences.
            ///
            /// The transition metals of groups 3 through 11 return an empty
            /// slice: they form a varying number of bonds depending on what
            /// they are bonded to, so no count of hydrogens can be inferred
            /// from their bonds. Group 12 (zinc, cadmium, mercury) forms two.
            pub const fn normal_valences(self) -> &'static [u8] {
                match self { $(Element::$variant => $normal_valences,)* }
            }

            /// How many hydrogens a neutral atom of this element carries when
            /// its bonds to other atoms sum to `bond_sum` and nothing says
            /// otherwise: enough to bring it up to the smallest of its
            /// [normal valences](Self::normal_valences) at least `bond_sum`.
            ///
            /// An atom already past all of them gets none, as SMILES says.
            /// `None` if the element has no normal valences, so there is
            /// nothing to infer from.
            pub fn implicit_hydrogens(self, bond_sum: u8) -> Option<u8> {
                let valences = self.normal_valences();
                if valences.is_empty() {
                    return None;
                }
                Some(
                    valences
                        .iter()
                        .find(|&&valence| valence >= bond_sum)
                        .map_or(0, |&valence| valence - bond_sum),
                )
            }

            /// Parses an element symbol. Case matters, as it does in a formula:
            /// `"Co"` is cobalt and `"CO"` is not a symbol at all.
            pub fn from_symbol(symbol: &str) -> Option<Element> {
                match symbol {
                    $($symbol => Some(Element::$variant),)*
                    _ => None,
                }
            }
        }
    };
}

elements! {
    Hydrogen   { number: 1,  symbol: "H",  name: "hydrogen",   period: 1, group: 1,  valence_electrons: 1, weight: 1.008,   electronegativity: Some(2.20), normal_valences: &[1], van_der_waals_radius: 1.10, covalent_radius: 0.31, }
    Helium     { number: 2,  symbol: "He", name: "helium",     period: 1, group: 18, valence_electrons: 2, weight: 4.0026,  electronegativity: None,       normal_valences: &[0], van_der_waals_radius: 1.40, covalent_radius: 0.28, }
    Lithium    { number: 3,  symbol: "Li", name: "lithium",    period: 2, group: 1,  valence_electrons: 1, weight: 6.94,    electronegativity: Some(0.98), normal_valences: &[1], van_der_waals_radius: 1.82, covalent_radius: 1.28, }
    Beryllium  { number: 4,  symbol: "Be", name: "beryllium",  period: 2, group: 2,  valence_electrons: 2, weight: 9.012,   electronegativity: Some(1.57), normal_valences: &[2], van_der_waals_radius: 1.53, covalent_radius: 0.96, }
    Boron      { number: 5,  symbol: "B",  name: "boron",      period: 2, group: 13, valence_electrons: 3, weight: 10.81,   electronegativity: Some(2.04), normal_valences: &[3], van_der_waals_radius: 1.92, covalent_radius: 0.84, }
    Carbon     { number: 6,  symbol: "C",  name: "carbon",     period: 2, group: 14, valence_electrons: 4, weight: 12.011,  electronegativity: Some(2.55), normal_valences: &[4], van_der_waals_radius: 1.70, covalent_radius: 0.73, }
    Nitrogen   { number: 7,  symbol: "N",  name: "nitrogen",   period: 2, group: 15, valence_electrons: 5, weight: 14.007,  electronegativity: Some(3.04), normal_valences: &[3, 5], van_der_waals_radius: 1.55, covalent_radius: 0.71, }
    Oxygen     { number: 8,  symbol: "O",  name: "oxygen",     period: 2, group: 16, valence_electrons: 6, weight: 15.999,  electronegativity: Some(3.44), normal_valences: &[2], van_der_waals_radius: 1.52, covalent_radius: 0.66, }
    Fluorine   { number: 9,  symbol: "F",  name: "fluorine",   period: 2, group: 17, valence_electrons: 7, weight: 18.998,  electronegativity: Some(3.98), normal_valences: &[1], van_der_waals_radius: 1.47, covalent_radius: 0.57, }
    Neon       { number: 10, symbol: "Ne", name: "neon",       period: 2, group: 18, valence_electrons: 8, weight: 20.180,  electronegativity: None,       normal_valences: &[0], van_der_waals_radius: 1.54, covalent_radius: 0.58, }
    Sodium     { number: 11, symbol: "Na", name: "sodium",     period: 3, group: 1,  valence_electrons: 1, weight: 22.990,  electronegativity: Some(0.93), normal_valences: &[1], van_der_waals_radius: 2.27, covalent_radius: 1.66, }
    Magnesium  { number: 12, symbol: "Mg", name: "magnesium",  period: 3, group: 2,  valence_electrons: 2, weight: 24.305,  electronegativity: Some(1.31), normal_valences: &[2], van_der_waals_radius: 1.73, covalent_radius: 1.41, }
    Aluminium  { number: 13, symbol: "Al", name: "aluminium",  period: 3, group: 13, valence_electrons: 3, weight: 26.982,  electronegativity: Some(1.61), normal_valences: &[3], van_der_waals_radius: 1.84, covalent_radius: 1.21, }
    Silicon    { number: 14, symbol: "Si", name: "silicon",    period: 3, group: 14, valence_electrons: 4, weight: 28.085,  electronegativity: Some(1.90), normal_valences: &[4], van_der_waals_radius: 2.10, covalent_radius: 1.11, }
    Phosphorus { number: 15, symbol: "P",  name: "phosphorus", period: 3, group: 15, valence_electrons: 5, weight: 30.974,  electronegativity: Some(2.19), normal_valences: &[3, 5], van_der_waals_radius: 1.80, covalent_radius: 1.07, }
    Sulfur     { number: 16, symbol: "S",  name: "sulfur",     period: 3, group: 16, valence_electrons: 6, weight: 32.06,   electronegativity: Some(2.58), normal_valences: &[2, 4, 6], van_der_waals_radius: 1.80, covalent_radius: 1.05, }
    Chlorine   { number: 17, symbol: "Cl", name: "chlorine",   period: 3, group: 17, valence_electrons: 7, weight: 35.45,   electronegativity: Some(3.16), normal_valences: &[1], van_der_waals_radius: 1.75, covalent_radius: 1.02, }
    Argon      { number: 18, symbol: "Ar", name: "argon",      period: 3, group: 18, valence_electrons: 8, weight: 39.95,   electronegativity: None,       normal_valences: &[0], van_der_waals_radius: 1.88, covalent_radius: 1.06, }
    Potassium  { number: 19, symbol: "K",  name: "potassium",  period: 4, group: 1,  valence_electrons: 1, weight: 39.098,  electronegativity: Some(0.82), normal_valences: &[1], van_der_waals_radius: 2.75, covalent_radius: 2.03, }
    Calcium    { number: 20, symbol: "Ca", name: "calcium",    period: 4, group: 2,  valence_electrons: 2, weight: 40.078,  electronegativity: Some(1.00), normal_valences: &[2], van_der_waals_radius: 2.31, covalent_radius: 1.76, }
    Scandium   { number: 21, symbol: "Sc", name: "scandium",   period: 4, group: 3,  valence_electrons: 2, weight: 44.956,  electronegativity: Some(1.36), normal_valences: &[], van_der_waals_radius: 2.15, covalent_radius: 1.70, }
    Titanium   { number: 22, symbol: "Ti", name: "titanium",   period: 4, group: 4,  valence_electrons: 2, weight: 47.867,  electronegativity: Some(1.54), normal_valences: &[], van_der_waals_radius: 2.11, covalent_radius: 1.60, }
    Vanadium   { number: 23, symbol: "V",  name: "vanadium",   period: 4, group: 5,  valence_electrons: 2, weight: 50.941,  electronegativity: Some(1.63), normal_valences: &[], van_der_waals_radius: 2.07, covalent_radius: 1.53, }
    Chromium   { number: 24, symbol: "Cr", name: "chromium",   period: 4, group: 6,  valence_electrons: 1, weight: 51.996,  electronegativity: Some(1.66), normal_valences: &[], van_der_waals_radius: 2.06, covalent_radius: 1.39, }
    Manganese  { number: 25, symbol: "Mn", name: "manganese",  period: 4, group: 7,  valence_electrons: 2, weight: 54.938,  electronegativity: Some(1.55), normal_valences: &[], van_der_waals_radius: 2.05, covalent_radius: 1.50, }
    Iron       { number: 26, symbol: "Fe", name: "iron",       period: 4, group: 8,  valence_electrons: 2, weight: 55.845,  electronegativity: Some(1.83), normal_valences: &[], van_der_waals_radius: 2.04, covalent_radius: 1.42, }
    Cobalt     { number: 27, symbol: "Co", name: "cobalt",     period: 4, group: 9,  valence_electrons: 2, weight: 58.933,  electronegativity: Some(1.88), normal_valences: &[], van_der_waals_radius: 2.00, covalent_radius: 1.38, }
    Nickel     { number: 28, symbol: "Ni", name: "nickel",     period: 4, group: 10, valence_electrons: 2, weight: 58.693,  electronegativity: Some(1.91), normal_valences: &[], van_der_waals_radius: 1.97, covalent_radius: 1.24, }
    Copper     { number: 29, symbol: "Cu", name: "copper",     period: 4, group: 11, valence_electrons: 1, weight: 63.546,  electronegativity: Some(1.90), normal_valences: &[], van_der_waals_radius: 1.96, covalent_radius: 1.32, }
    Zinc       { number: 30, symbol: "Zn", name: "zinc",       period: 4, group: 12, valence_electrons: 2, weight: 65.38,   electronegativity: Some(1.65), normal_valences: &[2], van_der_waals_radius: 2.01, covalent_radius: 1.22, }
    Gallium    { number: 31, symbol: "Ga", name: "gallium",    period: 4, group: 13, valence_electrons: 3, weight: 69.723,  electronegativity: Some(1.81), normal_valences: &[3], van_der_waals_radius: 1.87, covalent_radius: 1.22, }
    Germanium  { number: 32, symbol: "Ge", name: "germanium",  period: 4, group: 14, valence_electrons: 4, weight: 72.63,   electronegativity: Some(2.01), normal_valences: &[4], van_der_waals_radius: 2.11, covalent_radius: 1.20, }
    Arsenic    { number: 33, symbol: "As", name: "arsenic",    period: 4, group: 15, valence_electrons: 5, weight: 74.922,  electronegativity: Some(2.18), normal_valences: &[3, 5], van_der_waals_radius: 1.85, covalent_radius: 1.19, }
    Selenium   { number: 34, symbol: "Se", name: "selenium",   period: 4, group: 16, valence_electrons: 6, weight: 78.971,  electronegativity: Some(2.55), normal_valences: &[2, 4, 6], van_der_waals_radius: 1.90, covalent_radius: 1.20, }
    Bromine    { number: 35, symbol: "Br", name: "bromine",    period: 4, group: 17, valence_electrons: 7, weight: 79.904,  electronegativity: Some(2.96), normal_valences: &[1], van_der_waals_radius: 1.85, covalent_radius: 1.20, }
    Krypton    { number: 36, symbol: "Kr", name: "krypton",    period: 4, group: 18, valence_electrons: 8, weight: 83.798,  electronegativity: None,       normal_valences: &[0], van_der_waals_radius: 2.02, covalent_radius: 1.16, }
    Rubidium   { number: 37, symbol: "Rb", name: "rubidium",   period: 5, group: 1,  valence_electrons: 1, weight: 85.468,  electronegativity: Some(0.82), normal_valences: &[1], van_der_waals_radius: 3.03, covalent_radius: 2.20, }
    Strontium  { number: 38, symbol: "Sr", name: "strontium",  period: 5, group: 2,  valence_electrons: 2, weight: 87.62,   electronegativity: Some(0.95), normal_valences: &[2], van_der_waals_radius: 2.49, covalent_radius: 1.95, }
    Yttrium    { number: 39, symbol: "Y",  name: "yttrium",    period: 5, group: 3,  valence_electrons: 2, weight: 88.906,  electronegativity: Some(1.22), normal_valences: &[], van_der_waals_radius: 2.32, covalent_radius: 1.90, }
    Zirconium  { number: 40, symbol: "Zr", name: "zirconium",  period: 5, group: 4,  valence_electrons: 2, weight: 91.224,  electronegativity: Some(1.33), normal_valences: &[], van_der_waals_radius: 2.23, covalent_radius: 1.75, }
    Niobium    { number: 41, symbol: "Nb", name: "niobium",    period: 5, group: 5,  valence_electrons: 1, weight: 92.906,  electronegativity: Some(1.60), normal_valences: &[], van_der_waals_radius: 2.18, covalent_radius: 1.64, }
    Molybdenum { number: 42, symbol: "Mo", name: "molybdenum", period: 5, group: 6,  valence_electrons: 1, weight: 95.95,   electronegativity: Some(2.16), normal_valences: &[], van_der_waals_radius: 2.17, covalent_radius: 1.54, }
    Ruthenium  { number: 44, symbol: "Ru", name: "ruthenium",  period: 5, group: 8,  valence_electrons: 1, weight: 101.07,  electronegativity: Some(2.20), normal_valences: &[], van_der_waals_radius: 2.13, covalent_radius: 1.46, }
    Rhodium    { number: 45, symbol: "Rh", name: "rhodium",    period: 5, group: 9,  valence_electrons: 1, weight: 102.906, electronegativity: Some(2.28), normal_valences: &[], van_der_waals_radius: 2.10, covalent_radius: 1.42, }
    Palladium  { number: 46, symbol: "Pd", name: "palladium",  period: 5, group: 10, valence_electrons: 0, weight: 106.42,  electronegativity: Some(2.20), normal_valences: &[], van_der_waals_radius: 2.10, covalent_radius: 1.39, }
    Silver     { number: 47, symbol: "Ag", name: "silver",     period: 5, group: 11, valence_electrons: 1, weight: 107.868, electronegativity: Some(1.93), normal_valences: &[], van_der_waals_radius: 2.11, covalent_radius: 1.45, }
    Cadmium    { number: 48, symbol: "Cd", name: "cadmium",    period: 5, group: 12, valence_electrons: 2, weight: 112.414, electronegativity: Some(1.69), normal_valences: &[2], van_der_waals_radius: 2.18, covalent_radius: 1.44, }
    Indium     { number: 49, symbol: "In", name: "indium",     period: 5, group: 13, valence_electrons: 3, weight: 114.818, electronegativity: Some(1.78), normal_valences: &[3], van_der_waals_radius: 1.93, covalent_radius: 1.42, }
    Tin        { number: 50, symbol: "Sn", name: "tin",        period: 5, group: 14, valence_electrons: 4, weight: 118.71,  electronegativity: Some(1.96), normal_valences: &[2, 4], van_der_waals_radius: 2.17, covalent_radius: 1.39, }
    Antimony   { number: 51, symbol: "Sb", name: "antimony",   period: 5, group: 15, valence_electrons: 5, weight: 121.76,  electronegativity: Some(2.05), normal_valences: &[3, 5], van_der_waals_radius: 2.06, covalent_radius: 1.39, }
    Tellurium  { number: 52, symbol: "Te", name: "tellurium",  period: 5, group: 16, valence_electrons: 6, weight: 127.6,   electronegativity: Some(2.10), normal_valences: &[2, 4, 6], van_der_waals_radius: 2.06, covalent_radius: 1.38, }
    Iodine     { number: 53, symbol: "I",  name: "iodine",     period: 5, group: 17, valence_electrons: 7, weight: 126.90,  electronegativity: Some(2.66), normal_valences: &[1], van_der_waals_radius: 1.98, covalent_radius: 1.39, }
    Xenon      { number: 54, symbol: "Xe", name: "xenon",      period: 5, group: 18, valence_electrons: 8, weight: 131.293, electronegativity: Some(2.60), normal_valences: &[0, 2, 4, 6], van_der_waals_radius: 2.16, covalent_radius: 1.40, }
    Caesium    { number: 55, symbol: "Cs", name: "caesium",    period: 6, group: 1,  valence_electrons: 1, weight: 132.905, electronegativity: Some(0.79), normal_valences: &[1], van_der_waals_radius: 3.43, covalent_radius: 2.44, }
    Barium     { number: 56, symbol: "Ba", name: "barium",     period: 6, group: 2,  valence_electrons: 2, weight: 137.327, electronegativity: Some(0.89), normal_valences: &[2], van_der_waals_radius: 2.68, covalent_radius: 2.15, }
    Hafnium    { number: 72, symbol: "Hf", name: "hafnium",    period: 6, group: 4,  valence_electrons: 2, weight: 178.49,  electronegativity: Some(1.30), normal_valences: &[], van_der_waals_radius: 2.23, covalent_radius: 1.75, }
    Tantalum   { number: 73, symbol: "Ta", name: "tantalum",   period: 6, group: 5,  valence_electrons: 2, weight: 180.948, electronegativity: Some(1.50), normal_valences: &[], van_der_waals_radius: 2.22, covalent_radius: 1.70, }
    Tungsten   { number: 74, symbol: "W",  name: "tungsten",   period: 6, group: 6,  valence_electrons: 2, weight: 183.84,  electronegativity: Some(1.70), normal_valences: &[], van_der_waals_radius: 2.18, covalent_radius: 1.62, }
    Rhenium    { number: 75, symbol: "Re", name: "rhenium",    period: 6, group: 7,  valence_electrons: 2, weight: 186.207, electronegativity: Some(1.90), normal_valences: &[], van_der_waals_radius: 2.16, covalent_radius: 1.51, }
    Osmium     { number: 76, symbol: "Os", name: "osmium",     period: 6, group: 8,  valence_electrons: 2, weight: 190.23,  electronegativity: Some(2.20), normal_valences: &[], van_der_waals_radius: 2.16, covalent_radius: 1.44, }
    Iridium    { number: 77, symbol: "Ir", name: "iridium",    period: 6, group: 9,  valence_electrons: 2, weight: 192.217, electronegativity: Some(2.20), normal_valences: &[], van_der_waals_radius: 2.13, covalent_radius: 1.41, }
    Platinum   { number: 78, symbol: "Pt", name: "platinum",   period: 6, group: 10, valence_electrons: 1, weight: 195.084, electronegativity: Some(2.20), normal_valences: &[], van_der_waals_radius: 2.13, covalent_radius: 1.36, }
    Gold       { number: 79, symbol: "Au", name: "gold",       period: 6, group: 11, valence_electrons: 1, weight: 196.967, electronegativity: Some(2.40), normal_valences: &[], van_der_waals_radius: 2.14, covalent_radius: 1.36, }
    Mercury    { number: 80, symbol: "Hg", name: "mercury",    period: 6, group: 12, valence_electrons: 2, weight: 200.592, electronegativity: Some(1.90), normal_valences: &[2], van_der_waals_radius: 2.23, covalent_radius: 1.32, }
    Thallium   { number: 81, symbol: "Tl", name: "thallium",   period: 6, group: 13, valence_electrons: 3, weight: 204.38,  electronegativity: Some(1.80), normal_valences: &[1, 3], van_der_waals_radius: 1.96, covalent_radius: 1.45, }
    Lead       { number: 82, symbol: "Pb", name: "lead",       period: 6, group: 14, valence_electrons: 4, weight: 207.2,   electronegativity: Some(1.80), normal_valences: &[2, 4], van_der_waals_radius: 2.02, covalent_radius: 1.46, }
    Bismuth    { number: 83, symbol: "Bi", name: "bismuth",    period: 6, group: 15, valence_electrons: 5, weight: 208.98,  electronegativity: Some(1.90), normal_valences: &[3, 5], van_der_waals_radius: 2.07, covalent_radius: 1.48, }
}

impl Element {
    /// The periodic table block: which subshell the element's highest-energy
    /// electrons fill.
    pub const fn block(self) -> Block {
        match (self, self.group().number()) {
            // Helium sits over the noble gases but fills only 1s.
            (Element::Helium, _) | (_, 1 | 2) => Block::S,
            (_, 3..=12) => Block::D,
            _ => Block::P,
        }
    }

    /// Whether the element is a metal: the s- and d-blocks, less hydrogen
    /// and helium, and the p-block metals aluminium, gallium, indium,
    /// tin, thallium, lead and bismuth.
    pub const fn is_metal(self) -> bool {
        use Element::*;
        match self.block() {
            Block::S => !matches!(self, Hydrogen | Helium),
            Block::D => true,
            _ => matches!(
                self,
                Aluminium | Gallium | Indium | Tin | Thallium | Lead | Bismuth
            ),
        }
    }

    /// Parses an element's name, ignoring ASCII case: `"carbon"`, `"Carbon"`.
    /// Besides the names [`Element::name`] returns, the spellings
    /// `"aluminum"`, `"sulphur"` and `"cesium"` are accepted.
    pub fn from_name(name: &str) -> Option<Element> {
        let name = name.to_ascii_lowercase();
        match name.as_str() {
            "aluminum" => Some(Element::Aluminium),
            "sulphur" => Some(Element::Sulfur),
            "cesium" => Some(Element::Caesium),
            _ => Element::ALL
                .iter()
                .copied()
                .find(|element| element.name() == name),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symbols_and_names_round_trip() {
        for &element in Element::ALL {
            assert_eq!(Element::from_symbol(element.symbol()), Some(element));
            assert_eq!(Element::from_name(element.name()), Some(element));
        }
    }

    #[test]
    fn all_is_sorted_by_atomic_number() {
        assert!(Element::ALL.is_sorted_by_key(|element| element.atomic_number()));
    }

    #[test]
    fn symbols_are_case_sensitive() {
        assert_eq!(Element::from_symbol("C"), Some(Element::Carbon));
        assert_eq!(Element::from_symbol("Cl"), Some(Element::Chlorine));
        assert_eq!(Element::from_symbol("c"), None);
        assert_eq!(Element::from_symbol("CL"), None);
        assert_eq!(Element::from_symbol(""), None);
    }

    #[test]
    fn names_ignore_case_and_accept_variant_spellings() {
        assert_eq!(Element::from_name("Carbon"), Some(Element::Carbon));
        assert_eq!(Element::from_name("OXYGEN"), Some(Element::Oxygen));
        assert_eq!(Element::from_name("aluminum"), Some(Element::Aluminium));
        assert_eq!(Element::from_name("Sulphur"), Some(Element::Sulfur));
        assert_eq!(Element::from_name("cesium"), Some(Element::Caesium));
        assert_eq!(Element::from_name("unobtainium"), None);
    }

    #[test]
    fn main_group_valence_electrons_follow_the_group() {
        for &element in Element::ALL {
            let expected = match (element, element.group().number()) {
                (Element::Helium, _) => 2,
                (_, g @ 1..=2) => g,
                (_, g @ 13..=18) => g - 10,
                _ => continue, // transition metals
            };
            assert_eq!(element.valence_electrons(), expected, "{element:?}");
        }
    }

    #[test]
    fn radii() {
        let [h, c, o, fe] = [
            Element::Hydrogen,
            Element::Carbon,
            Element::Oxygen,
            Element::Iron,
        ];
        assert_eq!(c.van_der_waals_radius(), 1.70);
        assert_eq!(h.van_der_waals_radius(), 1.10);
        // A C-O single bond is about 1.4 Å, and an O-H about 0.97.
        assert!((c.covalent_radius() + o.covalent_radius() - 1.4).abs() < 0.05);
        assert!((o.covalent_radius() + h.covalent_radius() - 0.97).abs() < 0.05);
        assert_eq!(fe.covalent_radius(), 1.42);
        for &element in Element::ALL {
            let (bonded, apart) = (element.covalent_radius(), element.van_der_waals_radius());
            assert!(0.2 < bonded && bonded < apart && apart < 3.5, "{element:?}");
        }
    }

    #[test]
    fn metals() {
        let metals = Element::ALL.iter().filter(|e| e.is_metal()).count();
        assert_eq!(metals, 45);
        assert!(Element::Sodium.is_metal() && Element::Zinc.is_metal() && Element::Tin.is_metal());
        assert!(!Element::Hydrogen.is_metal() && !Element::Silicon.is_metal());
    }

    #[test]
    fn carbon() {
        let c = Element::Carbon;
        assert_eq!(c.atomic_number(), 6);
        assert_eq!(c.period(), 2);
        assert_eq!(c.group(), 14);
        assert_eq!(c.group().cas(), "IVA");
        assert_eq!(c.block(), Block::P);
        assert_eq!(c.valence_electrons(), 4);
        assert_eq!(c.normal_valences(), &[4]);
        assert_eq!(c.electronegativity(), Some(2.55));
    }

    #[test]
    fn implicit_hydrogens_take_the_smallest_valence_that_fits() {
        let s = Element::Sulfur; // normal valences 2, 4, 6
        assert_eq!(s.implicit_hydrogens(0), Some(2)); // H2S
        assert_eq!(s.implicit_hydrogens(1), Some(1)); // thiol
        assert_eq!(s.implicit_hydrogens(3), Some(1)); // up to 4
        assert_eq!(s.implicit_hydrogens(4), Some(0)); // sulfoxide
        assert_eq!(s.implicit_hydrogens(6), Some(0)); // sulfone
        assert_eq!(Element::Carbon.implicit_hydrogens(0), Some(4)); // methane
    }

    #[test]
    fn main_group_elements_have_normal_valences() {
        for &element in Element::ALL {
            let main_group = element.group().is_main_group();
            let has_valences = !element.normal_valences().is_empty();
            // Group 12 counts too: d-block, but always two bonds.
            let expected = main_group || element.group() == 12;
            assert_eq!(has_valences, expected, "{element:?}");
            assert!(element.normal_valences().is_sorted(), "{element:?}");
        }
    }

    #[test]
    fn implicit_hydrogens_for_simple_hydrides() {
        assert_eq!(Element::Hydrogen.implicit_hydrogens(0), Some(1)); // H2
        assert_eq!(Element::Hydrogen.implicit_hydrogens(1), Some(0));
        assert_eq!(Element::Silicon.implicit_hydrogens(0), Some(4)); // silane
        assert_eq!(Element::Selenium.implicit_hydrogens(0), Some(2)); // H2Se
        assert_eq!(Element::Neon.implicit_hydrogens(0), Some(0));
    }

    #[test]
    fn table_periods_and_groups_are_in_range() {
        // The table builds these directly, skipping the range check.
        for &element in Element::ALL {
            assert!(Period::new(element.period().number()).is_some());
            assert!(Group::new(element.group().number()).is_some());
        }
    }

    #[test]
    fn blocks() {
        assert_eq!(Element::Hydrogen.block(), Block::S);
        assert_eq!(Element::Helium.block(), Block::S);
        assert_eq!(Element::Neon.block(), Block::P);
        assert_eq!(Element::Calcium.block(), Block::S);
        assert_eq!(Element::Iron.block(), Block::D);
        assert_eq!(Element::Zinc.block(), Block::D);
        assert_eq!(Element::Platinum.block(), Block::D);
        assert_eq!(Element::Caesium.block(), Block::S);
        assert_eq!(Element::Bismuth.block(), Block::P);
        assert_eq!(Element::Iodine.block(), Block::P);
    }

    #[test]
    fn implicit_hydrogens_past_every_valence_is_zero() {
        assert_eq!(Element::Carbon.implicit_hydrogens(5), Some(0));
        assert_eq!(Element::Sulfur.implicit_hydrogens(7), Some(0));
    }

    #[test]
    fn implicit_hydrogens_without_normal_valences_is_unknown() {
        assert_eq!(Element::Iron.implicit_hydrogens(2), None);
        assert_eq!(Element::Copper.implicit_hydrogens(1), None);
    }
}
