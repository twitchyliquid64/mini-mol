//! Solubility products of salts in water at 25 °C.
//!
//! The source of each row is **OpenStax J**: P. Flowers, K. Theopold,
//! R. Langley and W. R. Robinson, *Chemistry 2e*, OpenStax, 2019,
//! Appendix J, "Solubility Products"
//! (<https://openstax.org/books/chemistry-2e/pages/j-solubility-products>,
//! read on 2026-12-19). The `source` of each row gives the formula as the
//! appendix writes it.
//!
//! The table has only the rows of the appendix for a salt of one cation
//! and one anion that [`particles`](crate::particles) recognises, with no
//! water of crystallisation. So it does not have CaSO₄·2H₂O, MgCO₃·3H₂O,
//! Ba(OH)₂·8H₂O or Sr(OH)₂·8H₂O. The appendix has no row for Zn(OH)₂.

use mm_core::Element::{self, *};

use crate::ions::PolyatomicIon::{self, Carbonate, Hydroxide, Phosphate, Sulfate};

/// The anion of a row.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Anion {
    /// A monatomic anion: the element and the size of its charge.
    Monatomic(Element, i8),
    Polyatomic(PolyatomicIon),
}

use Anion::{Monatomic, Polyatomic};

/// One salt: the element and the charge of the cation, the anion, the
/// solubility product and the source.
pub(crate) type Row = (Element, i8, Anion, f64, &'static str);

#[rustfmt::skip]
pub(crate) const SOLUBILITY_PRODUCTS: &[Row] = &[
    (Aluminium, 3, Polyatomic(Hydroxide), 2e-32, "OpenStax J: Al(OH)3"),
    (Barium, 2, Polyatomic(Carbonate), 1.6e-9, "OpenStax J: BaCO3"),
    (Barium, 2, Polyatomic(Sulfate), 2.3e-8, "OpenStax J: BaSO4"),
    (Barium, 2, Monatomic(Fluorine, 1), 2.4e-5, "OpenStax J: BaF2"),
    (Barium, 2, Polyatomic(Phosphate), 6e-39, "OpenStax J: Ba3(PO4)2"),
    (Calcium, 2, Polyatomic(Hydroxide), 1.3e-6, "OpenStax J: Ca(OH)2"),
    (Calcium, 2, Polyatomic(Carbonate), 8.7e-9, "OpenStax J: CaCO3"),
    (Calcium, 2, Polyatomic(Phosphate), 1.3e-32, "OpenStax J: Ca3(PO4)2"),
    (Calcium, 2, Monatomic(Fluorine, 1), 4.0e-11, "OpenStax J: CaF2"),
    (Copper, 2, Polyatomic(Hydroxide), 2.2e-20, "OpenStax J: Cu(OH)2"),
    (Copper, 2, Monatomic(Sulfur, 2), 8.5e-45, "OpenStax J: CuS"),
    (Copper, 2, Polyatomic(Carbonate), 2.5e-10, "OpenStax J: CuCO3"),
    (Iron, 2, Polyatomic(Hydroxide), 1.8e-15, "OpenStax J: Fe(OH)2"),
    (Iron, 2, Polyatomic(Carbonate), 2.1e-11, "OpenStax J: FeCO3"),
    (Iron, 2, Monatomic(Sulfur, 2), 3.7e-19, "OpenStax J: FeS"),
    (Iron, 3, Polyatomic(Hydroxide), 4e-38, "OpenStax J: Fe(OH)3"),
    (Lead, 2, Polyatomic(Hydroxide), 1.2e-15, "OpenStax J: Pb(OH)2"),
    (Lead, 2, Monatomic(Fluorine, 1), 4e-8, "OpenStax J: PbF2"),
    (Lead, 2, Monatomic(Chlorine, 1), 1.6e-5, "OpenStax J: PbCl2"),
    (Lead, 2, Monatomic(Bromine, 1), 4.6e-6, "OpenStax J: PbBr2"),
    (Lead, 2, Monatomic(Iodine, 1), 1.4e-8, "OpenStax J: PbI2"),
    (Lead, 2, Polyatomic(Carbonate), 1.5e-15, "OpenStax J: PbCO3"),
    (Lead, 2, Monatomic(Sulfur, 2), 7e-29, "OpenStax J: PbS"),
    (Lead, 2, Polyatomic(Sulfate), 1.3e-8, "OpenStax J: PbSO4"),
    (Lead, 2, Polyatomic(Phosphate), 1e-54, "OpenStax J: Pb3(PO4)2"),
    (Magnesium, 2, Polyatomic(Hydroxide), 8.9e-12, "OpenStax J: Mg(OH)2"),
    (Magnesium, 2, Monatomic(Fluorine, 1), 6.4e-9, "OpenStax J: MgF2"),
    (Nickel, 2, Polyatomic(Hydroxide), 1.6e-16, "OpenStax J: Ni(OH)2"),
    (Nickel, 2, Polyatomic(Carbonate), 1.4e-7, "OpenStax J: NiCO3"),
    (Silver, 1, Monatomic(Chlorine, 1), 1.6e-10, "OpenStax J: AgCl"),
    (Silver, 1, Monatomic(Bromine, 1), 5.0e-13, "OpenStax J: AgBr"),
    (Silver, 1, Monatomic(Iodine, 1), 1.5e-16, "OpenStax J: AgI"),
    (Silver, 1, Monatomic(Sulfur, 2), 1.6e-49, "OpenStax J: Ag2S"),
    (Silver, 1, Polyatomic(Carbonate), 8.1e-12, "OpenStax J: Ag2CO3"),
    (Silver, 1, Polyatomic(Sulfate), 1.2e-5, "OpenStax J: Ag2SO4"),
    (Silver, 1, Polyatomic(Phosphate), 1.8e-18, "OpenStax J: Ag3PO4"),
    (Strontium, 2, Polyatomic(Carbonate), 7e-10, "OpenStax J: SrCO3"),
    (Strontium, 2, Polyatomic(Sulfate), 3.2e-7, "OpenStax J: SrSO4"),
    (Tin, 2, Polyatomic(Hydroxide), 3e-27, "OpenStax J: Sn(OH)2"),
    (Tin, 2, Monatomic(Sulfur, 2), 1e-26, "OpenStax J: SnS"),
    (Zinc, 2, Polyatomic(Carbonate), 2e-10, "OpenStax J: ZnCO3"),
];
