//! Every descriptor of a molecule as a list of names and values, for
//! output as a table or as JSON.

use std::fmt;

use crate::{Descriptors, PolarAtoms, QedWeights};

/// The value of one descriptor.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Value {
    /// A count or a charge.
    Integer(i64),
    /// A real number, such as a mass or an area.
    Real(f64),
    /// The value is not known. This occurs for a mass when an atom has an
    /// isotope with no known mass, and for each descriptor that uses that
    /// mass.
    Unknown,
}

impl Value {
    fn count(n: usize) -> Value {
        Value::Integer(i64::try_from(n).expect("a count of atoms or bonds fits in i64"))
    }
}

impl From<Option<f64>> for Value {
    fn from(value: Option<f64>) -> Value {
        value.map_or(Value::Unknown, Value::Real)
    }
}

/// Writes an integer as it is, a real number with four decimal places, and
/// an unknown value as `unknown`.
impl fmt::Display for Value {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Value::Integer(n) => write!(f, "{n}"),
            Value::Real(x) => write!(f, "{x:.4}"),
            Value::Unknown => f.write_str("unknown"),
        }
    }
}

/// One descriptor of a molecule.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Entry {
    /// The name of the descriptor in snake case, as the method that
    /// calculates it: `molecular_weight`, `tpsa`.
    pub name: &'static str,
    pub value: Value,
}

impl Descriptors {
    /// Returns every descriptor of the molecule, in a fixed order: masses,
    /// counts of atoms, the rule of five, surface area and log P, rings,
    /// stereo, and QED. TPSA, QED and the ring counts appear with their
    /// default options.
    ///
    /// ```
    /// use mm_descriptors::{Descriptors, Value};
    ///
    /// let ethanol = mm_parse::smiles::parse("CCO")?.into_molecule();
    /// let entries = Descriptors::new(&ethanol)?.entries();
    /// let donors = entries.iter().find(|e| e.name == "hbond_donors").unwrap();
    /// assert_eq!(donors.value, Value::Integer(1));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn entries(&self) -> Vec<Entry> {
        let count = Value::count;
        let real = Value::Real;
        [
            ("molecular_weight", self.molecular_weight().into()),
            ("exact_mass", self.exact_mass().into()),
            ("heavy_atoms", count(self.heavy_atoms())),
            ("heteroatoms", count(self.heteroatoms())),
            (
                "formal_charge",
                Value::Integer(i64::from(self.formal_charge())),
            ),
            ("hbond_donors", count(self.hbond_donors())),
            ("hbond_acceptors", count(self.hbond_acceptors())),
            ("lipinski_donors", count(self.lipinski_donors())),
            ("lipinski_acceptors", count(self.lipinski_acceptors())),
            ("lipinski_violations", count(self.lipinski_violations())),
            ("rotatable_bonds", count(self.rotatable_bonds())),
            ("tpsa", real(self.tpsa(PolarAtoms::NitrogenOxygen))),
            ("crippen_log_p", real(self.crippen_log_p())),
            ("crippen_mr", real(self.crippen_mr())),
            ("fraction_sp3", real(self.fraction_sp3())),
            ("rings", count(self.rings())),
            ("aromatic_rings", count(self.aromatic_rings())),
            ("aromatic_heterocycles", count(self.aromatic_heterocycles())),
            ("aromatic_carbocycles", count(self.aromatic_carbocycles())),
            ("aliphatic_rings", count(self.aliphatic_rings())),
            (
                "aliphatic_heterocycles",
                count(self.aliphatic_heterocycles()),
            ),
            ("aliphatic_carbocycles", count(self.aliphatic_carbocycles())),
            ("saturated_rings", count(self.saturated_rings())),
            (
                "saturated_heterocycles",
                count(self.saturated_heterocycles()),
            ),
            ("saturated_carbocycles", count(self.saturated_carbocycles())),
            ("heterocycles", count(self.heterocycles())),
            ("stereocentres", count(self.stereocentres())),
            (
                "unspecified_stereocentres",
                count(self.unspecified_stereocentres()),
            ),
            ("qed", self.qed(QedWeights::Mean).into()),
        ]
        .into_iter()
        .map(|(name, value)| Entry { name, value })
        .collect()
    }
}
