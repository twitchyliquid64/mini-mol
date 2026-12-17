//! A name for each basis set that the crate includes.

use std::sync::OnceLock;

use super::{BasisSet, BasisTable, Sto3g};

/// One of the basis sets that the crate includes. Use it to select a basis
/// set by name, for example from a command-line argument.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum IncludedBasis {
    /// STO-3G ([`Sto3g`]), the smallest and fastest.
    Sto3g,
    /// 6-31G ([`BasisTable::pople_6_31g`]), with two functions for each
    /// valence orbital.
    Pople631g,
    /// 6-31G* ([`BasisTable::pople_6_31g_star`]), which adds d functions to
    /// each atom except hydrogen and helium.
    Pople631gStar,
    /// cc-pVDZ ([`BasisTable::cc_pvdz`]), with spherical d functions, and p
    /// functions on hydrogen.
    CcPvdz,
    /// def2-TZVP ([`BasisTable::def2_tzvp`]), with three functions for each
    /// valence orbital and spherical d and f functions.
    Def2Tzvp,
    /// cc-pVTZ ([`BasisTable::cc_pvtz`]), with three functions for each
    /// valence orbital and spherical d and f functions. Hydrogen has d
    /// functions.
    CcPvtz,
}

impl IncludedBasis {
    /// All included basis sets, in ascending order of size.
    pub const ALL: [IncludedBasis; 6] = [
        IncludedBasis::Sto3g,
        IncludedBasis::Pople631g,
        IncludedBasis::Pople631gStar,
        IncludedBasis::CcPvdz,
        IncludedBasis::Def2Tzvp,
        IncludedBasis::CcPvtz,
    ];

    /// Returns the basis set. The first call for each basis set reads its
    /// table. Later calls return the same table.
    pub fn basis_set(self) -> &'static (dyn BasisSet + Sync) {
        /// Returns the table in `cell`, and reads it with `read` on the
        /// first call.
        fn cached(
            cell: &'static OnceLock<BasisTable>,
            read: fn() -> BasisTable,
        ) -> &'static BasisTable {
            cell.get_or_init(read)
        }
        static POPLE_6_31G: OnceLock<BasisTable> = OnceLock::new();
        static POPLE_6_31G_STAR: OnceLock<BasisTable> = OnceLock::new();
        static CC_PVDZ: OnceLock<BasisTable> = OnceLock::new();
        static DEF2_TZVP: OnceLock<BasisTable> = OnceLock::new();
        static CC_PVTZ: OnceLock<BasisTable> = OnceLock::new();
        match self {
            IncludedBasis::Sto3g => &Sto3g,
            IncludedBasis::Pople631g => cached(&POPLE_6_31G, BasisTable::pople_6_31g),
            IncludedBasis::Pople631gStar => cached(&POPLE_6_31G_STAR, BasisTable::pople_6_31g_star),
            IncludedBasis::CcPvdz => cached(&CC_PVDZ, BasisTable::cc_pvdz),
            IncludedBasis::Def2Tzvp => cached(&DEF2_TZVP, BasisTable::def2_tzvp),
            IncludedBasis::CcPvtz => cached(&CC_PVTZ, BasisTable::cc_pvtz),
        }
    }

    /// Returns the name of the basis set in lower case, for example
    /// `sto-3g` or `6-31g*`.
    pub const fn key(self) -> &'static str {
        match self {
            IncludedBasis::Sto3g => "sto-3g",
            IncludedBasis::Pople631g => "6-31g",
            IncludedBasis::Pople631gStar => "6-31g*",
            IncludedBasis::CcPvdz => "cc-pvdz",
            IncludedBasis::Def2Tzvp => "def2-tzvp",
            IncludedBasis::CcPvtz => "cc-pvtz",
        }
    }

    /// Returns the basis set whose [`key`](Self::key) is `key`, or `None`
    /// if there is no such basis set.
    pub fn from_key(key: &str) -> Option<IncludedBasis> {
        IncludedBasis::ALL
            .into_iter()
            .find(|basis| basis.key() == key)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_key_gives_its_basis_set() {
        assert!(
            IncludedBasis::ALL
                .into_iter()
                .all(|basis| IncludedBasis::from_key(basis.key()) == Some(basis))
        );
        assert_eq!(IncludedBasis::from_key("STO-3G"), None);
    }

    #[test]
    fn the_key_is_the_name_of_the_basis_set_in_lower_case() {
        assert!(
            IncludedBasis::ALL
                .into_iter()
                .all(|basis| basis.basis_set().name().to_lowercase() == basis.key())
        );
    }
}
