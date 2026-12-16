//! The topological polar surface area (TPSA) of Ertl, Rohde and Selzer
//! (J. Med. Chem. 2000, 43, 3714–3717).
//!
//! The contributions and the rules that select them are translated from
//! `getTPSAAtomContribs` in `Code/GraphMol/Descriptors/MolSurf.cpp` of
//! RDKit 2026.09.3 (tag `Release_2026_09_3`,
//! <https://github.com/rdkit/rdkit>). The rules are in the same order as
//! there, because the first rule that applies gives the contribution.
//!
//! Copyright (C) 2007-2023 Greg Landrum. This file is part of the RDKit.
//! BSD 3-Clause licence.

use mm_core::{AtomMap, AtomRef, BondOrder, Element};

use crate::{Descriptors, is_hydrogen};

/// The atoms that contribute to the polar surface area.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PolarAtoms {
    /// Nitrogen and oxygen, as in the original method. This is the default,
    /// as in RDKit.
    #[default]
    NitrogenOxygen,
    /// Nitrogen, oxygen, phosphorus and sulfur (RDKit's `includeSandP`).
    WithPhosphorusSulfur,
}

/// The neighbours and bonds of one atom, as the TPSA rules count them. A
/// bond to a hydrogen atom counts as a hydrogen, not as a neighbour or a
/// bond.
#[derive(Debug, Clone, Copy)]
struct Environment {
    neighbours: usize,
    hydrogens: usize,
    single: usize,
    double: usize,
    triple: usize,
    aromatic: usize,
    charge: i8,
    in_three_ring: bool,
}

impl Descriptors {
    /// Returns the topological polar surface area, in Å², as RDKit's
    /// `CalcTPSA`.
    ///
    /// The area is the sum of a contribution for each polar atom. The
    /// contribution depends on the element, the charge, the number of
    /// neighbours and hydrogens, and the orders of the bonds. `polar`
    /// selects the polar elements.
    pub fn tpsa(&self, polar: PolarAtoms) -> f64 {
        self.molecule
            .atoms()
            .map(|atom| self.tpsa_contribution(atom, polar))
            .sum()
    }

    /// Returns the contribution of each atom of the input molecule to
    /// [`tpsa`](Self::tpsa). A plain hydrogen atom contributes 0.
    pub fn tpsa_contributions(&self, polar: PolarAtoms) -> AtomMap<f64> {
        self.folded
            .iter()
            .map(|(_, folded)| {
                folded.map_or(0.0, |id| {
                    self.tpsa_contribution(self.molecule.atom(id), polar)
                })
            })
            .collect()
    }

    fn tpsa_contribution(&self, atom: AtomRef<'_>, polar: PolarAtoms) -> f64 {
        let e = self.environment(atom);
        match (atom.element(), polar) {
            (Some(Element::Nitrogen), _) => nitrogen(e).unwrap_or_else(|| {
                (30.5 - e.neighbours as f64 * 8.2 + e.hydrogens as f64 * 1.5).max(0.0)
            }),
            (Some(Element::Oxygen), _) => oxygen(e).unwrap_or_else(|| {
                (28.5 - e.neighbours as f64 * 8.6 + e.hydrogens as f64 * 1.5).max(0.0)
            }),
            (Some(Element::Phosphorus), PolarAtoms::WithPhosphorusSulfur) => {
                phosphorus(e).unwrap_or(0.0)
            }
            (Some(Element::Sulfur), PolarAtoms::WithPhosphorusSulfur) => sulfur(e).unwrap_or(0.0),
            _ => 0.0,
        }
    }

    fn environment(&self, atom: AtomRef<'_>) -> Environment {
        let mut e = Environment {
            neighbours: 0,
            hydrogens: usize::from(atom.hydrogens.expect("Descriptors::new checks the counts")),
            single: 0,
            double: 0,
            triple: 0,
            aromatic: 0,
            charge: atom.charge,
            in_three_ring: atom.rings().any(|ring| ring.len() == 3),
        };
        for (bond, other) in atom.bonds() {
            if is_hydrogen(other) {
                e.hydrogens += 1;
                continue;
            }
            e.neighbours += 1;
            if self.aromatic_bonds[bond.id()] {
                e.aromatic += 1;
                continue;
            }
            match bond.order() {
                BondOrder::Single => e.single += 1,
                BondOrder::Double => e.double += 1,
                BondOrder::Triple => e.triple += 1,
            }
        }
        e
    }
}

/// Returns the tabulated contribution of a nitrogen atom, or `None` if no
/// rule applies.
fn nitrogen(e: Environment) -> Option<f64> {
    let Environment {
        hydrogens: h,
        single: s,
        double: d,
        triple: t,
        aromatic: a,
        charge: q,
        in_three_ring: r3,
        ..
    } = e;
    match e.neighbours {
        1 => match () {
            _ if h == 0 && q == 0 && t == 1 => Some(23.79),
            _ if h == 1 && q == 0 && d == 1 => Some(23.85),
            _ if h == 2 && q == 0 && s == 1 => Some(26.02),
            _ if h == 2 && q == 1 && d == 1 => Some(25.59),
            _ if h == 3 && q == 1 && s == 1 => Some(27.64),
            _ => None,
        },
        2 => match () {
            _ if h == 0 && q == 0 && s == 1 && d == 1 => Some(12.36),
            _ if h == 0 && q == 0 && t == 1 && d == 1 => Some(13.60),
            _ if h == 1 && q == 0 && s == 2 && r3 => Some(21.94),
            _ if h == 1 && q == 0 && s == 2 && !r3 => Some(12.03),
            _ if h == 0 && q == 1 && t == 1 && s == 1 => Some(4.36),
            _ if h == 1 && q == 1 && d == 1 && s == 1 => Some(13.97),
            _ if h == 2 && q == 1 && s == 2 => Some(16.61),
            _ if h == 0 && q == 0 && a == 2 => Some(12.89),
            _ if h == 1 && q == 0 && a == 2 => Some(15.79),
            _ if h == 1 && q == 1 && a == 2 => Some(14.14),
            _ => None,
        },
        3 => match () {
            _ if h == 0 && q == 0 && s == 3 && r3 => Some(3.01),
            _ if h == 0 && q == 0 && s == 3 && !r3 => Some(3.24),
            _ if h == 0 && q == 0 && s == 1 && d == 2 => Some(11.68),
            _ if h == 0 && q == 1 && s == 2 && d == 1 => Some(3.01),
            _ if h == 1 && q == 1 && s == 3 => Some(4.44),
            _ if h == 0 && q == 0 && a == 3 => Some(4.41),
            _ if h == 0 && q == 0 && s == 1 && a == 2 => Some(4.93),
            _ if h == 0 && q == 0 && d == 1 && a == 2 => Some(8.39),
            _ if h == 0 && q == 1 && a == 3 => Some(4.10),
            _ if h == 0 && q == 1 && s == 1 && a == 2 => Some(3.88),
            _ => None,
        },
        4 if h == 0 && s == 4 && q == 1 => Some(0.0),
        _ => None,
    }
}

/// Returns the tabulated contribution of an oxygen atom, or `None` if no
/// rule applies.
fn oxygen(e: Environment) -> Option<f64> {
    let Environment {
        hydrogens: h,
        single: s,
        double: d,
        aromatic: a,
        charge: q,
        in_three_ring: r3,
        ..
    } = e;
    match e.neighbours {
        1 => match () {
            _ if h == 0 && q == 0 && d == 1 => Some(17.07),
            _ if h == 1 && q == 0 && s == 1 => Some(20.23),
            _ if h == 0 && q == -1 && s == 1 => Some(23.06),
            _ => None,
        },
        2 => match () {
            _ if h == 0 && q == 0 && s == 2 && r3 => Some(12.53),
            _ if h == 0 && q == 0 && s == 2 && !r3 => Some(9.23),
            _ if h == 0 && q == 0 && a == 2 => Some(13.14),
            _ => None,
        },
        _ => None,
    }
}

/// Returns the tabulated contribution of a phosphorus atom, or `None` if
/// no rule applies.
fn phosphorus(e: Environment) -> Option<f64> {
    let Environment {
        hydrogens: h,
        single: s,
        double: d,
        charge: q,
        ..
    } = e;
    match e.neighbours {
        2 if h == 0 && q == 0 && s == 1 && d == 1 => Some(34.14),
        3 if h == 0 && q == 0 && s == 3 => Some(13.59),
        3 if h == 1 && q == 0 && s == 2 && d == 1 => Some(23.47),
        4 if h == 0 && q == 0 && s == 3 && d == 1 => Some(9.81),
        _ => None,
    }
}

/// Returns the tabulated contribution of a sulfur atom, or `None` if no
/// rule applies.
fn sulfur(e: Environment) -> Option<f64> {
    let Environment {
        hydrogens: h,
        single: s,
        double: d,
        aromatic: a,
        charge: q,
        ..
    } = e;
    match e.neighbours {
        1 if h == 0 && q == 0 && d == 1 => Some(32.09),
        1 if h == 1 && q == 0 && s == 1 => Some(38.80),
        2 if h == 0 && q == 0 && s == 2 => Some(25.30),
        2 if h == 0 && q == 0 && a == 2 => Some(28.24),
        3 if h == 0 && q == 0 && a == 2 && d == 1 => Some(21.70),
        3 if h == 0 && q == 0 && s == 2 && d == 1 => Some(19.21),
        4 if h == 0 && q == 0 && s == 2 && d == 2 => Some(8.38),
        _ => None,
    }
}
