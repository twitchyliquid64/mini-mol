//! The SMARTS patterns of the hydrogen bond donors and acceptors and of
//! the rotatable bonds.
//!
//! Copied from `Code/GraphMol/Descriptors/Lipinski.cpp` of RDKit 2026.09.3
//! (tag `Release_2026_09_3`, <https://github.com/rdkit/rdkit>): the
//! patterns of `NumHBD` (version 2.0.1), `NumHBA` (version 2.0.2), and
//! the strict pattern of `calcNumRotatableBonds` (version 3.2.0).
//!
//! Copyright (C) 2011-2013 Greg Landrum. This file is part of the RDKit.
//! BSD 3-Clause licence.

/// An atom that is a hydrogen bond donor (`CalcNumHBD`).
pub(crate) const DONOR: &str = "[N&!H0&v3,N&!H0&+1&v4,O&H1&+0,S&H1&+0,n&H1&+0]";

/// An atom that is a hydrogen bond acceptor (`CalcNumHBA`).
pub(crate) const ACCEPTOR: &str = concat!(
    "[$([O,S;H1;v2]-[!$(*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),$(",
    "[N;v3;!$(N-*=!@[O,N,P,S])]),$([nH0X2,o,s;+0])]",
);

/// A rotatable bond, by the strict definition (`NumRotatableBondsOptions::Strict`).
pub(crate) const ROTATABLE_STRICT: &str = concat!(
    "[!$(*#*)&!D1&!$(C(F)(F)F)&!$(C(Cl)(Cl)Cl)&!$(C(Br)(Br)Br)&!$(C([CH3])(",
    "[CH3])[CH3])&!$([CH3])&!$([CD3](=[N,O,S])-!@[#7,O,S!D1])&!$([#7,O,S!D1]-!@[CD3]=",
    "[N,O,S])&!$([CD3](=[N+])-!@[#7!D1])&!$([#7!D1]-!@[CD3]=[N+])]-,:;!@[!$",
    "(*#*)&!D1&!$(C(F)(F)F)&!$(C(Cl)(Cl)Cl)&!$(C(Br)(Br)Br)&!$(C([CH3])([",
    "CH3])[CH3])&!$([CH3])]",
);
