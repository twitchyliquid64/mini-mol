//! The six feature definitions of the feature invariants of FCFP.
//!
//! Copied from `smartsPatterns` in
//! `Code/GraphMol/Fingerprints/FingerprintUtil.cpp` of RDKit 2026.09.3
//! (tag `Release_2026_09_3`, <https://github.com/rdkit/rdkit>). The order
//! is the order of RDKit: pattern `i` sets bit `i` of the invariant.
//!
//! Copyright (C) 2018-2025 Boran Adas and other RDKit contributors. This
//! file is part of the RDKit. BSD 3-Clause licence.

/// A hydrogen bond donor.
pub(crate) const DONOR: &str = "[$([N;!H0;v3,v4&+1]),$([O,S;H1;+0]),n&H1&+0]";

/// A hydrogen bond acceptor.
pub(crate) const ACCEPTOR: &str = concat!(
    "[$([O,S;H1;v2;!$(*-*=[O,N,P,S])]),",
    "$([O,S;H0;v2]),",
    "$([O,S;-]),",
    "$([N;v3;!$(N-*=[O,N,P,S])]),",
    "n&H0&+0,",
    "$([o,s;+0;!$([o,s]:n);!$([o,s]:c:n)])]",
);

/// An aromatic atom.
pub(crate) const AROMATIC: &str = "[a]";

/// A halogen.
pub(crate) const HALOGEN: &str = "[F,Cl,Br,I]";

/// A basic group.
pub(crate) const BASIC: &str = concat!(
    "[#7;+,",
    "$([N;H2&+0][$([C,a]);!$([C,a](=O))]),",
    "$([N;H1&+0]([$([C,a]);!$([C,a](=O))])[$([C,a]);!$([C,a](=O))]),",
    "$([N;H0&+0]([C;!$(C(=O))])([C;!$(C(=O))])[C;!$(C(=O))])]",
);

/// An acidic group.
pub(crate) const ACIDIC: &str = "[$([C,S](=[O,S,P])-[O;H1,-1])]";

/// The six definitions, in the order of RDKit.
pub(crate) const ALL: [&str; 6] = [DONOR, ACCEPTOR, AROMATIC, HALOGEN, BASIC, ACIDIC];
