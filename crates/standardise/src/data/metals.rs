//! The patterns of [`disconnect_metals`](crate::disconnect_metals).
//!
//! Copied from `Code/GraphMol/MolStandardize/Metal.cpp` of RDKit 2026.09.3
//! (tag `Release_2026_09_3`, <https://github.com/rdkit/rdkit>), with the
//! default options of the `MetalDisconnector`: Grignard reagents are not
//! split, and a bond from a metal to an aromatic carbon is not removed.
//!
//! Copyright (C) 2018 Susan H. Leung. This file is part of the RDKit.
//! BSD 3-Clause licence.

/// A bond between a metal and nitrogen, oxygen or fluorine. The metal is
/// the first atom.
pub(crate) const METAL_TO_N_O_F: &str = concat!(
    "[Li,Na,K,Rb,Cs,Fr,Be,Mg,Ca,Sr,Ba,Ra,Sc,Ti,V,Cr,Mn,Fe,Co,",
    "Ni,Cu,Zn,Al,Ga,Y,Zr,Nb,Mo,Tc,Ru,Rh,Pd,Ag,Cd,In,Sn,Hf,Ta,",
    "W,Re,Os,Ir,Pt,Au,Hg,Tl,Pb,Bi]~[#7,#8,F]",
);

/// A bond between a transition metal or aluminium and another non-metal.
/// The metal is the first atom.
pub(crate) const METAL_TO_NON_METAL: &str = concat!(
    "[Al,Sc,Ti,V,Cr,Mn,Fe,Co,Ni,Cu,Zn,Y,Zr,Nb,Mo,Tc,Ru,Rh,Pd,Ag,Cd,Hf,Ta,",
    "W,Re,Os,Ir,Pt,Au]~",
    "[B,C,Si,P,As,Sb,S,Se,Te,Cl,Br,I,At]",
);
