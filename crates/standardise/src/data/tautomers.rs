//! The transforms of [`tautomers`](crate::tautomers).
//!
//! Copied from
//! `Code/GraphMol/MolStandardize/TautomerCatalog/tautomerTransforms.in` of
//! RDKit 2026.09.3 (tag `Release_2026_09_3`,
//! <https://github.com/rdkit/rdkit>). The order, the names and the
//! patterns are those of RDKit. RDKit derived the transforms from Sitzmann
//! et al., <https://doi.org/10.1007/s10822-010-9346-4>.
//!
//! Copyright (C) 2021 Greg Landrum. This file is part of the RDKit.
//! BSD 3-Clause licence.

/// One transform: a hydrogen moves from the first atom of the pattern to
/// the last atom.
#[derive(Debug)]
pub(crate) struct Transform {
    pub(crate) name: &'static str,
    /// The pattern, as SMARTS with the extensions of RDKit.
    pub(crate) pattern: &'static str,
    /// The new order of each bond of the pattern, in the order of the
    /// pattern: `-`, `=` or `#`. If the text is empty, each single bond
    /// becomes a double bond and each double bond becomes a single bond.
    pub(crate) bonds: &'static str,
    /// The change of the charge of each atom of the pattern, in the order
    /// of the pattern: `+`, `-` or `0`. If the text is empty, no charge
    /// changes.
    pub(crate) charges: &'static str,
}

/// The transforms, in the order of RDKit.
#[rustfmt::skip]
pub(crate) const TRANSFORMS: &[Transform] = &[
    Transform { name: "1,3 (thio)keto/enol f", pattern: "[CX4!H0R{0-2}]-[C;z{1-2}]=[O,S,Se,Te;X1]", bonds: "", charges: "" },
    Transform { name: "1,3 (thio)keto/enol r", pattern: "[O,S,Se,Te;X2!H0]-[#6;z{1-2}]=[C,cz{0-1}R{0-1}]", bonds: "", charges: "" },
    Transform { name: "1,5 (thio)keto/enol f", pattern: "[CX4z0,NX3;!H0]-[C]=[C][Cz1H0]=[O,S,Se,Te;X1]", bonds: "", charges: "" },
    Transform { name: "1,5 (thio)keto/enol r", pattern: "[O,S,Se,Te;X2!H0]-[Cz1H0]=[C]-[C]=[Cz0,N]", bonds: "", charges: "" },
    Transform { name: "aliphatic imine f", pattern: "[CX4R{0-2}!H0]-[Cz1]=[NX2;N!H0,$(N-a)]", bonds: "", charges: "" },
    Transform { name: "aliphatic imine r", pattern: "[NX3;NH2,$([NH1]-a)]-[C;z{1-2}]=[CX3]", bonds: "", charges: "" },
    Transform { name: "special imine f", pattern: "[Nz0!H0]-[C]=[Cz0X3R0]", bonds: "", charges: "" },
    Transform { name: "special imine r", pattern: "[Cz0R0X4!H0]-[c]=[nz0]", bonds: "", charges: "" },
    Transform { name: "special imine r2", pattern: "[Cz0R0X4!H0]-[cr6](=[cr6])-[nr6H0z0]", bonds: "==-", charges: "" },
    Transform { name: "1,3 aromatic heteroatom H shift f", pattern: "[#7+0!H0]-[#6R1]=[O,#7X2+0]", bonds: "", charges: "" },
    Transform { name: "1,3 aromatic heteroatom H shift ", pattern: "[O,#7+0;!H0]-[#6R1]=[#7+0X2]", bonds: "", charges: "" },
    Transform { name: "1,3 heteroatom H shift", pattern: "[#7+0,S,O,Se,Te;!H0]-[#7X2,#6,#15X3H0]=[#7+0,#16,#8,Se,Te]", bonds: "", charges: "" },
    Transform { name: "1,5 aromatic heteroatom H shift", pattern: "[#7+0,#16,#8;!H0]-[#6,#7]=[#6]-[#6,#7]=[#7+0,#16,#8;H0]", bonds: "", charges: "" },
    Transform { name: "1,5 aromatic heteroatom H shift ", pattern: "[#7+0,#16,#8,Se,Te;!H0]-[#6,nX2]=[#6,nX2]-[#6,#7X2]=[#7X2+0,S,O,Se,Te]", bonds: "", charges: "" },
    Transform { name: "1,5 aromatic heteroatom H shift r", pattern: "[#7+0,S,O,Se,Te;!H0]-[#6,#7X2]=[#6,nX2]-[#6,nX2]=[#7+0,#16,#8,Se,Te]", bonds: "", charges: "" },
    Transform { name: "1,7 aromatic heteroatom H shift f", pattern: "[#7+0,#8,#16,Se,Te;!H0]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#6]-[#6,#7X2]=[#7X2+0,S,O,Se,Te,Cz0X3]", bonds: "", charges: "" },
    Transform { name: "1,7 aromatic heteroatom H shift r", pattern: "[#7+0,S,O,Se,Te,Cz0X4;!H0]-[#6,#7X2]=[#6]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[NX2,S,O,Se,Te]", bonds: "", charges: "" },
    Transform { name: "1,9 aromatic heteroatom H shift f", pattern: "[#7+0,O;!H0]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#7+0,O]", bonds: "", charges: "" },
    Transform { name: "1,11 aromatic heteroatom H shift f", pattern: "[#7+0,O;!H0]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#7X2+0,O]", bonds: "", charges: "" },
    Transform { name: "furanone f", pattern: "[O,S,N;!H0]-[#6z2r5]=,:[#6X3r5;$([#6]([#6;r5])=,:[#6X3r5])]", bonds: "", charges: "" },
    Transform { name: "furanone r", pattern: "[#6r5!H0;$([#6]([#6r5])[#6r5])][#6z2r5]=[O,S,N]", bonds: "", charges: "" },
    Transform { name: "keten/ynol f", pattern: "[C!H0]=[C]=[O,S,Se,Te;X1]", bonds: "#-", charges: "" },
    Transform { name: "keten/ynol r", pattern: "[O,S,Se,Te;!H0X2]-[C]#[C]", bonds: "==", charges: "" },
    Transform { name: "ionic nitro/aci-nitro f", pattern: "[C!H0]-[N+;$([N][O-])]=[O]", bonds: "", charges: "" },
    Transform { name: "ionic nitro/aci-nitro r", pattern: "[O!H0]-[N+;$([N][O-])]=[C]", bonds: "", charges: "" },
    Transform { name: "oxim/nitroso f", pattern: "[O!H0]-[Nz1]=[C]", bonds: "", charges: "" },
    Transform { name: "oxim/nitroso r", pattern: "[C!H0]-[Nz1]=[O]", bonds: "", charges: "" },
    Transform { name: "oxim/nitroso via phenol f", pattern: "[O!H0]-[N]=[C]-[C]=[C]-[C]=[OH0]", bonds: "", charges: "" },
    Transform { name: "oxim/nitroso via phenol r", pattern: "[O!H0]-[c]=,:[c][c]=,:[c]-[N]=[OH0]", bonds: "", charges: "" },
    Transform { name: "cyano/iso-cyanic acid f", pattern: "[O!H0]-[C]#[N]", bonds: "==", charges: "" },
    Transform { name: "cyano/iso-cyanic acid r", pattern: "[N!H0]=[C]=[O]", bonds: "#-", charges: "" },
    Transform { name: "formamidinesulfinic acid f", pattern: "[O,N;!H0]-[C]=[S,Se,Te;v6]=[O]", bonds: "=--", charges: "" },
    Transform { name: "formamidinesulfinic acid r", pattern: "[O!H0]-[S,Se,Te;v4]-[C]=[O,N]", bonds: "==-", charges: "" },
    Transform { name: "isocyanide f", pattern: "[C-0!H0]#[N+0]", bonds: "#", charges: "-+" },
    Transform { name: "isocyanide r", pattern: "[N+!H0]#[C-]", bonds: "#", charges: "-+" },
    Transform { name: "phosphonic acid f", pattern: "[OH]-[PX3H0]", bonds: "=", charges: "" },
    Transform { name: "phosphonic acid r", pattern: "[PX4H]=[O]", bonds: "-", charges: "" },
];
