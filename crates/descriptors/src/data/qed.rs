//! The patterns and parameters of QED, the quantitative estimate of
//! drug-likeness.
//!
//! Copied from `Code/GraphMol/Descriptors/QED.cpp` of RDKit 2026.09.3
//! (tag `Release_2026_09_3`, <https://github.com/rdkit/rdkit>), which has
//! the same lists as `rdkit/Chem/QED.py` of that release.
//!
//! Copyright (C) 2026 Glysade LLC and other RDKit contributors. This file
//! is part of the RDKit. BSD 3-Clause licence.

/// The parameters of one asymmetric double sigmoid (ADS) function, which
/// maps a property to a desirability.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Ads {
    pub(crate) a: f64,
    pub(crate) b: f64,
    pub(crate) c: f64,
    pub(crate) d: f64,
    pub(crate) e: f64,
    pub(crate) f: f64,
    pub(crate) d_max: f64,
}

/// The ADS functions of the eight properties, in the order molecular
/// weight, log P, acceptors, donors, polar surface area, rotatable bonds,
/// aromatic rings and alerts.
#[rustfmt::skip]
pub(crate) const ADS: [Ads; 8] = [
    Ads { a: 2.817065973, b: 392.5754953, c: 290.7489764, d: 2.419764353, e: 49.22325677, f: 65.37051707, d_max: 104.9805561 },
    Ads { a: 3.172690585, b: 137.8624751, c: 2.534937431, d: 4.581497897, e: 0.822739154, f: 0.576295591, d_max: 131.3186604 },
    Ads { a: 2.948620388, b: 160.4605972, c: 3.615294657, d: 4.435986202, e: 0.290141953, f: 1.300669958, d_max: 148.7763046 },
    Ads { a: 1.618662227, b: 1010.051101, c: 0.985094388, d: 0.000000001, e: 0.713820843, f: 0.920922555, d_max: 258.1632616 },
    Ads { a: 1.876861559, b: 125.2232657, c: 62.90773554, d: 87.83366614, e: 12.01999824, f: 28.51324732, d_max: 104.5686167 },
    Ads { a: 0.010000000, b: 272.4121427, c: 2.558379970, d: 1.565547684, e: 1.271567166, f: 2.758063707, d_max: 105.4420403 },
    Ads { a: 3.217788970, b: 957.7374108, c: 2.274627939, d: 0.000000001, e: 1.317690384, f: 0.375760881, d_max: 312.3372610 },
    Ads { a: 0.010000000, b: 1199.094025, c: -0.09002883, d: 0.000000001, e: 0.185904477, f: 0.875193782, d_max: 417.7253140 },
];

/// The weights of the eight properties in the default QED (`QEDWeightsMean`),
/// in the order of [`ADS`].
pub(crate) const WEIGHTS_MEAN: [f64; 8] = [0.66, 0.46, 0.05, 0.61, 0.06, 0.65, 0.48, 0.95];

/// The weights of the eight properties in QED with the maximal weights
/// (`QEDWeightsMax`).
pub(crate) const WEIGHTS_MAX: [f64; 8] = [0.50, 0.25, 0.00, 0.50, 0.00, 0.50, 0.25, 1.00];

/// The weights of the eight properties in QED with no weights
/// (`QEDWeightsNone`).
pub(crate) const WEIGHTS_NONE: [f64; 8] = [1.00; 8];

/// An aliphatic ring atom with a neighbour that is not aromatic. QED
/// removes these atoms and then counts the remaining rings as aromatic
/// rings.
pub(crate) const ALIPHATIC_RING_ATOM: &str = "[$([A;R][!a])]";

/// The acceptor patterns of QED. The acceptor count is the sum of the
/// numbers of matches of these patterns.
pub(crate) const ACCEPTORS: &[&str] = &[
    r"[oH0;X2]",
    r"[OH1;X2;v2]",
    r"[OH0;X2;v2]",
    r"[OH0;X1;v2]",
    r"[O-;X1]",
    r"[SH0;X2;v2]",
    r"[SH0;X1;v2]",
    r"[S-;X1]",
    r"[nH0;X2]",
    r"[NH0;X1;v3]",
    r"[$([N;+0;X3;v3]);!$(N[C,S]=O)]",
];

/// The structural alerts of QED: groups that make a molecule less
/// drug-like. The alert count is the number of patterns that match at
/// least once.
pub(crate) const ALERTS: &[&str] = &[
    r"*1[O,S,N]*1",
    r"[S,C](=[O,S])[F,Br,Cl,I]",
    r"[CX4][Cl,Br,I]",
    r"[#6]S(=O)(=O)O[#6]",
    r"[$([CH]),$(CC)]#CC(=O)[#6]",
    r"[$([CH]),$(CC)]#CC(=O)O[#6]",
    r"n[OH]",
    r"[$([CH]),$(CC)]#CS(=O)(=O)[#6]",
    r"C=C(C=O)C=O",
    r"n1c([F,Cl,Br,I])cccc1",
    r"[CH1](=O)",
    r"[#8][#8]",
    r"[C;!R]=[N;!R]",
    r"[N!R]=[N!R]",
    r"[#6](=O)[#6](=O)",
    r"[#16][#16]",
    r"[#7][NH2]",
    r"C(=O)N[NH2]",
    r"[#6]=S",
    r"[$([CH2]),$([CH][CX4]),$(C([CX4])[CX4])]=[$([CH2]),$([CH][CX4]),$(C([CX4])[CX4])]",
    r"C1(=[O,N])C=CC(=[O,N])C=C1",
    r"C1(=[O,N])C(=[O,N])C=CC=C1",
    r"a21aa3a(aa1aaaa2)aaaa3",
    r"a31a(a2a(aa1)aaaa2)aaaa3",
    r"a1aa2a3a(a1)A=AA=A3=AA=A2",
    r"c1cc([NH2])ccc1",
    r"[Hg,Fe,As,Sb,Zn,Se,se,Te,B,Si,Na,Ca,Ge,Ag,Mg,K,Ba,Sr,Be,Ti,Mo,Mn,Ru,Pd,Ni,Cu,Au,Cd,Al,Ga,Sn,Rh,Tl,Bi,Nb,Li,Pb,Hf,Ho]",
    r"I",
    r"OS(=O)(=O)[O-]",
    r"[N+](=O)[O-]",
    r"C(=O)N[OH]",
    r"C1NC(=O)NC(=O)1",
    r"[SH]",
    r"[S-]",
    r"c1ccc([Cl,Br,I,F])c([Cl,Br,I,F])c1[Cl,Br,I,F]",
    r"c1cc([Cl,Br,I,F])cc([Cl,Br,I,F])c1[Cl,Br,I,F]",
    r"[CR1]1[CR1][CR1][CR1][CR1][CR1][CR1]1",
    r"[CR1]1[CR1][CR1]cc[CR1][CR1]1",
    r"[CR2]1[CR2][CR2][CR2][CR2][CR2][CR2][CR2]1",
    r"[CR2]1[CR2][CR2]cc[CR2][CR2][CR2]1",
    r"[CH2R2]1N[CH2R2][CH2R2][CH2R2][CH2R2][CH2R2]1",
    r"[CH2R2]1N[CH2R2][CH2R2][CH2R2][CH2R2][CH2R2][CH2R2]1",
    r"C#C",
    r"[OR2,NR2]@[CR2]@[CR2]@[OR2,NR2]@[CR2]@[CR2]@[OR2,NR2]",
    r"[$([N+R]),$([n+R]),$([N+]=C)][O-]",
    r"[#6]=N[OH]",
    r"[#6]=NOC=O",
    r"[#6](=O)[CX4,CR0X3,O][#6](=O)",
    r"c1ccc2c(c1)ccc(=O)o2",
    r"[O+,o+,S+,s+]",
    r"N=C=O",
    r"[NX3,NX4][F,Cl,Br,I]",
    r"c1ccccc1OC(=O)[#6]",
    r"[CR0]=[CR0][CR0]=[CR0]",
    r"[C+,c+,C-,c-]",
    r"N=[N+]=[N-]",
    r"C12C(NC(N1)=O)CSC2",
    r"c1c([OH])c([OH,NH2,NH])ccc1",
    r"P",
    r"[N,O,S]C#N",
    r"C=C=O",
    r"[Si][F,Cl,Br,I]",
    r"[SX2]O",
    r"[SiR0,CR0](c1ccccc1)(c2ccccc2)(c3ccccc3)",
    r"O1CCCCC1OC2CCC3CCCCC3C2",
    r"N=[CR0][N,n,O,S]",
    r"[cR2]1[cR2][cR2]([Nv3X3,Nv4X4])[cR2][cR2][cR2]1[cR2]2[cR2][cR2][cR2]([Nv3X3,Nv4X4])[cR2][cR2]2",
    r"C=[C!r]C#N",
    r"[cR2]1[cR2]c([N+0X3R0,nX3R0])c([N+0X3R0,nX3R0])[cR2][cR2]1",
    r"[cR2]1[cR2]c([N+0X3R0,nX3R0])[cR2]c([N+0X3R0,nX3R0])[cR2]1",
    r"[cR2]1[cR2]c([N+0X3R0,nX3R0])[cR2][cR2]c1([N+0X3R0,nX3R0])",
    r"[OH]c1ccc([OH,NH2,NH])cc1",
    r"c1ccccc1OC(=O)O",
    r"[SX2H0][N]",
    r"c12ccccc1(SC(S)=N2)",
    r"c12ccccc1(SC(=S)N2)",
    r"c1nnnn1C=O",
    r"s1c(S)nnc1NC=O",
    r"S1C=CSC1=S",
    r"C(=O)Onnn",
    r"OS(=O)(=O)C(F)(F)F",
    r"N#CC[OH]",
    r"N#CC(=O)",
    r"S(=O)(=O)C#N",
    r"N[CH2]C#N",
    r"C1(=O)NCC1",
    r"S(=O)(=O)[O-,OH]",
    r"NC[F,Cl,Br,I]",
    r"C=[C!r]O",
    r"[NX2+0]=[O+0]",
    r"[OR0,NR0][OR0,NR0]",
    r"C(=O)O[C,H1].C(=O)O[C,H1].C(=O)O[C,H1]",
    r"[CX2R0][NX3R0]",
    r"c1ccccc1[C;!R]=[C;!R]c2ccccc2",
    r"[NX3R0,NX4R0,OR0,SX2R0][CX4][NX3R0,NX4R0,OR0,SX2R0]",
    r"[s,S,c,C,n,N,o,O]~[n+,N+](~[s,S,c,C,n,N,o,O])(~[s,S,c,C,n,N,o,O])~[s,S,c,C,n,N,o,O]",
    r"[s,S,c,C,n,N,o,O]~[nX3+,NX3+](~[s,S,c,C,n,N])~[s,S,c,C,n,N]",
    r"[*]=[N+]=[*]",
    r"[SX3](=O)[O-,OH]",
    r"N#N",
    r"F.F.F.F",
    r"[R0;D2][R0;D2][R0;D2][R0;D2]",
    r"[cR,CR]~C(=O)NC(=O)~[cR,CR]",
    r"C=!@CC=[O,S]",
    r"[#6,#8,#16][#6](=O)O[#6]",
    r"c[C;R0](=[O,S])[#6]",
    r"c[SX2][C;!R]",
    r"C=C=C",
    r"c1nc([F,Cl,Br,I,S])ncc1",
    r"c1ncnc([F,Cl,Br,I,S])c1",
    r"c1nc(c2c(n1)nc(n2)[F,Cl,Br,I])",
    r"[#6]S(=O)(=O)c1ccc(cc1)F",
    r"[15N]",
    r"[13C]",
    r"[18O]",
    r"[34S]",
];
