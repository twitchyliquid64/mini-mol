//! Amino acid residues, and the peptides they make.

use std::sync::OnceLock;

use mm_algo::{fragment, neutralise};
use mm_core::{
    AtomId, AtomMap, AtomRef, BondOrder, Element, Locants, Molecule, Neighbour, UnknownHydrogens,
    Winding,
};

use crate::atoms::AminoAtom;
use crate::chain::{Chain, Unit, chains, names};
use crate::named::{Named, reference};
use crate::sequence::AminoSequence;

/// The twenty amino acids of the standard genetic code.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum AminoAcid {
    Ala,
    Arg,
    Asn,
    Asp,
    Cys,
    Gln,
    Glu,
    Gly,
    His,
    Ile,
    Leu,
    Lys,
    Met,
    Phe,
    Pro,
    Ser,
    Thr,
    Trp,
    Tyr,
    Val,
}

/// Each amino acid with its letter, name, and itself written as SMILES,
/// in each form its side chain is met in that is not a [`Variant`].
/// A form of an amino acid as SMILES, and the name of each atom in the
/// order written.
type Form = (&'static str, &'static str);

const TABLE: [(AminoAcid, char, &str, &[Form]); 20] = [
    (
        AminoAcid::Ala,
        'A',
        "alanine",
        &[("N[C@@H](C)C(=O)O", "N CA CB C O OXT")],
    ),
    (
        AminoAcid::Arg,
        'R',
        "arginine",
        // The guanidine's double bond to the end, or to the chain.
        &[
            (
                "N[C@@H](CCCNC(=N)N)C(=O)O",
                "N CA CB CG CD NE CZ NH2 NH1 C O OXT",
            ),
            (
                "N[C@@H](CCCN=C(N)N)C(=O)O",
                "N CA CB CG CD NE CZ NH1 NH2 C O OXT",
            ),
            // Charged, for when the hydrogens are atoms and the charge
            // cannot be taken off.
            (
                "N[C@@H](CCCNC(N)=[NH2+])C(=O)O",
                "N CA CB CG CD NE CZ NH1 NH2 C O OXT",
            ),
            (
                "N[C@@H](CCC[NH+]=C(N)N)C(=O)O",
                "N CA CB CG CD NE CZ NH1 NH2 C O OXT",
            ),
        ],
    ),
    (
        AminoAcid::Asn,
        'N',
        "asparagine",
        &[("N[C@@H](CC(=O)N)C(=O)O", "N CA CB CG OD1 ND2 C O OXT")],
    ),
    (
        AminoAcid::Asp,
        'D',
        "aspartic acid",
        &[("N[C@@H](CC(=O)O)C(=O)O", "N CA CB CG OD1 OD2 C O OXT")],
    ),
    (
        AminoAcid::Cys,
        'C',
        "cysteine",
        &[("N[C@@H](CS)C(=O)O", "N CA CB SG C O OXT")],
    ),
    (
        AminoAcid::Gln,
        'Q',
        "glutamine",
        &[("N[C@@H](CCC(=O)N)C(=O)O", "N CA CB CG CD OE1 NE2 C O OXT")],
    ),
    (
        AminoAcid::Glu,
        'E',
        "glutamic acid",
        &[("N[C@@H](CCC(=O)O)C(=O)O", "N CA CB CG CD OE1 OE2 C O OXT")],
    ),
    (
        AminoAcid::Gly,
        'G',
        "glycine",
        &[("NCC(=O)O", "N CA C O OXT")],
    ),
    (
        AminoAcid::His,
        'H',
        "histidine",
        // The other tautomer is a [`Variant`].
        &[(
            "N[C@@H](Cc1c[nH]cn1)C(=O)O",
            "N CA CB CG CD2 NE2 CE1 ND1 C O OXT",
        )],
    ),
    (
        AminoAcid::Ile,
        'I',
        "isoleucine",
        &[("N[C@@H]([C@@H](C)CC)C(=O)O", "N CA CB CG2 CG1 CD1 C O OXT")],
    ),
    (
        AminoAcid::Leu,
        'L',
        "leucine",
        &[("N[C@@H](CC(C)C)C(=O)O", "N CA CB CG CD1 CD2 C O OXT")],
    ),
    (
        AminoAcid::Lys,
        'K',
        "lysine",
        &[
            ("N[C@@H](CCCCN)C(=O)O", "N CA CB CG CD CE NZ C O OXT"),
            // Charged, as for arginine.
            ("N[C@@H](CCCC[NH3+])C(=O)O", "N CA CB CG CD CE NZ C O OXT"),
        ],
    ),
    (
        AminoAcid::Met,
        'M',
        "methionine",
        &[("N[C@@H](CCSC)C(=O)O", "N CA CB CG SD CE C O OXT")],
    ),
    (
        AminoAcid::Phe,
        'F',
        "phenylalanine",
        &[(
            "N[C@@H](Cc1ccccc1)C(=O)O",
            "N CA CB CG CD1 CE1 CZ CE2 CD2 C O OXT",
        )],
    ),
    (
        AminoAcid::Pro,
        'P',
        "proline",
        &[("N1CCC[C@H]1C(=O)O", "N CD CG CB CA C O OXT")],
    ),
    (
        AminoAcid::Ser,
        'S',
        "serine",
        &[("N[C@@H](CO)C(=O)O", "N CA CB OG C O OXT")],
    ),
    (
        AminoAcid::Thr,
        'T',
        "threonine",
        &[("N[C@@H]([C@H](O)C)C(=O)O", "N CA CB OG1 CG2 C O OXT")],
    ),
    (
        AminoAcid::Trp,
        'W',
        "tryptophan",
        &[(
            "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O",
            "N CA CB CG CD1 NE1 CE2 CZ2 CH2 CZ3 CE3 CD2 C O OXT",
        )],
    ),
    (
        AminoAcid::Tyr,
        'Y',
        "tyrosine",
        &[(
            "N[C@@H](Cc1ccc(O)cc1)C(=O)O",
            "N CA CB CG CD1 CE1 CZ OH CE2 CD2 C O OXT",
        )],
    ),
    (
        AminoAcid::Val,
        'V',
        "valine",
        &[("N[C@@H](C(C)C)C(=O)O", "N CA CB CG1 CG2 C O OXT")],
    ),
];

impl AminoAcid {
    /// All twenty, in alphabetical order of their three-letter codes.
    pub const ALL: [AminoAcid; 20] = {
        let mut all = [AminoAcid::Ala; 20];
        let mut i = 0;
        while i < 20 {
            all[i] = TABLE[i].0;
            i += 1;
        }
        all
    };

    /// The one-letter code: `A` for alanine.
    pub const fn letter(self) -> char {
        TABLE[self as usize].1
    }

    /// The three-letter code: `Ala`.
    pub fn code(self) -> String {
        format!("{self:?}")
    }

    /// The name in lowercase: `alanine`.
    pub const fn name(self) -> &'static str {
        TABLE[self as usize].2
    }

    /// The amino acid with one-letter code `letter`, in either case.
    pub fn from_letter(letter: char) -> Option<AminoAcid> {
        let letter = letter.to_ascii_uppercase();
        TABLE.iter().find(|row| row.1 == letter).map(|row| row.0)
    }

    /// The free L-amino acid as SMILES, neutral.
    pub const fn smiles(self) -> &'static str {
        TABLE[self as usize].3[0].0
    }

    /// The side chain on its own, neutral: everything on the α carbon but
    /// the backbone and its hydrogen. Glycine's is the empty molecule.
    ///
    /// The bond to the α carbon is cut and not capped, so that atom is a
    /// hydrogen short: alanine's is `[CH3]`, serine's `[CH2]O`. Proline's
    /// is short at both ends, `[CH2]C[CH2]`, being bonded to the nitrogen
    /// too. A centre that the α carbon was a neighbour of is not kept, so
    /// isoleucine's and threonine's have no stereo.
    pub fn side_chain(self) -> Molecule {
        let (mol, side) = reference_side(self.smiles());
        fragment(&mol, &side.atoms)
    }
}

/// A form one of the twenty is met in that is worth telling apart: a
/// tautomer or bridge, or a side chain changed after the protein was made.
/// Each belongs to one amino acid, [`Variant::amino_acid`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Variant {
    /// Histidine with its ring hydrogen on Nδ1, the nitrogen nearer the
    /// backbone.
    HisDelta,
    /// Histidine with its ring hydrogen on Nε2.
    HisEpsilon,
    /// Histidine with a hydrogen on both ring nitrogens, charged.
    HisProtonated,
    /// Cysteine whose sulfur is in a disulfide bridge: half of a cystine.
    CysDisulfide,
    Phosphoserine,
    Phosphothreonine,
    Phosphotyrosine,
    /// Cysteine with selenium for its sulfur.
    Selenocysteine,
    /// Methionine with selenium for its sulfur.
    Selenomethionine,
    MethionineSulfoxide,
    /// Proline with an OH on its γ carbon.
    Hydroxyproline,
    /// Lysine with an acetyl group on its side chain nitrogen.
    Acetyllysine,
    /// Glutamic acid whose side chain has closed onto its own nitrogen.
    Pyroglutamate,
    /// Arginine with an oxygen for its guanidine's =NH.
    Citrulline,
}

/// Each variant with the amino acid it is a form of, its name, and that
/// amino acid in this form as SMILES.
const VARIANTS: [(Variant, AminoAcid, &str, &str, &str); 14] = [
    (
        Variant::HisDelta,
        AminoAcid::His,
        "histidine (Nδ1-H)",
        "N[C@@H](Cc1cnc[nH]1)C(=O)O",
        "N CA CB CG CD2 NE2 CE1 ND1 C O OXT",
    ),
    (
        Variant::HisEpsilon,
        AminoAcid::His,
        "histidine (Nε2-H)",
        "N[C@@H](Cc1c[nH]cn1)C(=O)O",
        "N CA CB CG CD2 NE2 CE1 ND1 C O OXT",
    ),
    (
        Variant::HisProtonated,
        AminoAcid::His,
        "histidine (protonated)",
        "N[C@@H](Cc1c[nH]c[nH+]1)C(=O)O",
        "N CA CB CG CD2 NE2 CE1 ND1 C O OXT",
    ),
    (
        Variant::CysDisulfide,
        AminoAcid::Cys,
        "cysteine (disulfide)",
        "N[C@@H](C[S])C(=O)O",
        "N CA CB SG C O OXT",
    ),
    (
        Variant::Phosphoserine,
        AminoAcid::Ser,
        "phosphoserine",
        "N[C@@H](COP(=O)(O)O)C(=O)O",
        "N CA CB OG - - - - C O OXT",
    ),
    (
        Variant::Phosphothreonine,
        AminoAcid::Thr,
        "phosphothreonine",
        "N[C@@H]([C@H](OP(=O)(O)O)C)C(=O)O",
        "N CA CB OG1 - - - - CG2 C O OXT",
    ),
    (
        Variant::Phosphotyrosine,
        AminoAcid::Tyr,
        "phosphotyrosine",
        "N[C@@H](Cc1ccc(OP(=O)(O)O)cc1)C(=O)O",
        "N CA CB CG CD1 CE1 CZ OH - - - - CE2 CD2 C O OXT",
    ),
    (
        Variant::Selenocysteine,
        AminoAcid::Cys,
        "selenocysteine",
        "N[C@@H](C[SeH])C(=O)O",
        "N CA CB - C O OXT",
    ),
    (
        Variant::Selenomethionine,
        AminoAcid::Met,
        "selenomethionine",
        "N[C@@H](CC[Se]C)C(=O)O",
        "N CA CB CG - CE C O OXT",
    ),
    (
        Variant::MethionineSulfoxide,
        AminoAcid::Met,
        "methionine sulfoxide",
        "N[C@@H](CCS(C)=O)C(=O)O",
        "N CA CB CG SD CE - C O OXT",
    ),
    (
        Variant::Hydroxyproline,
        AminoAcid::Pro,
        "hydroxyproline",
        "C1[C@H](CN[C@@H]1C(=O)O)O",
        "CB CG CD N CA C O OXT -",
    ),
    (
        Variant::Acetyllysine,
        AminoAcid::Lys,
        "acetyllysine",
        "N[C@@H](CCCCNC(C)=O)C(=O)O",
        "N CA CB CG CD CE NZ - - - C O OXT",
    ),
    (
        Variant::Pyroglutamate,
        AminoAcid::Glu,
        "pyroglutamic acid",
        "O=C1CC[C@H](N1)C(=O)O",
        "OE1 CD CG CB CA N C O OXT",
    ),
    (
        Variant::Citrulline,
        AminoAcid::Arg,
        "citrulline",
        "N[C@@H](CCCNC(N)=O)C(=O)O",
        "N CA CB CG CD NE CZ - - C O OXT",
    ),
];

impl Variant {
    /// Every variant, in the order they are declared.
    pub const ALL: [Variant; 14] = {
        let mut all = [Variant::HisDelta; 14];
        let mut i = 0;
        while i < 14 {
            all[i] = VARIANTS[i].0;
            i += 1;
        }
        all
    };

    /// The amino acid this is a form of.
    pub const fn amino_acid(self) -> AminoAcid {
        VARIANTS[self as usize].1
    }

    /// The name in lowercase: `phosphoserine`.
    pub const fn name(self) -> &'static str {
        VARIANTS[self as usize].2
    }

    /// The free L-amino acid in this form as SMILES. The half cystine of
    /// [`Variant::CysDisulfide`] is written with its sulfur a bond short.
    pub const fn smiles(self) -> &'static str {
        VARIANTS[self as usize].3
    }

    /// Whether this is a changed side chain, with atoms the amino acid
    /// does not have, and not a tautomer or a bridge.
    pub const fn is_modification(self) -> bool {
        !matches!(
            self,
            Variant::HisDelta
                | Variant::HisEpsilon
                | Variant::HisProtonated
                | Variant::CysDisulfide
        )
    }
}

/// An α-amino acid that is not one of the twenty, nor a form of one: a
/// building block of peptides made by chemists, or by enzymes other than
/// the ribosome. Its D form and its N-methyl form are not listed apart:
/// they are this with [`Chirality::D`] or [`Residue::n_methyl`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Noncanonical {
    /// 2,6-Dimethyltyrosine, of opioid peptides such as elamipretide.
    Dmt,
    /// 2-Aminoisobutyric acid, with two methyls on its α carbon.
    Aib,
    /// 2-Aminobutyric acid.
    Abu,
    Norvaline,
    Norleucine,
    Ornithine,
    /// 2,4-Diaminobutyric acid, of the polymyxins.
    Dab,
    /// 2,3-Diaminopropionic acid.
    Dap,
    Homocysteine,
    /// 3-Cyclohexylalanine.
    Cha,
    /// 3-(2-Naphthyl)alanine.
    Nal2,
    /// 1,2,3,4-Tetrahydroisoquinoline-3-carboxylic acid: phenylalanine
    /// with its ring closed onto its nitrogen.
    Tic,
}

/// A noncanonical amino acid, its parent, abbreviation, name, SMILES and
/// atom names: a row of [`NONCANONICAL`].
type NoncanonicalRow = (
    Noncanonical,
    Option<AminoAcid>,
    &'static str,
    &'static str,
    &'static str,
    &'static str,
);

/// Each noncanonical amino acid with the amino acid it is made from or
/// named after, its abbreviation, its name, and itself as the free
/// L-amino acid in SMILES, with the names of its atoms. Where it has a
/// parent its atoms are named as the parent's are, and the atoms it adds
/// have none; where it has none, only the atoms that cannot be mistaken
/// for one another have names.
const NONCANONICAL: [NoncanonicalRow; 12] = [
    (
        Noncanonical::Dmt,
        Some(AminoAcid::Tyr),
        "Dmt",
        "2,6-dimethyltyrosine",
        "N[C@@H](Cc1c(C)cc(O)cc1C)C(=O)O",
        "N CA CB CG CD1 - CE1 CZ OH CE2 CD2 - C O OXT",
    ),
    (
        Noncanonical::Aib,
        None,
        "Aib",
        "2-aminoisobutyric acid",
        "NC(C)(C)C(=O)O",
        "N CA - - C O OXT",
    ),
    (
        Noncanonical::Abu,
        None,
        "Abu",
        "2-aminobutyric acid",
        "N[C@@H](CC)C(=O)O",
        "N CA CB CG C O OXT",
    ),
    (
        Noncanonical::Norvaline,
        None,
        "Nva",
        "norvaline",
        "N[C@@H](CCC)C(=O)O",
        "N CA CB CG CD C O OXT",
    ),
    (
        Noncanonical::Norleucine,
        None,
        "Nle",
        "norleucine",
        "N[C@@H](CCCC)C(=O)O",
        "N CA CB CG CD CE C O OXT",
    ),
    (
        Noncanonical::Ornithine,
        None,
        "Orn",
        "ornithine",
        "N[C@@H](CCCN)C(=O)O",
        "N CA CB CG CD NE C O OXT",
    ),
    (
        Noncanonical::Dab,
        None,
        "Dab",
        "2,4-diaminobutyric acid",
        "N[C@@H](CCN)C(=O)O",
        "N CA CB CG - C O OXT",
    ),
    (
        Noncanonical::Dap,
        None,
        "Dap",
        "2,3-diaminopropionic acid",
        "N[C@@H](CN)C(=O)O",
        "N CA CB - C O OXT",
    ),
    (
        Noncanonical::Homocysteine,
        None,
        "Hcy",
        "homocysteine",
        "N[C@@H](CCS)C(=O)O",
        "N CA CB CG SD C O OXT",
    ),
    (
        Noncanonical::Cha,
        None,
        "Cha",
        "3-cyclohexylalanine",
        "N[C@@H](CC1CCCCC1)C(=O)O",
        "N CA CB CG - - - - - C O OXT",
    ),
    (
        Noncanonical::Nal2,
        None,
        "2-Nal",
        "3-(2-naphthyl)alanine",
        "N[C@@H](Cc1ccc2ccccc2c1)C(=O)O",
        "N CA CB CG - - - - - - - - - C O OXT",
    ),
    (
        Noncanonical::Tic,
        Some(AminoAcid::Phe),
        "Tic",
        "tetrahydroisoquinoline-3-carboxylic acid",
        "N1[C@@H](Cc2ccccc2C1)C(=O)O",
        "N CA CB CG - - - - - - C O OXT",
    ),
];

impl Noncanonical {
    /// Every noncanonical amino acid, in the order they are declared.
    pub const ALL: [Noncanonical; 12] = {
        let mut all = [Noncanonical::Dmt; 12];
        let mut i = 0;
        while i < 12 {
            all[i] = NONCANONICAL[i].0;
            i += 1;
        }
        all
    };

    /// The amino acid this is made from or named after, if it is one of
    /// the twenty with something added: tyrosine for
    /// [`Dmt`](Noncanonical::Dmt).
    pub const fn parent(self) -> Option<AminoAcid> {
        NONCANONICAL[self as usize].1
    }

    /// The abbreviation peptide chemists write it as: `Dmt`, `Orn`.
    pub const fn code(self) -> &'static str {
        NONCANONICAL[self as usize].2
    }

    /// The name in lowercase: `2,6-dimethyltyrosine`.
    pub const fn name(self) -> &'static str {
        NONCANONICAL[self as usize].3
    }

    /// The free L-amino acid as SMILES.
    pub const fn smiles(self) -> &'static str {
        NONCANONICAL[self as usize].4
    }
}

/// What a residue's side chain makes it. Which mirror image it is, and
/// what is on its nitrogen, are told apart from this: D-arginine is
/// [`Standard`](SideChain::Standard)`(Arg)` with [`Chirality::D`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum SideChain {
    /// One of the twenty, as proteins have it.
    Standard(AminoAcid),
    /// One of the twenty in a form with a name of its own. Still that
    /// amino acid, and written with its letter.
    Variant(Variant),
    /// An amino acid that is not one of the twenty, written `X`.
    Noncanonical(Noncanonical),
}

impl SideChain {
    /// The amino acid this is, whatever form it is in: `None` for a
    /// noncanonical one, which is none of the twenty.
    pub const fn amino_acid(self) -> Option<AminoAcid> {
        match self {
            SideChain::Standard(amino_acid) => Some(amino_acid),
            SideChain::Variant(variant) => Some(variant.amino_acid()),
            SideChain::Noncanonical(_) => None,
        }
    }

    /// The amino acid this is, or is made from: tyrosine for
    /// phosphotyrosine and for 2,6-dimethyltyrosine. `None` for one that
    /// comes from none of them. The atoms have the names they have in it.
    pub const fn parent(self) -> Option<AminoAcid> {
        match self {
            SideChain::Noncanonical(noncanonical) => noncanonical.parent(),
            _ => self.amino_acid(),
        }
    }

    /// The name in lowercase: `serine`, `phosphoserine`.
    pub const fn name(self) -> &'static str {
        match self {
            SideChain::Standard(amino_acid) => amino_acid.name(),
            SideChain::Variant(variant) => variant.name(),
            SideChain::Noncanonical(noncanonical) => noncanonical.name(),
        }
    }
}

/// Which mirror image an amino acid residue is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Chirality {
    /// The form proteins are made of.
    L,
    D,
    /// The α carbon is a stereocentre whose handedness the molecule does
    /// not state, or it carries two side chains and L and D do not apply.
    Unstated,
    /// The α carbon has two hydrogens, as glycine's does.
    Achiral,
}

/// What is on one end of a residue's backbone: an [`NCap`] can finish the
/// nitrogen's end and a [`CCap`] the carbonyl carbon's, so a residue's
/// [`n_end`](Residue::n_end) is an `End<NCap>` and its
/// [`c_end`](Residue::c_end) an `End<CCap>`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum End<C> {
    /// Finished as in the free amino acid: the amine with its hydrogens,
    /// or the acid with its OH.
    Free,
    /// Nothing, where a bond is missing: the nitrogen a hydrogen short, or
    /// the carbonyl carbon with nothing in place of the OH. A residue cut
    /// out of a chain looks like this.
    Open,
    /// The backbone of another residue: a peptide bond.
    Peptide,
    /// A group that finishes the chain, one of those with a name.
    Capped(C),
    /// Anything else: a cap without a name here, or a bond to another
    /// residue's side chain.
    Other,
}

impl<C> End<C> {
    /// The same end, with `cap` made of its cap if it has one:
    /// `end.map(NCap::name)` to write it.
    pub fn map<D>(self, cap: impl FnOnce(C) -> D) -> End<D> {
        match self {
            End::Free => End::Free,
            End::Open => End::Open,
            End::Peptide => End::Peptide,
            End::Capped(c) => End::Capped(cap(c)),
            End::Other => End::Other,
        }
    }
}

/// A group that finishes a chain's N terminus in place of the free amine.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum NCap {
    /// `CH3C(=O)-`.
    Acetyl,
    /// `HC(=O)-`.
    Formyl,
}

impl NCap {
    /// The name in lowercase: `acetyl`.
    pub const fn name(self) -> &'static str {
        match self {
            NCap::Acetyl => "acetyl",
            NCap::Formyl => "formyl",
        }
    }
}

/// A group that finishes a chain's C terminus in place of the free acid.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CCap {
    /// `-NH2`.
    Amide,
    /// `-NHCH3`.
    MethylAmide,
    /// `-OCH3`.
    MethylEster,
}

impl CCap {
    /// The name in lowercase: `amide`.
    pub const fn name(self) -> &'static str {
        match self {
            CCap::Amide => "amide",
            CCap::MethylAmide => "N-methylamide",
            CCap::MethylEster => "methyl ester",
        }
    }
}

/// One amino acid residue found in a molecule: an α carbon between a
/// nitrogen and a carbonyl carbon.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Residue {
    /// The backbone nitrogen.
    pub nitrogen: AtomId,
    /// The α carbon.
    pub alpha: AtomId,
    /// The backbone carbonyl carbon.
    pub carbonyl: AtomId,
    /// The side chain's atoms, hydrogen atoms included, in id order. Empty
    /// for glycine. Proline's reaches round to the nitrogen.
    pub side_chain: Vec<AtomId>,
    /// What the side chain makes this residue, if it is one with a name.
    /// Stereo inside the side chain is not looked at, so allo-threonine is
    /// threonine here. A [`Variant`] is told from where the hydrogens are
    /// before any charge is taken off.
    pub kind: Option<SideChain>,
    /// The charges on the side chain's atoms as the molecule states them,
    /// added up: +1 for lysine written `[NH3+]`.
    pub side_chain_charge: i8,
    /// Whether the nitrogen carries a methyl group, which is not counted
    /// as part of [`n_end`](Self::n_end).
    pub n_methyl: bool,
    pub chirality: Chirality,
    /// What is on the nitrogen.
    pub n_end: End<NCap>,
    /// What is on the carbonyl carbon.
    pub c_end: End<CCap>,
    /// The atoms that have names, the backbone's first.
    pub(crate) names: Locants<AminoAtom>,
}

/// The atoms by name: [`atom`](Unit::atom) gives the one called `CA`, or
/// serine's `OG`, and `None` if this residue has no such atom, or its
/// amino acid is not known.
///
/// The backbone's atoms always have their names. A side chain's have
/// theirs if it is one of the twenty or a [`Variant`], in which case
/// the atoms the variant adds have none. Hydrogens have none.
///
/// A charged side chain has the names of the neutral one.
///
/// Where two atoms cannot be told apart, the one with the lower id is
/// numbered 1: valine's `CG1` and `CG2`, leucine's `CD1` and `CD2`,
/// the two sides of phenylalanine's and tyrosine's ring, and
/// arginine's `NH1` and `NH2` when neither has the double bond.
impl Unit for Residue {
    type Atom = AminoAtom;

    /// The one-letter code of the residue's amino acid, whatever form it
    /// is in, or `X` if it is not one of the twenty or a variant of one.
    fn letter(&self) -> char {
        self.amino_acid().map_or('X', AminoAcid::letter)
    }

    /// Every atom with a name, the backbone's first.
    fn names(&self) -> &Locants<AminoAtom> {
        &self.names
    }
}

impl Residue {
    /// The amino acid this residue is, whatever form it is in: `None` if
    /// its side chain is not one of the twenty or a [`Variant`] of one.
    pub fn amino_acid(&self) -> Option<AminoAcid> {
        self.kind.and_then(SideChain::amino_acid)
    }

    /// The form of its amino acid this residue is in, if one with a name.
    pub fn variant(&self) -> Option<Variant> {
        match self.kind {
            Some(SideChain::Variant(variant)) => Some(variant),
            _ => None,
        }
    }

    /// Whether the residue is a changed amino acid: its side chain is a
    /// [`Variant`] that [is a modification](Variant::is_modification), or
    /// its nitrogen is methylated.
    pub fn is_modified(&self) -> bool {
        self.n_methyl || self.variant().is_some_and(Variant::is_modification)
    }

    /// Whether either end of the backbone has a cap on it.
    pub fn is_capped(&self) -> bool {
        matches!(self.n_end, End::Capped(_)) || matches!(self.c_end, End::Capped(_))
    }
}

/// A run of residues joined by peptide bonds, from the N terminus to the C
/// terminus: a [`Chain`] of [`Residue`]s.
pub type Peptide = Chain<Residue>;

impl Chain<Residue> {
    /// The sequence, N terminus first, with a residue that is not one of
    /// the twenty not known: written, `GAVX`.
    pub fn sequence(&self) -> AminoSequence {
        self.units.iter().map(Residue::amino_acid).collect()
    }

    /// The N terminus: the backbone nitrogen of the first residue. `None`
    /// for a cyclic peptide, which has no ends, and for one of no residues.
    pub fn n_terminus(&self) -> Option<AtomId> {
        Some(self.start()?.nitrogen)
    }

    /// The C terminus: the backbone carbonyl carbon of the last residue.
    /// `None` for a cyclic peptide and for one of no residues.
    pub fn c_terminus(&self) -> Option<AtomId> {
        Some(self.end()?.carbonyl)
    }
}

/// Every amino acid residue in `mol`, in order of its α carbon.
///
/// A residue is an sp³ carbon bonded to a nitrogen and to a carbon that
/// has a double bond to an oxygen and otherwise only an oxygen, nitrogen
/// or sulfur, or nothing. So this finds a free amino acid, a residue on
/// its own with its ends open, and each residue of a chain, D as well as
/// L, whatever is on the nitrogen.
///
/// The side chain is everything reached from the α carbon without passing
/// through a backbone atom of any residue, stopping at a disulfide bridge.
/// Two residues whose side chains are joined any other way share those
/// atoms, and neither is recognised.
///
/// `Err` if any atom's hydrogen count is not known
/// ([`Molecule::check_hydrogens`]).
pub fn residues(mol: &Molecule) -> Result<Vec<Residue>, UnknownHydrogens> {
    mol.check_hydrogens()?;
    Ok(find_residues(mol))
}

/// [`residues`], on a molecule whose hydrogen counts are known.
pub(crate) fn find_residues(mol: &Molecule) -> Vec<Residue> {
    let stated = mol;
    let mol = &neutralise(mol);
    let units = units(mol);
    let mut backbone = AtomMap::new(mol, false);
    for unit in &units {
        for id in [unit.n, unit.ca, unit.c] {
            backbone[id] = true;
        }
    }
    units
        .iter()
        .map(|unit| {
            let side = Side::of(mol, unit, &backbone);
            let found = side_chains().find(side.to_nitrogen, mol, &side.atoms);
            let (kind, mut side_names) = found.map_or((None, Vec::new()), |(n, l)| (Some(n), l));
            if let Some(parent) = kind.and_then(SideChain::parent) {
                settle(mol, parent, unit.ca, &mut side_names);
            }
            let (n_end, n_methyl) = n_end(mol, unit, &side.atoms, &units, &backbone);
            let c_end = c_end(mol, unit, &units, &backbone);
            let mut names = vec![
                (AminoAtom::N, unit.n),
                (AminoAtom::CA, unit.ca),
                (AminoAtom::C, unit.c),
                (AminoAtom::O, unit.o),
            ];
            if c_end == End::Free {
                let hydroxyl = mol
                    .atom(unit.c)
                    .heavy_neighbours()
                    .find(|to| ![unit.ca, unit.o].contains(&to.id()));
                names.extend(hydroxyl.map(|to| (AminoAtom::OXT, to.id())));
            }
            names.extend(side_names);
            let names = self::names(names);
            Residue {
                nitrogen: unit.n,
                alpha: unit.ca,
                carbonyl: unit.c,
                kind: kind.map(|kind| as_stated(kind, stated, &side.atoms)),
                side_chain_charge: side.atoms.iter().map(|&id| stated.atom(id).charge).sum(),
                n_methyl,
                chirality: chirality(mol, unit, &side.roots),
                n_end,
                c_end,
                side_chain: side.atoms,
                names,
            }
        })
        .collect()
}

/// Every run of residues in `mol` joined by peptide bonds, a residue
/// joined to no other as a run of one. In order of each run's first
/// residue as [`residues`] orders them.
///
/// Only bonds from one residue's carbonyl carbon to the next one's
/// backbone nitrogen join a run. Residues joined through their side
/// chains, as by a disulfide bridge, are in separate runs.
///
/// `Err` if any atom's hydrogen count is not known
/// ([`Molecule::check_hydrogens`]).
pub fn peptides(mol: &Molecule) -> Result<Vec<Peptide>, UnknownHydrogens> {
    mol.check_hydrogens()?;
    Ok(find_peptides(mol))
}

/// [`peptides`], on a molecule whose hydrogen counts are known.
pub(crate) fn find_peptides(mol: &Molecule) -> Vec<Peptide> {
    let residues = find_residues(mol);
    let follows: Vec<Option<usize>> = residues
        .iter()
        .enumerate()
        .map(|(i, residue)| {
            mol.atom(residue.carbonyl).neighbours().find_map(|to| {
                residues
                    .iter()
                    .position(|next| next.nitrogen == to.id())
                    .filter(|&next| next != i)
            })
        })
        .collect();
    chains(&follows)
        .into_iter()
        .map(|run| Chain {
            units: run.units.iter().map(|&i| residues[i].clone()).collect(),
            cyclic: run.cyclic,
        })
        .collect()
}

/// The backbone atoms of one residue.
struct Backbone {
    n: AtomId,
    ca: AtomId,
    c: AtomId,
    /// The carbonyl oxygen.
    o: AtomId,
}

fn units(mol: &Molecule) -> Vec<Backbone> {
    mol.atoms()
        .filter_map(|ca| {
            let sp3 = ca
                .bonds()
                .all(|(bond, _)| bond.order() == BondOrder::Single);
            if ca.element != Element::Carbon || !sp3 {
                return None;
            }
            let n = ca
                .heavy_neighbours()
                .find(|to| to.element == Element::Nitrogen)?;
            let (c, o) = ca
                .heavy_neighbours()
                .find_map(|c| Some((c, carbonyl_oxygen(c, ca)?)))?;
            Some(Backbone {
                n: n.id(),
                ca: ca.id(),
                c: c.id(),
                o: o.id(),
            })
        })
        .collect()
}

/// The oxygen double bonded to `c`, if `c` is the carbonyl carbon of a
/// residue whose α carbon is `ca`.
fn carbonyl_oxygen<'m>(c: AtomRef<'m>, ca: AtomRef<'m>) -> Option<AtomRef<'m>> {
    if c.element != Element::Carbon || c.hydrogen_count() != 0 {
        return None;
    }
    let mut oxygen = None;
    let mut others = 0;
    for (bond, to) in c.bonds() {
        if to == ca {
            continue;
        }
        match bond.order() {
            BondOrder::Double if to.element == Element::Oxygen && oxygen.is_none() => {
                oxygen = Some(to);
            }
            BondOrder::Single
                if matches!(
                    to.element,
                    Element::Oxygen | Element::Nitrogen | Element::Sulfur
                ) =>
            {
                others += 1;
            }
            _ => return None,
        }
    }
    oxygen.filter(|_| others <= 1)
}

/// The side chain of one residue.
struct Side {
    /// The atoms on the α carbon that are not the backbone or hydrogen.
    roots: Vec<AtomId>,
    atoms: Vec<AtomId>,
    /// How many of the atoms are bonded to the residue's own nitrogen: one
    /// for proline.
    to_nitrogen: usize,
}

impl Side {
    fn of(mol: &Molecule, unit: &Backbone, backbone: &AtomMap<bool>) -> Side {
        let roots: Vec<AtomId> = mol
            .atom(unit.ca)
            .heavy_neighbours()
            .map(|to| to.id())
            .filter(|&to| to != unit.n && to != unit.c)
            .collect();
        let mut seen = AtomMap::new(mol, false);
        let mut stack: Vec<AtomId> = roots.iter().copied().filter(|&to| !backbone[to]).collect();
        for id in &stack {
            seen[*id] = true;
        }
        let mut atoms = Vec::new();
        while let Some(id) = stack.pop() {
            atoms.push(id);
            let atom = mol.atom(id);
            for to in atom.neighbours() {
                let bridge = atom.element == Element::Sulfur
                    && to.element == Element::Sulfur
                    && to.heavy_neighbours().count() > 1;
                if !seen[to.id()] && !backbone[to.id()] && !bridge {
                    seen[to.id()] = true;
                    stack.push(to.id());
                }
            }
        }
        atoms.sort();
        let to_nitrogen = atoms
            .iter()
            .filter(|&&id| mol.bond_between(id, unit.n).is_some())
            .count();
        Side {
            roots,
            atoms,
            to_nitrogen,
        }
    }
}

type SideChains = Named<SideChain, AminoAtom>;

/// The side chains of the twenty, their variants and the noncanonical
/// amino acids, cut from [`TABLE`], [`VARIANTS`] and [`NONCANONICAL`] the way they are cut from any molecule.
fn side_chains() -> &'static SideChains {
    static SIDE_CHAINS: OnceLock<SideChains> = OnceLock::new();
    SIDE_CHAINS.get_or_init(|| {
        let mut named = Named::new();
        let mut add = |name, smiles: &str, names: &str| {
            let (mol, side) = reference_side(smiles);
            let names: Vec<&str> = names.split(' ').collect();
            assert_eq!(names.len(), mol.len(), "{smiles}");
            let labels: Vec<(AtomId, AminoAtom)> = side
                .atoms
                .iter()
                .filter(|id| names[id.index()] != "-")
                .map(|&id| {
                    let name = AminoAtom::from_name(names[id.index()]);
                    (
                        id,
                        name.unwrap_or_else(|| panic!("{smiles}: {}", names[id.index()])),
                    )
                })
                .collect();
            named.add(name, side.to_nitrogen, &mol, &side.atoms, &labels);
        };
        // The variants first: where one is also listed as its amino acid,
        // as a histidine tautomer is, the first to match is the name.
        for (variant, amino_acid, _, smiles, names) in VARIANTS {
            debug_assert_eq!(variant.amino_acid(), amino_acid);
            add(SideChain::Variant(variant), smiles, names);
        }
        for (amino_acid, _, _, forms) in TABLE {
            for (smiles, names) in forms {
                add(SideChain::Standard(amino_acid), smiles, names);
            }
        }
        for (noncanonical, _, _, _, smiles, names) in NONCANONICAL {
            add(SideChain::Noncanonical(noncanonical), smiles, names);
        }
        named
    })
}

/// Puts right the names of a side chain's atoms that the side chain alone
/// does not tell apart, which the reference named either way.
///
/// Proline's ring is the same from either end once cut out, so its `CB`
/// is the end on the α carbon `ca`. Atoms that really are alike are
/// numbered by id: the one with the lower id is 1.
fn settle(mol: &Molecule, amino_acid: AminoAcid, ca: AtomId, names: &mut [(AminoAtom, AtomId)]) {
    use AminoAtom::*;
    let id = |names: &[(AminoAtom, AtomId)], name| names.iter().find(|n| n.0 == name).map(|n| n.1);
    let swap = |names: &mut [(AminoAtom, AtomId)], pairs: &[(AminoAtom, AminoAtom)]| {
        for (name, _) in names.iter_mut() {
            for &(a, b) in pairs {
                if *name == a {
                    *name = b;
                } else if *name == b {
                    *name = a;
                }
            }
        }
    };
    if amino_acid == AminoAcid::Pro {
        let on_alpha = |at| mol.bond_between(at, ca).is_some();
        if id(names, CB).is_some_and(|cb| !on_alpha(cb)) && id(names, CD).is_some_and(on_alpha) {
            swap(names, &[(CB, CD)]);
        }
        return;
    }
    let pairs: &[(AminoAtom, AminoAtom)] = match amino_acid {
        AminoAcid::Val => &[(CG1, CG2)],
        AminoAcid::Leu => &[(CD1, CD2)],
        // The two sides of the ring, each δ beside its ε.
        AminoAcid::Phe | AminoAcid::Tyr => &[(CD1, CD2), (CE1, CE2)],
        AminoAcid::Arg => &[(NH1, NH2)],
        _ => return,
    };
    let (Some(one), Some(two)) = (id(names, pairs[0].0), id(names, pairs[0].1)) else {
        return;
    };
    if amino_acid == AminoAcid::Arg {
        // Alike only when neither has the guanidine's double bond.
        let order = |n| Some(mol.bond_between(id(names, CZ)?, n)?.order());
        if order(one) != order(two) {
            return;
        }
    }
    if one > two {
        swap(names, pairs);
    }
}

/// `kind` as found with charges taken off, put right for the molecule as
/// `stated`: a histidine with a hydrogen on both ring nitrogens was found
/// as one tautomer or the other.
fn as_stated(kind: SideChain, stated: &Molecule, side: &[AtomId]) -> SideChain {
    let SideChain::Variant(variant) = kind else {
        return kind;
    };
    if variant.amino_acid() != AminoAcid::His {
        return kind;
    }
    let with_hydrogen = side
        .iter()
        .map(|&id| stated.atom(id))
        .filter(|atom| atom.element == Element::Nitrogen && atom.hydrogen_count() > 0)
        .count();
    SideChain::Variant(match with_hydrogen {
        2 => Variant::HisProtonated,
        _ => variant,
    })
}

/// The group on one end of a backbone: every atom reached from `first`
/// without passing through `end`, the backbone atom it is on. `None` if
/// that reaches the backbone of a residue.
fn group(
    mol: &Molecule,
    first: AtomId,
    end: AtomId,
    backbone: &AtomMap<bool>,
) -> Option<Vec<AtomId>> {
    let mut seen = AtomMap::new(mol, false);
    seen[first] = true;
    seen[end] = true;
    let mut stack = vec![first];
    let mut atoms = Vec::new();
    while let Some(id) = stack.pop() {
        if backbone[id] {
            return None;
        }
        atoms.push(id);
        for to in mol.atom(id).neighbours() {
            if !seen[to.id()] {
                seen[to.id()] = true;
                stack.push(to.id());
            }
        }
    }
    atoms.sort();
    Some(atoms)
}

/// The caps with names, for the nitrogen and for the carbonyl carbon, cut
/// from capped glycines.
fn caps() -> &'static (Named<NCap>, Named<CCap>) {
    static CAPS: OnceLock<(Named<NCap>, Named<CCap>)> = OnceLock::new();
    CAPS.get_or_init(|| {
        (
            cap_table(
                &[
                    (NCap::Acetyl, "CC(=O)NCC(=O)O"),
                    (NCap::Formyl, "O=CNCC(=O)O"),
                ],
                |unit| unit.n,
            ),
            cap_table(
                &[
                    (CCap::Amide, "NCC(=O)N"),
                    (CCap::MethylAmide, "NCC(=O)NC"),
                    (CCap::MethylEster, "NCC(=O)OC"),
                ],
                |unit| unit.c,
            ),
        )
    })
}

/// The caps of one end, each cut from a glycine capped on that end.
fn cap_table<C: Copy>(caps: &[(C, &str)], end: fn(&Backbone) -> AtomId) -> Named<C> {
    let mut named = Named::new();
    for &(cap, smiles) in caps {
        let mol = reference(smiles);
        let unit = &units(&mol)[0];
        let backbone: AtomMap<bool> = mol
            .atoms()
            .map(|atom| [unit.n, unit.ca, unit.c].contains(&atom.id()))
            .collect();
        let first = mol
            .atom(end(unit))
            .heavy_neighbours()
            .map(|to| to.id())
            .find(|&to| to != unit.ca && to != unit.o)
            .expect("a capped end");
        let atoms = group(&mol, first, end(unit), &backbone).expect("a cap");
        named.add(cap, 0, &mol, &atoms, &[]);
    }
    named
}

/// What the group starting at `first` on the backbone atom `end` is, given
/// it is not another residue's backbone.
fn capped<C: Copy>(
    mol: &Molecule,
    first: AtomId,
    end: AtomId,
    backbone: &AtomMap<bool>,
    caps: &Named<C>,
) -> End<C> {
    group(mol, first, end, backbone)
        .and_then(|atoms| caps.name(0, mol, &atoms))
        .map_or(End::Other, End::Capped)
}

/// A free amino acid read from SMILES, and its side chain.
fn reference_side(smiles: &str) -> (Molecule, Side) {
    let mol = reference(smiles);
    let unit = &units(&mol)[0];
    let backbone: AtomMap<bool> = mol
        .atoms()
        .map(|atom| [unit.n, unit.ca, unit.c].contains(&atom.id()))
        .collect();
    let side = Side::of(&mol, unit, &backbone);
    (mol, side)
}

/// L or D by the CORN rule: with the α carbon's hydrogen towards you, the
/// carbonyl carbon, the side chain and the nitrogen run clockwise in L.
fn chirality(mol: &Molecule, unit: &Backbone, roots: &[AtomId]) -> Chirality {
    let ca = mol.atom(unit.ca);
    if ca.hydrogen_count() >= 2 {
        return Chirality::Achiral;
    }
    let (&[root], 1, Some(stated)) = (roots, ca.hydrogen_count(), ca.stereo()) else {
        return Chirality::Unstated;
    };
    let hydrogen = ca
        .neighbours()
        .find(|to| to.element == Element::Hydrogen)
        .map_or(Neighbour::Hydrogen, |to| Neighbour::Atom(to.id()));
    let order = [hydrogen, unit.c.into(), root.into(), unit.n.into()];
    match stated.winding_of(order) {
        Some(Winding::Clockwise) => Chirality::L,
        Some(Winding::Anticlockwise) => Chirality::D,
        None => Chirality::Unstated,
    }
}

/// What is on the nitrogen, and whether it carries a methyl group.
fn n_end(
    mol: &Molecule,
    unit: &Backbone,
    side: &[AtomId],
    units: &[Backbone],
    backbone: &AtomMap<bool>,
) -> (End<NCap>, bool) {
    let n = mol.atom(unit.n);
    let is_methyl = |atom: AtomRef<'_>| {
        atom.element == Element::Carbon
            && atom.hydrogen_count() == 3
            && atom.heavy_neighbours().count() == 1
    };
    let methyl = n.heavy_neighbours().any(is_methyl);
    let others: Vec<AtomId> = n
        .heavy_neighbours()
        .filter(|&to| to.id() != unit.ca && !side.contains(&to.id()) && !is_methyl(to))
        .map(|to| to.id())
        .collect();
    let end = match others[..] {
        [] if n.heavy_neighbours().count() + n.hydrogen_count() >= 3 => End::Free,
        [] => End::Open,
        [first] if units.iter().any(|other| other.c == first) => End::Peptide,
        [first] => capped(mol, first, unit.n, backbone, &caps().0),
        _ => End::Other,
    };
    (end, methyl)
}

fn c_end(
    mol: &Molecule,
    unit: &Backbone,
    units: &[Backbone],
    backbone: &AtomMap<bool>,
) -> End<CCap> {
    let mut others = mol
        .atom(unit.c)
        .heavy_neighbours()
        .filter(|to| to.id() != unit.ca && to.id() != unit.o);
    match others.next() {
        None => End::Open,
        // An acid's OH: an oxygen bonded to nothing else.
        Some(to) if to.element == Element::Oxygen && to.heavy_neighbours().count() == 1 => {
            End::Free
        }
        Some(to) if units.iter().any(|other| other.n == to.id()) => End::Peptide,
        Some(to) => capped(mol, to.id(), unit.c, backbone, &caps().1),
    }
}
