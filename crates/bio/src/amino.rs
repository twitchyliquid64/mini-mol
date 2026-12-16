//! Amino acid residues and the peptides that they form.

use std::sync::OnceLock;

use mm_algo::{fragment, neutralise};
use mm_core::{
    AtomId, AtomMap, AtomRef, BondOrder, Element, Locants, Molecule, Neighbour, Winding,
};

use crate::RecogniseError;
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

/// One form of an amino acid: its SMILES, and the name of each atom in
/// the order written.
type Form = (&'static str, &'static str);

/// Each amino acid with its one-letter code, its name, and each form of
/// its side chain that is not a [`Variant`].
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
        // The guanidine double bond is to a terminal nitrogen or to NE.
        &[
            (
                "N[C@@H](CCCNC(=N)N)C(=O)O",
                "N CA CB CG CD NE CZ NH2 NH1 C O OXT",
            ),
            (
                "N[C@@H](CCCN=C(N)N)C(=O)O",
                "N CA CB CG CD NE CZ NH1 NH2 C O OXT",
            ),
            // These are the charged forms. They match only when the hydrogens
            // are explicit atoms, because then the charge cannot be removed.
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
            // This is the charged form. It is in the table for the same reason
            // as the charged forms of arginine.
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
    /// All twenty amino acids, in alphabetical order of their three-letter
    /// codes.
    pub const ALL: [AminoAcid; 20] = {
        let mut all = [AminoAcid::Ala; 20];
        let mut i = 0;
        while i < 20 {
            all[i] = TABLE[i].0;
            i += 1;
        }
        all
    };

    /// Returns the one-letter code, for example `A` for alanine.
    pub const fn letter(self) -> char {
        TABLE[self as usize].1
    }

    /// Returns the three-letter code, for example `Ala`.
    pub fn code(self) -> String {
        format!("{self:?}")
    }

    /// Returns the name in lowercase, for example `alanine`.
    pub const fn name(self) -> &'static str {
        TABLE[self as usize].2
    }

    /// Returns the amino acid with the one-letter code `letter`. The
    /// comparison ignores ASCII case.
    pub fn from_letter(letter: char) -> Option<AminoAcid> {
        let letter = letter.to_ascii_uppercase();
        TABLE.iter().find(|row| row.1 == letter).map(|row| row.0)
    }

    /// Returns the amino acid with the three-letter code `code`, for
    /// example `Ala`. The comparison ignores ASCII case, so the id of a
    /// component of the PDB (`ALA`) is also a code. This gives the amino
    /// acid of a residue of a structure file:
    /// `AminoAcid::from_code(residue.component())`.
    ///
    /// Returns `None` for any other text, including the code of a modified
    /// residue such as `MSE`.
    pub fn from_code(code: &str) -> Option<AminoAcid> {
        AminoAcid::ALL
            .into_iter()
            .find(|amino| amino.code().eq_ignore_ascii_case(code))
    }

    /// Returns the free, neutral L-amino acid as SMILES.
    pub const fn smiles(self) -> &'static str {
        TABLE[self as usize].3[0].0
    }

    /// Returns the neutral side chain as a separate molecule: every atom
    /// on the α carbon except the backbone atoms and the α hydrogen. For
    /// glycine, returns the empty molecule.
    ///
    /// The bond to the α carbon is cut and not capped, so the atom that
    /// was bonded to the α carbon has an open valence: `[CH3]` for
    /// alanine, `[CH2]O` for serine. The side chain of proline is also
    /// bonded to the nitrogen, so it has an open valence at both ends:
    /// `[CH2]C[CH2]`. A stereocentre that had the α carbon as a neighbour
    /// is not kept, so the side chains of isoleucine and threonine have no
    /// stereochemistry.
    pub fn side_chain(self) -> Molecule {
        let (mol, side) = reference_side(self.smiles());
        fragment(&mol, &side.atoms)
    }
}

/// A named form of one of the twenty amino acids: a tautomer, a disulfide
/// bridge, or a modified side chain. Each variant belongs to one amino
/// acid, [`Variant::amino_acid`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Variant {
    /// Histidine with its ring hydrogen on Nδ1, the ring nitrogen nearer
    /// the backbone.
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
    /// Cysteine with selenium in place of its sulfur.
    Selenocysteine,
    /// Methionine with selenium in place of its sulfur.
    Selenomethionine,
    MethionineSulfoxide,
    /// Proline with a hydroxyl group on its γ carbon.
    Hydroxyproline,
    /// Lysine with an acetyl group on its side chain nitrogen.
    Acetyllysine,
    /// Glutamic acid whose side chain has cyclised onto its own backbone
    /// nitrogen.
    Pyroglutamate,
    /// Arginine with an oxygen in place of the =NH of its guanidine group.
    Citrulline,
}

/// Each variant with its amino acid, its name, the free amino acid in
/// this form as SMILES, and the name of each atom in the order written.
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
    /// Every variant, in declaration order.
    pub const ALL: [Variant; 14] = {
        let mut all = [Variant::HisDelta; 14];
        let mut i = 0;
        while i < 14 {
            all[i] = VARIANTS[i].0;
            i += 1;
        }
        all
    };

    /// Returns the amino acid that this is a form of.
    pub const fn amino_acid(self) -> AminoAcid {
        VARIANTS[self as usize].1
    }

    /// Returns the name in lowercase, for example `phosphoserine`.
    pub const fn name(self) -> &'static str {
        VARIANTS[self as usize].2
    }

    /// Returns the free L-amino acid in this form as SMILES. The
    /// half-cystine of [`Variant::CysDisulfide`] is written with an open
    /// valence on its sulfur.
    pub const fn smiles(self) -> &'static str {
        VARIANTS[self as usize].3
    }

    /// Returns whether this is a modified side chain, with atoms that the
    /// amino acid does not have. Returns `false` for a tautomer or a
    /// disulfide bridge.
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

/// An α-amino acid that is not one of the twenty and not a form of one.
/// These are building blocks of peptides made by chemical synthesis, or
/// by enzymes other than the ribosome. The D form and the N-methyl form
/// have no separate entries: they are this value with [`Chirality::D`] or
/// [`Residue::n_methyl`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Noncanonical {
    /// 2,6-Dimethyltyrosine, found in opioid peptides such as
    /// elamipretide.
    Dmt,
    /// 2-Aminoisobutyric acid, which has two methyl groups on its α
    /// carbon.
    Aib,
    /// 2-Aminobutyric acid.
    Abu,
    Norvaline,
    Norleucine,
    Ornithine,
    /// 2,4-Diaminobutyric acid, found in the polymyxins.
    Dab,
    /// 2,3-Diaminopropionic acid.
    Dap,
    Homocysteine,
    /// 3-Cyclohexylalanine.
    Cha,
    /// 3-(2-Naphthyl)alanine.
    Nal2,
    /// 1,2,3,4-Tetrahydroisoquinoline-3-carboxylic acid: phenylalanine
    /// with a methylene bridge from its ring to its nitrogen.
    Tic,
}

/// A row of [`NONCANONICAL`]: a noncanonical amino acid, its parent,
/// abbreviation, name, SMILES and atom names.
type NoncanonicalRow = (
    Noncanonical,
    Option<AminoAcid>,
    &'static str,
    &'static str,
    &'static str,
    &'static str,
);

/// Each noncanonical amino acid with its parent (the amino acid that it
/// is derived from or named after), its abbreviation, its name, the free
/// L-amino acid as SMILES, and the names of its atoms. If it has a
/// parent, its atoms have the names of the parent's atoms and the added
/// atoms have no name. If it has no parent, only the atoms that are
/// unambiguous have names.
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
    /// Every noncanonical amino acid, in declaration order.
    pub const ALL: [Noncanonical; 12] = {
        let mut all = [Noncanonical::Dmt; 12];
        let mut i = 0;
        while i < 12 {
            all[i] = NONCANONICAL[i].0;
            i += 1;
        }
        all
    };

    /// Returns the amino acid that this is derived from or named after, if
    /// it is one of the twenty with added atoms: tyrosine for
    /// [`Dmt`](Noncanonical::Dmt).
    pub const fn parent(self) -> Option<AminoAcid> {
        NONCANONICAL[self as usize].1
    }

    /// Returns the abbreviation that peptide chemists use, for example `Dmt`, `Orn`.
    pub const fn code(self) -> &'static str {
        NONCANONICAL[self as usize].2
    }

    /// Returns the name in lowercase, for example `2,6-dimethyltyrosine`.
    pub const fn name(self) -> &'static str {
        NONCANONICAL[self as usize].3
    }

    /// Returns the free L-amino acid as SMILES.
    pub const fn smiles(self) -> &'static str {
        NONCANONICAL[self as usize].4
    }
}

/// The identity of a residue from its side chain. The configuration of
/// the α carbon and the substituent on the nitrogen are recorded
/// separately: D-arginine is [`Standard`](SideChain::Standard)`(Arg)`
/// with [`Chirality::D`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum SideChain {
    /// One of the twenty amino acids in its standard form.
    Standard(AminoAcid),
    /// One of the twenty amino acids in a named form. It is still that
    /// amino acid and is written with its one-letter code.
    Variant(Variant),
    /// An amino acid that is not one of the twenty. It is written `X`.
    Noncanonical(Noncanonical),
}

impl SideChain {
    /// Returns the amino acid, in any of its forms. Returns `None` for a
    /// noncanonical amino acid.
    pub const fn amino_acid(self) -> Option<AminoAcid> {
        match self {
            SideChain::Standard(amino_acid) => Some(amino_acid),
            SideChain::Variant(variant) => Some(variant.amino_acid()),
            SideChain::Noncanonical(_) => None,
        }
    }

    /// Returns the amino acid that this is, or is derived from: tyrosine
    /// for phosphotyrosine and for 2,6-dimethyltyrosine. Returns `None` if
    /// it is derived from none of the twenty. The atoms of the residue
    /// have the names that they have in this amino acid.
    pub const fn parent(self) -> Option<AminoAcid> {
        match self {
            SideChain::Noncanonical(noncanonical) => noncanonical.parent(),
            _ => self.amino_acid(),
        }
    }

    /// Returns the name in lowercase, for example `serine`, `phosphoserine`.
    pub const fn name(self) -> &'static str {
        match self {
            SideChain::Standard(amino_acid) => amino_acid.name(),
            SideChain::Variant(variant) => variant.name(),
            SideChain::Noncanonical(noncanonical) => noncanonical.name(),
        }
    }
}

/// The configuration of the α carbon of an amino acid residue.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Chirality {
    /// The configuration of the amino acids in proteins.
    L,
    D,
    /// The α carbon is a stereocentre with an unspecified configuration,
    /// or it has two side chains, so L and D do not apply.
    Unstated,
    /// The α carbon has two hydrogens, as in glycine.
    Achiral,
}

/// The group on one end of the backbone of a residue. An [`NCap`] can
/// terminate the nitrogen end and a [`CCap`] the carbonyl end. So the
/// [`n_end`](Residue::n_end) of a residue is an `End<NCap>` and its
/// [`c_end`](Residue::c_end) is an `End<CCap>`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum End<C> {
    /// The end is as in the free amino acid: the amine with its hydrogens,
    /// or the acid with its hydroxyl group.
    Free,
    /// The end has no group and has one bond fewer: the nitrogen has one
    /// hydrogen fewer than an amine, or the carbonyl carbon has nothing in
    /// place of the hydroxyl group. A residue cut out of a chain has open ends.
    Open,
    /// A peptide bond to the backbone of another residue.
    Peptide,
    /// A named group that terminates the chain.
    Capped(C),
    /// Any other group: a cap that this crate has no name for, or a bond
    /// to the side chain of another residue.
    Other,
}

impl<C> End<C> {
    /// Returns the same end with `cap` applied to its cap, if it has one.
    /// For example, `end.map(NCap::name)` gives the name of the cap.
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

/// A group that terminates the N terminus of a chain in place of the free
/// amine.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum NCap {
    /// `CH3C(=O)-`.
    Acetyl,
    /// `HC(=O)-`.
    Formyl,
}

impl NCap {
    /// Returns the name in lowercase, for example `acetyl`.
    pub const fn name(self) -> &'static str {
        match self {
            NCap::Acetyl => "acetyl",
            NCap::Formyl => "formyl",
        }
    }
}

/// A group that terminates the C terminus of a chain in place of the free
/// acid.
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
    /// Returns the name in lowercase, for example `amide`.
    pub const fn name(self) -> &'static str {
        match self {
            CCap::Amide => "amide",
            CCap::MethylAmide => "N-methylamide",
            CCap::MethylEster => "methyl ester",
        }
    }
}

/// One amino acid residue found in a molecule: an α carbon bonded to a
/// nitrogen and to a carbonyl carbon.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Residue {
    /// The backbone nitrogen.
    pub nitrogen: AtomId,
    /// The α carbon.
    pub alpha: AtomId,
    /// The backbone carbonyl carbon.
    pub carbonyl: AtomId,
    /// The atoms of the side chain, including explicit hydrogens, in id
    /// order. Empty for glycine. For proline, the side chain extends round
    /// the ring to the nitrogen.
    pub side_chain: Vec<AtomId>,
    /// The identity of the residue from its side chain, if the side chain
    /// is recognised. Stereochemistry inside the side chain is not
    /// compared, so allo-threonine is reported as threonine. A [`Variant`]
    /// is determined from the positions of the hydrogens before any charge
    /// is removed.
    pub kind: Option<SideChain>,
    /// The sum of the formal charges on the side chain atoms, as the
    /// molecule specifies them: +1 for lysine written `[NH3+]`.
    pub side_chain_charge: i8,
    /// Whether the nitrogen has a methyl group. The methyl group is not
    /// part of [`n_end`](Self::n_end).
    pub n_methyl: bool,
    pub chirality: Chirality,
    /// The group on the nitrogen.
    pub n_end: End<NCap>,
    /// The group on the carbonyl carbon.
    pub c_end: End<CCap>,
    /// The named atoms, backbone atoms first.
    pub(crate) names: Locants<AminoAtom>,
}

/// Gives the atoms by name. [`atom`](Unit::atom) returns the atom named
/// `CA`, or the `OG` of serine. It returns `None` if this residue has no
/// such atom, or if the name is of a side chain atom and the side chain
/// is not recognised.
///
/// The backbone atoms always have names. The side chain atoms have names
/// if the side chain is recognised:
///
/// - one of the twenty amino acids has all its names;
/// - a [`Variant`] has the names of its amino acid, and the atoms that
///   the variant adds have no name;
/// - a [`Noncanonical`] amino acid with a
///   [parent](Noncanonical::parent) has the names of the parent, and the
///   added atoms have no name. Without a parent, only its unambiguous
///   atoms have names.
///
/// Hydrogens have no names. A charged side chain has the names of the
/// neutral side chain.
///
/// Where two atoms are equivalent, the atom with the lower id has the
/// number 1: `CG1` and `CG2` of valine, `CD1` and `CD2` of leucine, the
/// two sides of the ring of phenylalanine and tyrosine, and `NH1` and
/// `NH2` of arginine when neither has the double bond.
impl Unit for Residue {
    type Atom = AminoAtom;

    /// Returns the one-letter code of the amino acid of the residue, in
    /// any of its forms. Returns `X` if it is not one of the twenty or a
    /// variant of one.
    fn letter(&self) -> char {
        self.amino_acid().map_or('X', AminoAcid::letter)
    }

    /// Returns every named atom, backbone atoms first.
    fn names(&self) -> &Locants<AminoAtom> {
        &self.names
    }
}

impl Residue {
    /// Returns the amino acid of this residue, in any of its forms.
    /// Returns `None` if its side chain is not one of the twenty or a
    /// [`Variant`] of one.
    pub fn amino_acid(&self) -> Option<AminoAcid> {
        self.kind.and_then(SideChain::amino_acid)
    }

    /// Returns the [`Variant`] of this residue, if its side chain is one.
    pub fn variant(&self) -> Option<Variant> {
        match self.kind {
            Some(SideChain::Variant(variant)) => Some(variant),
            _ => None,
        }
    }

    /// Returns whether the residue is a modified amino acid: its side
    /// chain is a [`Variant`] that
    /// [is a modification](Variant::is_modification), or its nitrogen is
    /// methylated.
    pub fn is_modified(&self) -> bool {
        self.n_methyl || self.variant().is_some_and(Variant::is_modification)
    }

    /// Returns whether either end of the backbone has a named cap.
    pub fn is_capped(&self) -> bool {
        matches!(self.n_end, End::Capped(_)) || matches!(self.c_end, End::Capped(_))
    }
}

/// A sequence of residues joined by peptide bonds, from the N terminus to
/// the C terminus: a [`Chain`] of [`Residue`]s.
pub type Peptide = Chain<Residue>;

impl Chain<Residue> {
    /// Returns the sequence, N terminus first. A residue that is not one
    /// of the twenty is unknown in the sequence and is written `X`:
    /// `GAVX`.
    pub fn sequence(&self) -> AminoSequence {
        self.units.iter().map(Residue::amino_acid).collect()
    }

    /// Returns the N terminus: the backbone nitrogen of the first residue.
    /// Returns `None` for a cyclic peptide, which has no ends, and for an
    /// empty peptide.
    pub fn n_terminus(&self) -> Option<AtomId> {
        Some(self.start()?.nitrogen)
    }

    /// Returns the C terminus: the backbone carbonyl carbon of the last
    /// residue. Returns `None` for a cyclic peptide and for an empty
    /// peptide.
    pub fn c_terminus(&self) -> Option<AtomId> {
        Some(self.end()?.carbonyl)
    }
}

/// Returns every amino acid residue in `mol`, ordered by α carbon.
///
/// A residue is an sp³ carbon bonded to a nitrogen and to a carbonyl
/// carbon. The carbonyl carbon has a double bond to an oxygen, no
/// hydrogen, and at most one other substituent, which is an oxygen,
/// nitrogen or sulfur. So this function finds a free amino acid, a single
/// residue with open ends, and each residue of a chain. It finds D and L
/// residues, with any substituent on the nitrogen.
///
/// The side chain is every atom reachable from the α carbon without
/// passing through a backbone atom of any residue. The search stops at a
/// disulfide bridge. If the side chains of two residues are joined in any
/// other way, both residues share those atoms and neither is recognised.
///
/// # Errors
///
/// - Returns [`RecogniseError::UnknownHydrogens`] if the hydrogen count
///   of any atom is unknown ([`Molecule::check_hydrogens`]).
/// - Returns [`RecogniseError::Wildcard`] if `mol` has a wildcard atom.
pub fn residues(mol: &Molecule) -> Result<Vec<Residue>, RecogniseError> {
    crate::check(mol)?;
    Ok(find_residues(mol))
}

/// Implements [`residues`] for a molecule whose hydrogen counts are known.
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

/// Returns every chain of residues in `mol` joined by peptide bonds. A
/// residue joined to no other residue is a chain of one. The chains are
/// ordered by their first residue, in the order of [`residues`].
///
/// Only a bond from the carbonyl carbon of one residue to the backbone
/// nitrogen of the next joins a chain. Residues joined through their side
/// chains, for example by a disulfide bridge, are in separate chains.
///
/// # Errors
///
/// - Returns [`RecogniseError::UnknownHydrogens`] if the hydrogen count
///   of any atom is unknown ([`Molecule::check_hydrogens`]).
/// - Returns [`RecogniseError::Wildcard`] if `mol` has a wildcard atom.
pub fn peptides(mol: &Molecule) -> Result<Vec<Peptide>, RecogniseError> {
    crate::check(mol)?;
    Ok(find_peptides(mol))
}

/// Implements [`peptides`] for a molecule whose hydrogen counts are known.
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
            if !ca.is(Element::Carbon) || !sp3 {
                return None;
            }
            let n = ca.heavy_neighbours().find(|to| to.is(Element::Nitrogen))?;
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

/// Returns the oxygen double bonded to `c`, if `c` is the carbonyl carbon
/// of a residue whose α carbon is `ca`.
fn carbonyl_oxygen<'m>(c: AtomRef<'m>, ca: AtomRef<'m>) -> Option<AtomRef<'m>> {
    if !c.is(Element::Carbon) || c.hydrogen_count() != 0 {
        return None;
    }
    let mut oxygen = None;
    let mut others = 0;
    for (bond, to) in c.bonds() {
        if to == ca {
            continue;
        }
        match bond.order() {
            BondOrder::Double if to.is(Element::Oxygen) && oxygen.is_none() => {
                oxygen = Some(to);
            }
            BondOrder::Single
                if matches!(
                    to.element(),
                    Some(Element::Oxygen | Element::Nitrogen | Element::Sulfur)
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
    /// The non-hydrogen atoms on the α carbon that are not backbone atoms.
    roots: Vec<AtomId>,
    atoms: Vec<AtomId>,
    /// The number of side chain atoms bonded to the nitrogen of the same
    /// residue: one for proline.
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
                let bridge = atom.is(Element::Sulfur)
                    && to.is(Element::Sulfur)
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

/// Returns the table of the side chains of the twenty amino acids, their
/// variants and the noncanonical amino acids. Each is cut from [`TABLE`],
/// [`VARIANTS`] or [`NONCANONICAL`] in the same way as from any molecule.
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
        // Add the variants first. Some variants, such as a histidine
        // tautomer, are also in the amino acid table. The first match gives
        // the name.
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

/// Corrects the names of side chain atoms that the side chain alone does
/// not distinguish, and that the reference match can assign either way.
///
/// The cut-out ring of proline is symmetric end to end, so `CB` is set to
/// the end bonded to the α carbon `ca`. Equivalent atoms are numbered by
/// id: the atom with the lower id has the number 1.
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
        // Swap the δ pair and the ε pair together, so that CD1 stays bonded
        // to CE1 and CD2 to CE2.
        AminoAcid::Phe | AminoAcid::Tyr => &[(CD1, CD2), (CE1, CE2)],
        AminoAcid::Arg => &[(NH1, NH2)],
        _ => return,
    };
    let (Some(one), Some(two)) = (id(names, pairs[0].0), id(names, pairs[0].1)) else {
        return;
    };
    if amino_acid == AminoAcid::Arg {
        // Swap only if both bonds to CZ have the same order.
        let order = |n| Some(mol.bond_between(id(names, CZ)?, n)?.order());
        if order(one) != order(two) {
            return;
        }
    }
    if one > two {
        swap(names, pairs);
    }
}

/// Corrects `kind` for the charges of the input molecule `stated`. The
/// side chain is matched after neutralisation, so a histidine with a
/// hydrogen on both ring nitrogens matches one of the two tautomers. This
/// function changes it to [`Variant::HisProtonated`].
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
        .filter(|atom| atom.is(Element::Nitrogen) && atom.hydrogen_count() > 0)
        .count();
    SideChain::Variant(match with_hydrogen {
        2 => Variant::HisProtonated,
        _ => variant,
    })
}

/// Returns the group on one end of a backbone. `end` is the backbone atom
/// that carries the group. The group is every atom that is reachable from
/// `first` without passing through `end`. Returns `None` if the search
/// reaches a backbone atom of a residue.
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

/// Returns the tables of named caps, for the nitrogen and for the
/// carbonyl carbon. Each cap is cut from a capped glycine.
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

/// Builds the table of caps for one end. Each cap is cut from a glycine
/// capped on that end.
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

/// Classifies the group that starts at `first` on the backbone atom
/// `end`. The caller has checked that `first` is not a backbone atom of
/// another residue.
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

/// Parses a free amino acid from SMILES and finds its side chain.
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

/// Determines L or D by the CORN rule. Viewed with the hydrogen of the α
/// carbon towards the viewer, the carbonyl carbon, the side chain and the
/// nitrogen run clockwise in the L form.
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
        .find(|to| to.is(Element::Hydrogen))
        .map_or(Neighbour::Hydrogen, |to| Neighbour::Atom(to.id()));
    let order = [hydrogen, unit.c.into(), root.into(), unit.n.into()];
    match stated.winding_of(order) {
        Some(Winding::Clockwise) => Chirality::L,
        Some(Winding::Anticlockwise) => Chirality::D,
        None => Chirality::Unstated,
    }
}

/// Returns the group on the nitrogen, and whether the nitrogen has a
/// methyl group.
fn n_end(
    mol: &Molecule,
    unit: &Backbone,
    side: &[AtomId],
    units: &[Backbone],
    backbone: &AtomMap<bool>,
) -> (End<NCap>, bool) {
    let n = mol.atom(unit.n);
    let is_methyl = |atom: AtomRef<'_>| {
        atom.is(Element::Carbon)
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
        // An oxygen with no other heavy neighbour is the acid OH.
        Some(to) if to.is(Element::Oxygen) && to.heavy_neighbours().count() == 1 => End::Free,
        Some(to) if units.iter().any(|other| other.n == to.id()) => End::Peptide,
        Some(to) => capped(mol, to.id(), unit.c, backbone, &caps().1),
    }
}
