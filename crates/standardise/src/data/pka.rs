//! The ionisable groups that [`protonate`](crate::protonate) uses, with a
//! pKa for each group, and the shift of a pKa by a nearby charge.
//!
//! The values are approximate pKa values in water at 25 °C of
//! representative compounds of each group, from standard tables such as
//! the CRC Handbook of Chemistry and Physics. A value is for a group, not
//! for one molecule. Substituents can move the pKa of a real molecule by
//! one or two units from the value of its group.

use crate::protonation::IonisableKind::{self, Acid, Base};

/// The conditions on a nitrogen atom of an aliphatic amine: three
/// connections, only carbon neighbours, no aromatic neighbour, and no
/// neighbour with a double or triple bond (an amide, an amidine, an enamine
/// or a cyanamide).
macro_rules! amine {
    () => {
        "NX3;!$(N[!#6]);!$(N[a]);!$(N[#6]=*);!$(N[#6]#*)"
    };
}

/// The conditions on the doubly bonded nitrogen of an amidine or a
/// guanidine: two connections, only carbon neighbours, no acyl or
/// thioacyl group, and no cyano group.
macro_rules! imine {
    () => {
        "NX2;!$(N[!#6]);!$(N[#6,#16]=[O,S]);!$(NC#N)"
    };
}

/// The conditions on a singly bonded nitrogen of an amidine or a
/// guanidine: three connections and no acyl or thioacyl group.
macro_rules! amino {
    () => {
        "NX3;!$(N[#6,#16]=[O,S])"
    };
}

/// The ionisable groups: the name of the group, whether its site is an
/// acid or a base, the SMARTS pattern of the group in its neutral form, and
/// the pKa of the group.
///
/// The last atom of each pattern is the site. An acid site loses a
/// hydrogen and becomes negative. A base site gains a hydrogen and becomes
/// positive. An atom is the site of the first group in the list that
/// matches it, so the more specific groups come first.
///
/// The list has the groups with a pKa from about −1 to 13. A group with a
/// pKa outside this range does not change its charge in water.
pub(crate) const IONISABLE_GROUPS: &[(&str, IonisableKind, &str, f64)] = &[
    // Acids.
    ("sulfonic acid", Acid, "[SX4](=O)(=O)[OX2H1]", -1.0),
    ("phosphoric acid", Acid, "[PX4](=O)[OX2H1]", 1.8),
    (
        "α-amino acid",
        Acid,
        concat!("[", amine!(), "][CX4][CX3](=O)[OX2H1]"),
        2.3,
    ),
    (
        "peptide C terminus",
        Acid,
        "[NX3;$(N[CX3]=O)][CX4][CX3](=O)[OX2H1]",
        3.3,
    ),
    ("aromatic carboxylic acid", Acid, "c[CX3](=O)[OX2H1]", 4.2),
    ("carboxylic acid", Acid, "[CX3](=O)[OX2H1]", 4.6),
    // The 1H and the 2H tautomer of a tetrazole.
    ("tetrazole", Acid, "c1:n:n:n:[nH1]:1", 4.9),
    ("tetrazole", Acid, "n1:c:n:n:[nH1]:1", 4.9),
    (
        "acyl sulfonamide",
        Acid,
        "[SX4](=O)(=O)[NX3H1;$(N[CX3]=O)]",
        4.5,
    ),
    (
        "heteroaryl sulfonamide",
        Acid,
        "[SX4](=O)(=O)[NX3H1;$(Nc:n),$(Nc:o),$(Nc:s)]",
        6.5,
    ),
    ("thiophenol", Acid, "c[SX2H1]", 6.6),
    (
        "nitrophenol",
        Acid,
        concat!(
            "c[OX2H1;",
            "$(Oc1ccc(cc1)[$([NX3+](=O)[O-]),$([NX3](=O)=O)]),",
            "$(Oc1c(cccc1)[$([NX3+](=O)[O-]),$([NX3](=O)=O)])]"
        ),
        7.2,
    ),
    (
        "cysteine",
        Acid,
        "[CX4][SX2H1;$(S[CH2][CX4H1]([NX3])[CX3]=O)]",
        8.3,
    ),
    ("hydroxamic acid", Acid, "[CX3](=O)[NX3][OX2H1]", 9.0),
    ("imide", Acid, "[#7X3H1;$([#7]([#6]=O)[#6]=O)]", 9.0),
    ("phenol", Acid, "c[OX2H1]", 10.0),
    ("thiol", Acid, "[CX4][SX2H1]", 10.0),
    ("sulfonamide", Acid, "[SX4](=O)(=O)[NX3;H1,H2]", 10.0),
    // Bases.
    (
        "guanidine",
        Base,
        concat!("[", amino!(), "][CX3]([", amino!(), "])=[", imine!(), "]"),
        13.0,
    ),
    (
        "amidine",
        Base,
        concat!("[", amino!(), "][CX3;!$(C[!#6;!#7])]=[", imine!(), "]"),
        11.5,
    ),
    (
        "α-amino acid",
        Base,
        concat!("O=C([OX2H1])[CX4][", amine!(), "]"),
        9.6,
    ),
    (
        "α-amino carbonyl",
        Base,
        concat!("O=[CX3][CX4][", amine!(), "]"),
        8.0,
    ),
    // The second nitrogen lowers the pKa. The other nitrogen can be an
    // amide or an aniline nitrogen.
    (
        "piperazine",
        Base,
        concat!("[CH2]1[CH2][NX3][CH2][CH2][", amine!(), "]1"),
        9.5,
    ),
    (
        "morpholine",
        Base,
        concat!("[CH2]1[CH2]O[CH2][CH2][", amine!(), "]1"),
        7.8,
    ),
    ("benzylamine", Base, concat!("a[CX4][", amine!(), "]"), 9.3),
    ("tertiary amine", Base, concat!("[", amine!(), ";H0]"), 9.8),
    (
        "secondary amine",
        Base,
        concat!("[", amine!(), ";H1]"),
        10.7,
    ),
    ("primary amine", Base, concat!("[", amine!(), ";H2]"), 10.6),
    (
        "aniline",
        Base,
        "a[NX3;!$(N[!#6]);!$(N[#6]=*);!$(N[#6]#*);!$(N(a)a)]",
        4.6,
    ),
    (
        "4-aminopyridine",
        Base,
        "[nX2;r6;$(n1ccc([NX3;!$(N[#6]=*)])cc1)]",
        9.2,
    ),
    (
        "2-aminopyridine",
        Base,
        "[nX2;r6;$(n1c([NX3;!$(N[#6]=*)])cccc1)]",
        6.9,
    ),
    ("diazine", Base, "[nX2;r6;$(n:n),$(n:c:n),$(n:c:c:n)]", 1.5),
    ("pyridine", Base, "[nX2;r6]", 5.2),
    (
        "benzimidazole",
        Base,
        "[nX2;r5;$(n1:c:[nX3]:c2:c:c:c:c:c:2:1)]",
        5.5,
    ),
    // An imidazole that is not fused to another ring. A purine has a lower
    // pKa at its five-membered ring, and is an azole here.
    (
        "imidazole",
        Base,
        "[nX2;r5;$(n1:c:[nX3]:[c;R1]:[c;R1]:1)]",
        6.8,
    ),
    ("azole", Base, "[nX2;r5]", 2.0),
];

/// The shift of a pKa, in pKa units, by a charge of the same sign on a site
/// that is 1, 2, … 8 bonds away. A negative charge increases the pKa of an
/// acid. A positive charge decreases the pKa of a base. A charge that is
/// more than 8 bonds away has no effect.
///
/// The values agree with the differences between the first and the second
/// pKa of these acids and bases:
///
/// - 2 bonds: phosphoric acid (2.1, 7.2) and phosphonic acids (2.0, 7.5).
/// - 3 bonds: ethylenediamine (9.9, 6.9) and oxalic acid (1.3, 4.3).
/// - 4 bonds: 1,3-diaminopropane (10.5, 8.5) and malonic acid (2.8, 5.7).
/// - 5 bonds: succinic acid (4.2, 5.6).
/// - 6 bonds: glutaric acid (4.3, 5.4).
pub(crate) const SHIFTS: [f64; 8] = [9.0, 5.0, 3.0, 2.0, 1.4, 1.0, 0.8, 0.6];
