//! The acids and bases that [`acidity`](crate::acidity) finds, with a pKa
//! for each class.
//!
//! Each value is the pKa in water at 25 °C of one published compound of
//! the class. The values below 0 and above 14 are the extrapolated values
//! that the tables give. The `source` of each row names the compound and
//! the table. The tables are:
//!
//! - **Evans**: D. H. Ripin and D. A. Evans, "pKa's of Inorganic and
//!   Oxo-Acids" and the pages that follow, the water values. The version
//!   that the ACS Organic Division updated on 16 April 2024, at
//!   <https://organicchemistrydata.org/hansreich/resources/pka/>. This
//!   version gives 14.0 for water and 0.0 for the hydronium ion.
//! - **Reich**: H. J. Reich, "Equilibrium pKa Table (H2O Solvent and
//!   Reference)", in the Bordwell pKa compilation at the same address
//!   (`pka_data/ka-water.gif`).
//! - **Williams**: R. Williams, "pKa Data Compiled by R. Williams", at the
//!   same address (`pka_data/pka-compilation-williams.pdf`), updated
//!   4/7/2022. Its value for HI cites S. Brownstein and A. E. Stillman,
//!   J. Phys. Chem. 1959, 63, 2061, the same source as its value for HBr.
//! - **Bonvicini**: P. Bonvicini, A. Levi, V. Lucchini and G. Scorrano,
//!   "The acid–base behaviour of sulphides", J. Chem. Soc., Perkin Trans. 2,
//!   1972, 2267, doi:10.1039/P29720002267. The value comes from the
//!   abstract, which gives a range. The full text was not read.
//! - **OPERA**: the experimental pKa values in water of K. Mansouri et
//!   al., J. Cheminform. 2019, 11, 60 (CC0), from the pKa file of
//!   DataWarrior. These rows are for classes that the tables of Evans,
//!   Reich and Williams do not give in water. Each row says whether its value was checked
//!   against a primary source. `tests/pka_opera.rs` compares the table
//!   with the same data, so it does not check these rows independently.
//! - **Primary source**: a value read in the paper that reports the
//!   measurement.
//!
//! A value is for a class, not for one molecule. Substituents can move the
//! pKa of a real molecule by several units from the value of its class.

use crate::acidity::{AcidClass, BaseClass};

/// One row of a table: a class, the SMARTS pattern of the class, the pKa,
/// and the compound and the table that the pKa comes from.
///
/// The last atom of the pattern is the site. For an acid, the site is the
/// atom that loses the hydrogen. For a base, the site is the atom that
/// gains it, and the pKa is the pKa of the conjugate acid.
pub(crate) struct Row<C> {
    pub(crate) class: C,
    pub(crate) smarts: &'static str,
    pub(crate) pka: f64,
    pub(crate) source: &'static str,
}

const fn row<C>(class: C, smarts: &'static str, pka: f64, source: &'static str) -> Row<C> {
    Row {
        class,
        smarts,
        pka,
        source,
    }
}

/// The carbon of the C=O of an aldehyde or a ketone: a carbon with no
/// single bond to an atom that is not carbon.
macro_rules! keto {
    () => {
        "[CX3;!$(C-[!#6])]=O"
    };
}

/// The C=O and the alkyl oxygen of an ester.
macro_rules! ester {
    () => {
        "C(=O)[OX2][#6]"
    };
}

/// A metal of group 1 or group 2 that forms a covalent bond to carbon in
/// an organometallic reagent: lithium, sodium, potassium or magnesium.
macro_rules! metal {
    () => {
        "[#3,#11,#19,#12]"
    };
}

/// A nitrogen with no neighbour that is not carbon, no aromatic
/// neighbour, and no neighbour with a double or triple bond: the nitrogen
/// of an aliphatic amine or of ammonia.
macro_rules! amine {
    () => {
        "NX3;+0;!$(N~[!#6]);!$(Na);!$(N[#6]=*);!$(N[#6]#*)"
    };
}

/// A singly bonded nitrogen of an amidine or a guanidine, with no acyl or
/// thioacyl group.
macro_rules! amino {
    () => {
        "NX3;+0;!$(N[#6,#16]=[O,S])"
    };
}

/// The doubly bonded nitrogen of an amidine or a guanidine, with only
/// carbon neighbours and no acyl, thioacyl or cyano group.
macro_rules! imino {
    () => {
        "NX2;+0;!$(N[!#6]);!$(N[#6,#16]=[O,S]);!$(NC#N)"
    };
}

/// A ring nitrogen with a second ring nitrogen next to it in an aromatic
/// ring of six atoms, as in pyridazine.
///
/// The second nitrogen of each diazine pattern has two neighbours, or
/// three neighbours and a positive charge. A neutral nitrogen with three
/// neighbours, as in cytosine, is a pyrrole-type nitrogen and does not
/// make the ring a diazine.
macro_rules! pyridazine {
    () => {
        "$(n1:[nX2,nX3+]:a:a:a:a1)"
    };
}

/// A ring nitrogen with a second ring nitrogen in position 3 of an aromatic
/// ring of six atoms, as in pyrimidine.
macro_rules! pyrimidine {
    () => {
        "$(n1:a:[nX2,nX3+]:a:a:a1)"
    };
}

/// A ring nitrogen with a second ring nitrogen in position 4 of an aromatic
/// ring of six atoms, as in pyrazine.
macro_rules! pyrazine {
    () => {
        "$(n1:a:a:[nX2,nX3+]:a:a1)"
    };
}

/// A ring atom of a 1,2,4-triazole: an aromatic ring of five atoms with
/// nitrogens in positions 1, 2 and 4.
macro_rules! triazole {
    () => {
        "$(n1:c:n:n:c1),$(n1:n:c:n:c1)"
    };
}

/// A ring nitrogen of a tetrazole: an aromatic ring of five atoms with
/// four nitrogens.
macro_rules! tetrazole {
    () => {
        "$(n1:n:n:n:c1),$(n1:n:n:c:n1),$(n1:n:c:n:n1)"
    };
}

/// A nitrogen next to a nitrogen with three neighbours in an aromatic ring
/// of five atoms, as in pyrazole. A nitrogen of a 1,2,3-triazole or of a
/// tetrazole is not a pyrazole nitrogen. Each `!` of SMARTS applies to one
/// recursive pattern only, so each ring is excluded separately.
macro_rules! pyrazole {
    () => {
        concat!(
            "$(n:[nX3])",
            ";!$(n1:n:n:c:c1);!$(n1:n:c:c:n1)",
            ";!$(n1:n:n:n:c1);!$(n1:n:n:c:n1);!$(n1:n:c:n:n1)",
        )
    };
}

/// The nitrogen of a thiazole: an aromatic ring of five atoms with the
/// sulfur in position 1 and the nitrogen in position 3.
macro_rules! thiazole {
    () => {
        "$(n1:c:s:c:c1)"
    };
}

/// The acids. An atom is the site of the first row that matches it, so the
/// more specific rows come first.
pub(crate) const ACIDS: &[Row<AcidClass>] = {
    use AcidClass::*;
    &[
        // Oxygen acids.
        row(
            PeroxyAcid,
            "[CX3](=O)[OX2][OX2H1]",
            8.2,
            "peracetic acid (Evans)",
        ),
        row(
            SulfonicAcid,
            "[SX4](=O)(=O)[OX2H1]",
            -2.6,
            "methanesulfonic acid (Evans)",
        ),
        row(
            PhosphoricAcid,
            "[PX4](=O)[OX2H1]",
            2.12,
            "phosphoric acid (Evans)",
        ),
        // Carbonic acid and the hydrogen carbonate ion come before the
        // carboxylic acid, because the pattern of a carboxylic acid also
        // matches them.
        row(
            CarbonicAcid,
            "[OX2H1][CX3](=O)[OX2H1]",
            6.35,
            "carbonic acid (Evans)",
        ),
        row(
            HydrogenCarbonate,
            "[OX1-][CX3](=O)[OX2H1]",
            10.33,
            "hydrogen carbonate ion (Evans)",
        ),
        row(
            CarboxylicAcid,
            "[CX3](=O)[OX2H1]",
            4.76,
            "acetic acid (Evans)",
        ),
        row(Phenol, "c[OX2H1]", 9.95, "phenol (Evans)"),
        row(
            HydroxamicAcid,
            "[CX3](=O)[NX3][OX2H1]",
            8.88,
            "benzohydroxamic acid (Evans)",
        ),
        row(
            Tetrazole,
            concat!("[nX3H1;", tetrazole!(), "]"),
            4.84,
            "tetrazole (OPERA, not checked against a primary source)",
        ),
        row(
            Sulfonamide,
            "[SX4](=O)(=O)[NX3;H1,H2;+0]",
            9.95,
            "benzenesulfonamide (checked against primary source)",
        ),
        row(
            Oxime,
            "[CX3]=[NX2][OX2H1]",
            11.3,
            "benzophenone oxime (Evans)",
        ),
        row(
            Hydroperoxide,
            "[OX2][OX2H1]",
            11.6,
            "hydrogen peroxide (Evans)",
        ),
        row(Water, "[OX2H2]", 14.0, "water (Evans)"),
        row(Alcohol, "[CX4][OX2H1]", 15.5, "methanol (Evans)"),
        // Protonated oxygen.
        row(Hydronium, "[OX3H3+]", 0.0, "hydronium ion (Evans)"),
        row(
            ProtonatedAlcohol,
            "[CX4][OX3H2+]",
            -2.2,
            "protonated methanol (Evans)",
        ),
        row(
            ProtonatedEther,
            "[OX3H1+;$(O([#6])[#6])]",
            -3.8,
            "protonated dimethyl ether (Evans)",
        ),
        // The conjugate acids of the C=O bases. Each has the value of its
        // base in the table of bases.
        row(
            ProtonatedAmide,
            "[NX3][CX3]=[OX2H1+]",
            -0.2,
            "protonated N,N-dimethylacetamide (Reich)",
        ),
        row(
            ProtonatedCarboxylicAcid,
            "[OX2H1][CX3]=[OX2H1+]",
            -7.8,
            "protonated benzoic acid (Evans)",
        ),
        row(
            ProtonatedEster,
            "[#6][OX2][CX3]=[OX2H1+]",
            -3.9,
            "protonated methyl acetate (Reich)",
        ),
        row(
            ProtonatedCarbonyl,
            "[#6]=[OX2H1+]",
            -6.2,
            "protonated acetophenone (Evans)",
        ),
        // Sulfur acids.
        row(Thiophenol, "c[SX2H1]", 6.5, "thiophenol (Reich)"),
        row(HydrogenSulfide, "[SX2H2]", 7.00, "hydrogen sulfide (Evans)"),
        row(Thiol, "[CX4][SX2H1]", 10.50, "ethanethiol (Williams)"),
        row(
            ProtonatedSulfide,
            "[SX3H1+;$(S([#6])[#6])]",
            -6.8,
            "protonated alkyl methyl sulfides (Bonvicini)",
        ),
        // Hydrogen halides and hydrogen cyanide.
        row(
            HydrogenFluoride,
            "[FX1H1]",
            3.17,
            "hydrogen fluoride (Evans)",
        ),
        row(
            HydrogenChloride,
            "[ClX1H1]",
            -8.0,
            "hydrogen chloride (Evans)",
        ),
        row(
            HydrogenBromide,
            "[BrX1H1]",
            -9.0,
            "hydrogen bromide (Evans)",
        ),
        row(
            HydrogenIodide,
            "[IX1H1]",
            -10.0,
            "hydrogen iodide (Williams)",
        ),
        row(
            HydrogenCyanide,
            "N#[CX2H1]",
            9.4,
            "hydrogen cyanide (Evans)",
        ),
        // Nitrogen acids.
        // The conjugate acids of the guanidine and amidine bases. The site
        // is the doubly bonded nitrogen, as in the table of bases.
        row(
            Guanidinium,
            "[NX3+;!H0;$(N=[CX3]([NX3])[NX3])]",
            13.71,
            "guanidine (Williams)",
        ),
        row(
            Amidinium,
            "[NX3+;!H0;$(N=[CX3]([#6])[NX3])]",
            12.52,
            "acetamidine (Williams)",
        ),
        row(Anilinium, "c[NX4+;!H0]", 4.6, "anilinium ion (Evans)"),
        // The conjugate acids of the azole bases. Each has the value of its
        // base in the table of bases.
        row(
            Triazolium,
            concat!("[nX3H1+;", triazole!(), "]"),
            2.5,
            "1,2,4-triazole (OPERA, not checked against a primary source)",
        ),
        row(
            Imidazolium,
            "[nX3H1+;r5;$(n:c:[nX3])]",
            6.95,
            "imidazolium ion (Evans)",
        ),
        row(
            Pyrazolium,
            concat!("[nX3H1+;r5;", pyrazole!(), "]"),
            2.61,
            "pyrazole (OPERA, not checked against a primary source)",
        ),
        row(
            Thiazolium,
            concat!("[nX3H1+;", thiazole!(), "]"),
            2.6,
            "thiazole (OPERA, not checked against a primary source)",
        ),
        // The conjugate acids of the diazine bases. Each has the value of
        // its base in the table of bases.
        row(
            Pyridazinium,
            concat!("[nX3H1+;", pyridazine!(), "]"),
            2.33,
            "pyridazine (Williams)",
        ),
        row(
            Pyrimidinium,
            concat!("[nX3H1+;", pyrimidine!(), "]"),
            1.30,
            "pyrimidine (Williams)",
        ),
        row(
            Pyrazinium,
            concat!("[nX3H1+;", pyrazine!(), "]"),
            0.6,
            "pyrazine (Williams)",
        ),
        row(Pyridinium, "[nX3H1+]", 5.21, "pyridinium ion (Evans)"),
        row(Ammonium, "[NX4+;!H0]", 10.6, "ethylammonium ion (Evans)"),
        row(
            Imide,
            "[NX3H1;$(N([CX3]=O)[CX3]=O)]",
            8.30,
            "phthalimide (Evans)",
        ),
        // Williams gives 9.38 (ref. 39) and 9.5 (ref. 6) for uracil.
        row(Uracil, "[nX3H1;$(n(c=O)c=O)]", 9.38, "uracil (Williams)"),
        row(
            ProtonatedNitrile,
            "[#6]#[NX2H1+]",
            -10.0,
            "protonated benzonitrile (Evans)",
        ),
        row(
            Phosphonium,
            "[PX4+;!H0;!$(P~[!#6])]",
            9.1,
            "triethylphosphonium ion (Evans)",
        ),
        row(Amide, "[CX3](=O)[NX3;H1,H2]", 15.1, "acetamide (Evans)"),
        row(Pyrrole, "[nX3H1]", 15.0, "pyrrole (Reich)"),
        row(
            Aniline,
            "c[NX3;H1,H2;+0;!$(N~[!#6]);!$(N[#6]=*)]",
            28.0,
            "aniline (Reich)",
        ),
        row(
            Amine,
            concat!("[", amine!(), ";!H0]"),
            36.0,
            "diisopropylamine (Reich)",
        ),
        // Carbon acids.
        row(
            Cyclopentadiene,
            "[#6]1=[#6][#6]=[#6][CX4;!H0]1",
            15.0,
            "cyclopentadiene (Evans)",
        ),
        row(
            BetaDiketone,
            concat!("[CX4;!H0;$(C(", keto!(), ")", keto!(), ")]"),
            9.0,
            "acetylacetone (Evans)",
        ),
        row(
            BetaKetoEster,
            concat!("[CX4;!H0;$(C(", keto!(), ")", ester!(), ")]"),
            10.7,
            "ethyl acetoacetate (Reich)",
        ),
        row(
            Malonate,
            concat!("[CX4;!H0;$(C(", ester!(), ")", ester!(), ")]"),
            12.9,
            "diethyl malonate (Reich)",
        ),
        row(
            Malononitrile,
            "[CX4;!H0;$(C(C#N)C#N)]",
            11.2,
            "malononitrile (Reich)",
        ),
        row(
            AlphaToNitro,
            "[CX4;!H0;$(C[NX3+](=O)[O-]),$(C[NX3](=O)=O)]",
            10.2,
            "nitromethane (Reich)",
        ),
        row(
            AlphaToAldehyde,
            "[CX4;!H0;$(C[CX3H1]=O)]",
            16.7,
            "acetaldehyde (Reich)",
        ),
        row(
            AlphaToKetone,
            concat!("[CX4;!H0;$(C", keto!(), ")]"),
            19.3,
            "acetone (Reich)",
        ),
        row(
            AlphaToEster,
            concat!("[CX4;!H0;$(C", ester!(), ")]"),
            24.0,
            "ethyl acetate (Reich)",
        ),
        row(
            AlphaToNitrile,
            "[CX4;!H0;$(CC#N)]",
            25.0,
            "acetonitrile (Reich)",
        ),
        row(TerminalAlkyne, "[#6]#[CX2H1]", 24.0, "acetylene (Evans)"),
        row(Benzylic, "[CX4;!H0;$(Ca)]", 41.0, "toluene (Evans)"),
        row(
            Allylic,
            "[CX4;!H0;$(C[CX3]=[CX3])]",
            43.0,
            "propene (Evans)",
        ),
        row(Aryl, "[c;!H0]", 43.0, "benzene (Evans)"),
        row(Vinylic, "[#6]=[CX3;!H0]", 50.0, "ethylene (Evans)"),
        row(Alkane, "[CX4;!H0;+0]", 50.0, "ethane (Reich)"),
    ]
};

/// The bases. The pKa is the pKa of the conjugate acid. An atom is the
/// site of the first row that matches it, so the more specific rows come
/// first.
pub(crate) const BASES: &[Row<BaseClass>] = {
    use BaseClass::*;
    &[
        // Anions.
        row(Hydride, "[#1-]", 36.0, "hydrogen (Evans)"),
        row(Hydroxide, "[OX1H1-]", 14.0, "water (Evans)"),
        // Either oxygen without a hydrogen of a carbonate or a hydrogen
        // carbonate ion. These rows come before the carboxylate, because
        // the pattern of a carboxylate also matches them.
        row(
            Carbonate,
            "[OX1;$([O-][CX3](=O)[OX1-]),$(O=[CX3]([OX1-])[OX1-])]",
            10.33,
            "hydrogen carbonate ion (Evans)",
        ),
        row(
            HydrogenCarbonate,
            "[OX1;$([O-][CX3](=O)[OX2H1]),$(O=[CX3]([OX2H1])[OX1-])]",
            6.35,
            "carbonic acid (Evans)",
        ),
        // Either oxygen of a carboxylate or a sulfonate. The two oxygens
        // are equivalent, although the input writes one with the charge.
        row(
            Carboxylate,
            "[OX1;$([O-][CX3]=O),$(O=[CX3][O-])]",
            4.76,
            "acetic acid (Evans)",
        ),
        row(
            Sulfonate,
            "[OX1;$([O-][SX4](=O)=O),$(O=[SX4](=O)[O-])]",
            -2.6,
            "methanesulfonic acid (Evans)",
        ),
        row(Phenoxide, "c[OX1-]", 9.95, "phenol (Evans)"),
        // The conjugate acid that forms at equilibrium is the ketone, not
        // the enol.
        row(Enolate, "[CX3]=[CX3][OX1-]", 19.3, "acetone (Reich)"),
        row(Alkoxide, "[CX4][OX1-]", 15.5, "methanol (Evans)"),
        row(Thiophenolate, "c[SX1-]", 6.5, "thiophenol (Reich)"),
        row(Thiolate, "[CX4][SX1-]", 10.50, "ethanethiol (Williams)"),
        row(Hydrosulfide, "[SX1H1-]", 7.00, "hydrogen sulfide (Evans)"),
        // The nitrogen of the cyanide ion has no other neighbour. The
        // carbon of an isocyanide, R–N⁺≡C⁻, is not a cyanide ion.
        row(Cyanide, "[NX1]#[CX1-]", 9.4, "hydrogen cyanide (Evans)"),
        row(
            Acetylide,
            concat!("[#6;$([CX1-]#[#6]),$([CX2](", metal!(), ")#[#6])]"),
            24.0,
            "acetylene (Evans)",
        ),
        // The aromatic anion of cyclopentadiene.
        row(
            Cyclopentadienide,
            "[c-;r5]",
            15.0,
            "cyclopentadiene (Evans)",
        ),
        // Other carbanions, and a carbon bonded to lithium or magnesium.
        // The carbon of an isocyanide or of carbon monoxide, C⁻≡N⁺ or
        // C⁻≡O⁺, has a formal charge but is not a carbanion.
        row(
            Carbanion,
            "[#6;-1,$([#6][#3,#12]);!$([#6-]#[+])]",
            50.0,
            "ethane (Reich)",
        ),
        row(
            AmideIon,
            "[NX2-;!$(N~[!#6]);!$(N[#6]=*)]",
            36.0,
            "diisopropylamine (Reich)",
        ),
        row(Fluoride, "[F-]", 3.17, "hydrogen fluoride (Evans)"),
        row(Chloride, "[Cl-]", -8.0, "hydrogen chloride (Evans)"),
        row(Bromide, "[Br-]", -9.0, "hydrogen bromide (Evans)"),
        row(Iodide, "[I-]", -10.0, "hydrogen iodide (Williams)"),
        // Nitrogen bases.
        row(
            Guanidine,
            concat!("[", amino!(), "][CX3]([", amino!(), "])=[", imino!(), "]"),
            13.71,
            "guanidine (Williams)",
        ),
        row(
            Amidine,
            concat!("[", amino!(), "][CX3;!$(C[!#6;!#7])]=[", imino!(), "]"),
            12.52,
            "acetamidine (Williams)",
        ),
        row(
            Amine,
            concat!("[", amine!(), "]"),
            10.6,
            "ethylammonium ion (Evans)",
        ),
        row(
            Aniline,
            "[NX3;+0;$(Nc);!$(N~[!#6]);!$(N[#6]=*);!$(N[#6]#*)]",
            4.6,
            "anilinium ion (Evans)",
        ),
        // A 1,2,4-triazole matches the pattern of imidazole too, so its
        // row comes first. A nitrogen of a tetrazole is not a base in this
        // table.
        row(
            Triazole,
            concat!("[nX2;", triazole!(), "]"),
            2.5,
            "1,2,4-triazole (OPERA, not checked against a primary source)",
        ),
        row(
            Imidazole,
            "[nX2;r5;$(n:c:[nX3]);!$(n:n)]",
            6.95,
            "imidazolium ion (Evans)",
        ),
        row(
            Pyrazole,
            concat!("[nX2;r5;", pyrazole!(), "]"),
            2.61,
            "pyrazole (OPERA, not checked against a primary source)",
        ),
        row(
            Thiazole,
            concat!("[nX2;", thiazole!(), "]"),
            2.6,
            "thiazole (OPERA, not checked against a primary source)",
        ),
        // Williams gives two values for pyrazine, 1.1 (ref. 49) and 0.6
        // (ref. 39). The value is the one of ref. 39, which is also the
        // source of the value of uracil.
        row(
            Pyridazine,
            concat!("[nX2;", pyridazine!(), "]"),
            2.33,
            "pyridazine (Williams)",
        ),
        row(
            Pyrimidine,
            concat!("[nX2;", pyrimidine!(), "]"),
            1.30,
            "pyrimidine (Williams)",
        ),
        row(
            Pyrazine,
            concat!("[nX2;", pyrazine!(), "]"),
            0.6,
            "pyrazine (Williams)",
        ),
        row(Pyridine, "[nX2;r6]", 5.21, "pyridinium ion (Evans)"),
        row(
            Nitrile,
            "[#6]#[NX1]",
            -10.0,
            "protonated benzonitrile (Evans)",
        ),
        // Phosphorus bases.
        row(
            Phosphine,
            "[PX3;+0;!$(P~[!#6])]",
            9.1,
            "triethylphosphonium ion (Evans)",
        ),
        // Oxygen bases.
        row(Water, "[OX2H2]", 0.0, "hydronium ion (Evans)"),
        row(Alcohol, "[CX4][OX2H1]", -2.2, "protonated methanol (Evans)"),
        row(
            Ether,
            "[OX2;+0;$(O([CX4])[CX4])]",
            -3.8,
            "protonated dimethyl ether (Evans)",
        ),
        row(
            Amide,
            "[NX3][CX3]=[OX1]",
            -0.2,
            "protonated N,N-dimethylacetamide (Reich)",
        ),
        row(
            CarboxylicAcid,
            "[OX2H1][CX3]=[OX1]",
            -7.8,
            "protonated benzoic acid (Evans)",
        ),
        row(
            Ester,
            "[#6][OX2][CX3]=[OX1]",
            -3.9,
            "protonated methyl acetate (Reich)",
        ),
        row(
            Ketone,
            "[#6][CX3;!$(C-[!#6])]=[OX1]",
            -6.2,
            "protonated acetophenone (Evans)",
        ),
        row(
            Sulfoxide,
            "[OX1;$(O=[SX3]([#6])[#6]),$([O-][SX3+]([#6])[#6])]",
            -1.8,
            "protonated dimethyl sulfoxide (Evans)",
        ),
        // Sulfur bases.
        // Bonvicini et al. give two numbers for the conjugate acids of
        // alkyl methyl sulfides: the pKBH+ from the Bunnett–Olsen equation
        // (−6.7 to −6.9) and the −H0 at half protonation (−5.4 to −5.7).
        // The value is the middle of the pKBH+ range. The Reich table gives
        // −5.4 for (CH3)2SH+ with no reference. That number is the lowest
        // −H0 at half protonation, which is not a pKa for a base that does
        // not follow H0.
        row(
            Sulfide,
            "[SX2;+0;$(S([#6])[#6])]",
            -6.8,
            "protonated alkyl methyl sulfides (Bonvicini)",
        ),
    ]
};
