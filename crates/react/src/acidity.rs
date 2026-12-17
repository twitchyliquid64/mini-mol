//! The acids and bases of a molecule, with a pKa for each: [`acidity`].
//!
//! A table of classes gives the sites. Each class has a SMARTS pattern and
//! the pKa of one published compound of the class. The table and its
//! sources are in `data/acidity.rs`.

use std::sync::LazyLock;

use mm_algo::Pka;
use mm_core::AtomId;
use mm_parse::smarts;
use mm_query::{MatchOptions, Query, QueryAtomId, Target, Uniqueness};

use crate::Reactant;
use crate::data::acidity::{ACIDS, BASES, Row};

/// The class of an acid site: the group that contains the atom that loses
/// the hydrogen.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AcidClass {
    /// The O–H of a peroxy acid, RC(=O)OOH.
    PeroxyAcid,
    /// The O–H of a sulfonic acid, RSO₃H.
    SulfonicAcid,
    /// An O–H of phosphoric acid or of a phosphate or phosphonate ester.
    PhosphoricAcid,
    /// An O–H of carbonic acid, H₂CO₃.
    CarbonicAcid,
    /// The O–H of the hydrogen carbonate ion, HCO₃⁻.
    HydrogenCarbonate,
    /// The O–H of a carboxylic acid.
    CarboxylicAcid,
    /// The O–H of a phenol.
    Phenol,
    /// The O–H of a hydroxamic acid, RC(=O)NHOH.
    HydroxamicAcid,
    /// The N–H of a tetrazole.
    Tetrazole,
    /// An N–H of a sulfonamide, RSO₂NH₂ or RSO₂NHR.
    Sulfonamide,
    /// The O–H of an oxime.
    Oxime,
    /// The O–H of a hydroperoxide or of hydrogen peroxide.
    Hydroperoxide,
    /// The O–H of water.
    Water,
    /// The O–H of an alcohol.
    Alcohol,
    /// The hydronium ion, H₃O⁺.
    Hydronium,
    /// An alcohol with a hydrogen on its oxygen, ROH₂⁺.
    ProtonatedAlcohol,
    /// An ether with a hydrogen on its oxygen, R₂OH⁺.
    ProtonatedEther,
    /// An amide with a hydrogen on the oxygen of its C=O.
    ProtonatedAmide,
    /// A carboxylic acid with a hydrogen on the oxygen of its C=O.
    ProtonatedCarboxylicAcid,
    /// An ester with a hydrogen on the oxygen of its C=O.
    ProtonatedEster,
    /// A ketone or an aldehyde with a hydrogen on its oxygen, R₂C=OH⁺.
    ProtonatedCarbonyl,
    /// The S–H of a thiophenol.
    Thiophenol,
    /// Hydrogen sulfide, H₂S.
    HydrogenSulfide,
    /// The S–H of an alkanethiol.
    Thiol,
    /// A sulfide with a hydrogen on its sulfur, R₂SH⁺.
    ProtonatedSulfide,
    /// Hydrogen fluoride.
    HydrogenFluoride,
    /// Hydrogen chloride.
    HydrogenChloride,
    /// Hydrogen bromide.
    HydrogenBromide,
    /// Hydrogen iodide.
    HydrogenIodide,
    /// Hydrogen cyanide.
    HydrogenCyanide,
    /// An N–H of the doubly bonded nitrogen of a guanidinium ion.
    Guanidinium,
    /// An N–H of the doubly bonded nitrogen of an amidinium ion.
    Amidinium,
    /// An N–H of an ammonium ion on an aromatic carbon, ArNH₃⁺.
    Anilinium,
    /// The N–H of a 1,2,4-triazole with a hydrogen on the ring nitrogen
    /// that is the base.
    Triazolium,
    /// The N–H of an imidazolium ion.
    Imidazolium,
    /// The N–H of a pyrazole with a hydrogen on the ring nitrogen that is
    /// the base.
    Pyrazolium,
    /// The N–H of a thiazole with a hydrogen on its ring nitrogen.
    Thiazolium,
    /// The N–H of a pyridazine with a hydrogen on one ring nitrogen.
    Pyridazinium,
    /// The N–H of a pyrimidine with a hydrogen on one ring nitrogen.
    Pyrimidinium,
    /// The N–H of a pyrazine with a hydrogen on one ring nitrogen.
    Pyrazinium,
    /// The N–H of an aromatic nitrogen with a positive charge, as in the
    /// pyridinium ion.
    Pyridinium,
    /// An N–H of an ammonium ion, R₃NH⁺ or NH₄⁺.
    Ammonium,
    /// The N–H of an imide, (RCO)₂NH.
    Imide,
    /// The N–H between the two C=O groups of a uracil, as in uracil and
    /// thymine: an aromatic nitrogen with a hydrogen and two C=O neighbours.
    Uracil,
    /// A nitrile with a hydrogen on its nitrogen, RC≡NH⁺.
    ProtonatedNitrile,
    /// The P–H of a phosphonium ion, R₃PH⁺.
    Phosphonium,
    /// An N–H of an amide.
    Amide,
    /// The N–H of an aromatic ring, as in pyrrole.
    Pyrrole,
    /// An N–H of an aniline.
    Aniline,
    /// An N–H of an aliphatic amine or of ammonia.
    Amine,
    /// The CH₂ of cyclopentadiene, which gives an aromatic anion.
    Cyclopentadiene,
    /// A C–H between the C=O groups of two ketones or aldehydes, as in
    /// acetylacetone.
    BetaDiketone,
    /// A C–H between the C=O of a ketone and the C=O of an ester, as in
    /// ethyl acetoacetate.
    BetaKetoEster,
    /// A C–H between the C=O groups of two esters, as in diethyl malonate.
    Malonate,
    /// A C–H between two C≡N groups.
    Malononitrile,
    /// A C–H next to a nitro group.
    AlphaToNitro,
    /// A C–H next to the C=O of an aldehyde.
    AlphaToAldehyde,
    /// A C–H next to the C=O of a ketone.
    AlphaToKetone,
    /// A C–H next to the C=O of an ester.
    AlphaToEster,
    /// A C–H next to a C≡N.
    AlphaToNitrile,
    /// The C–H of a terminal alkyne.
    TerminalAlkyne,
    /// A C–H of a saturated carbon on an aromatic ring.
    Benzylic,
    /// A C–H of a saturated carbon on a C=C.
    Allylic,
    /// A C–H of an aromatic ring.
    Aryl,
    /// A C–H of a C=C that is not in an aromatic ring.
    Vinylic,
    /// A C–H of a saturated carbon with no group that stabilises the anion.
    Alkane,
}

impl AcidClass {
    /// Returns the name of the class, for example `carboxylic acid`.
    pub const fn name(self) -> &'static str {
        match self {
            AcidClass::PeroxyAcid => "peroxy acid",
            AcidClass::SulfonicAcid => "sulfonic acid",
            AcidClass::PhosphoricAcid => "phosphoric acid",
            AcidClass::CarbonicAcid => "carbonic acid",
            AcidClass::HydrogenCarbonate => "hydrogen carbonate",
            AcidClass::CarboxylicAcid => "carboxylic acid",
            AcidClass::Phenol => "phenol",
            AcidClass::HydroxamicAcid => "hydroxamic acid",
            AcidClass::Tetrazole => "tetrazole N–H",
            AcidClass::Sulfonamide => "sulfonamide N–H",
            AcidClass::Oxime => "oxime",
            AcidClass::Hydroperoxide => "hydroperoxide",
            AcidClass::Water => "water",
            AcidClass::Alcohol => "alcohol",
            AcidClass::Hydronium => "hydronium",
            AcidClass::ProtonatedAlcohol => "protonated alcohol",
            AcidClass::ProtonatedEther => "protonated ether",
            AcidClass::ProtonatedAmide => "protonated amide",
            AcidClass::ProtonatedCarboxylicAcid => "protonated carboxylic acid",
            AcidClass::ProtonatedEster => "protonated ester",
            AcidClass::ProtonatedCarbonyl => "protonated carbonyl",
            AcidClass::Thiophenol => "thiophenol",
            AcidClass::HydrogenSulfide => "hydrogen sulfide",
            AcidClass::Thiol => "thiol",
            AcidClass::ProtonatedSulfide => "protonated sulfide",
            AcidClass::HydrogenFluoride => "hydrogen fluoride",
            AcidClass::HydrogenChloride => "hydrogen chloride",
            AcidClass::HydrogenBromide => "hydrogen bromide",
            AcidClass::HydrogenIodide => "hydrogen iodide",
            AcidClass::HydrogenCyanide => "hydrogen cyanide",
            AcidClass::Guanidinium => "guanidinium",
            AcidClass::Amidinium => "amidinium",
            AcidClass::Anilinium => "anilinium",
            AcidClass::Triazolium => "triazolium",
            AcidClass::Imidazolium => "imidazolium",
            AcidClass::Pyrazolium => "pyrazolium",
            AcidClass::Thiazolium => "thiazolium",
            AcidClass::Pyridazinium => "pyridazinium",
            AcidClass::Pyrimidinium => "pyrimidinium",
            AcidClass::Pyrazinium => "pyrazinium",
            AcidClass::Pyridinium => "pyridinium",
            AcidClass::Ammonium => "ammonium",
            AcidClass::Imide => "imide",
            AcidClass::Uracil => "uracil N–H",
            AcidClass::ProtonatedNitrile => "protonated nitrile",
            AcidClass::Phosphonium => "phosphonium",
            AcidClass::Amide => "amide N–H",
            AcidClass::Pyrrole => "pyrrole N–H",
            AcidClass::Aniline => "aniline N–H",
            AcidClass::Amine => "amine N–H",
            AcidClass::Cyclopentadiene => "cyclopentadiene",
            AcidClass::BetaDiketone => "β-diketone",
            AcidClass::BetaKetoEster => "β-keto ester",
            AcidClass::Malonate => "malonate",
            AcidClass::Malononitrile => "malononitrile",
            AcidClass::AlphaToNitro => "α to nitro",
            AcidClass::AlphaToAldehyde => "α to aldehyde",
            AcidClass::AlphaToKetone => "α to ketone",
            AcidClass::AlphaToEster => "α to ester",
            AcidClass::AlphaToNitrile => "α to nitrile",
            AcidClass::TerminalAlkyne => "terminal alkyne",
            AcidClass::Benzylic => "benzylic C–H",
            AcidClass::Allylic => "allylic C–H",
            AcidClass::Aryl => "aryl C–H",
            AcidClass::Vinylic => "vinylic C–H",
            AcidClass::Alkane => "alkane C–H",
        }
    }
}

/// The class of a base site: the group that contains the atom that gains
/// the hydrogen.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BaseClass {
    /// The hydride ion, H⁻.
    Hydride,
    /// The hydroxide ion, HO⁻.
    Hydroxide,
    /// An oxygen of the carbonate ion, CO₃²⁻.
    Carbonate,
    /// An oxygen of the hydrogen carbonate ion, HCO₃⁻, that has no
    /// hydrogen.
    HydrogenCarbonate,
    /// An oxygen of a carboxylate ion.
    Carboxylate,
    /// An oxygen of a sulfonate ion.
    Sulfonate,
    /// The oxygen of a phenoxide ion.
    Phenoxide,
    /// The oxygen of an enolate ion. The conjugate acid is the ketone that
    /// forms at equilibrium.
    Enolate,
    /// The oxygen of an alkoxide ion.
    Alkoxide,
    /// The sulfur of a thiophenolate ion.
    Thiophenolate,
    /// The sulfur of an alkanethiolate ion.
    Thiolate,
    /// The hydrosulfide ion, HS⁻.
    Hydrosulfide,
    /// The carbon of the cyanide ion.
    Cyanide,
    /// The carbon of an acetylide: an alkyne carbon with a negative charge
    /// or with a bond to lithium, sodium, potassium or magnesium.
    Acetylide,
    /// A carbon of the cyclopentadienyl anion or of another aromatic ring of
    /// five atoms with a negative charge on a carbon.
    Cyclopentadienide,
    /// A carbon with a negative charge, or with a bond to lithium or
    /// magnesium, as in butyllithium or a Grignard reagent.
    Carbanion,
    /// The nitrogen of the anion of an amine, R₂N⁻, as in lithium
    /// diisopropylamide.
    AmideIon,
    /// The fluoride ion.
    Fluoride,
    /// The chloride ion.
    Chloride,
    /// The bromide ion.
    Bromide,
    /// The iodide ion.
    Iodide,
    /// The doubly bonded nitrogen of a guanidine.
    Guanidine,
    /// The doubly bonded nitrogen of an amidine.
    Amidine,
    /// The nitrogen of an aliphatic amine or of ammonia.
    Amine,
    /// The nitrogen of an aniline.
    Aniline,
    /// A ring nitrogen with no hydrogen of a 1,2,4-triazole.
    Triazole,
    /// The nitrogen of an imidazole that has no hydrogen.
    Imidazole,
    /// The nitrogen of a pyrazole that has no hydrogen.
    Pyrazole,
    /// The nitrogen of a thiazole.
    Thiazole,
    /// A ring nitrogen of a pyridazine: two ring nitrogens next to each
    /// other in a ring of six atoms.
    Pyridazine,
    /// A ring nitrogen of a pyrimidine: two ring nitrogens in positions 1
    /// and 3 of a ring of six atoms.
    Pyrimidine,
    /// A ring nitrogen of a pyrazine: two ring nitrogens in positions 1
    /// and 4 of a ring of six atoms.
    Pyrazine,
    /// The nitrogen of a pyridine.
    Pyridine,
    /// The nitrogen of a nitrile.
    Nitrile,
    /// The phosphorus of a phosphine.
    Phosphine,
    /// The oxygen of water.
    Water,
    /// The oxygen of an alcohol.
    Alcohol,
    /// The oxygen of a dialkyl ether.
    Ether,
    /// The oxygen of the C=O of an amide.
    Amide,
    /// The oxygen of the C=O of a carboxylic acid.
    CarboxylicAcid,
    /// The oxygen of the C=O of an ester.
    Ester,
    /// The oxygen of the C=O of a ketone or an aldehyde.
    Ketone,
    /// The oxygen of a sulfoxide.
    Sulfoxide,
    /// The sulfur of a sulfide.
    Sulfide,
}

impl BaseClass {
    /// Returns the name of the class, for example `alkoxide`.
    pub const fn name(self) -> &'static str {
        match self {
            BaseClass::Hydride => "hydride",
            BaseClass::Hydroxide => "hydroxide",
            BaseClass::Carbonate => "carbonate",
            BaseClass::HydrogenCarbonate => "hydrogen carbonate",
            BaseClass::Carboxylate => "carboxylate",
            BaseClass::Sulfonate => "sulfonate",
            BaseClass::Phenoxide => "phenoxide",
            BaseClass::Enolate => "enolate",
            BaseClass::Alkoxide => "alkoxide",
            BaseClass::Thiophenolate => "thiophenolate",
            BaseClass::Thiolate => "thiolate",
            BaseClass::Hydrosulfide => "hydrosulfide",
            BaseClass::Cyanide => "cyanide",
            BaseClass::Acetylide => "acetylide",
            BaseClass::Cyclopentadienide => "cyclopentadienide",
            BaseClass::Carbanion => "carbanion",
            BaseClass::AmideIon => "amide ion",
            BaseClass::Fluoride => "fluoride",
            BaseClass::Chloride => "chloride",
            BaseClass::Bromide => "bromide",
            BaseClass::Iodide => "iodide",
            BaseClass::Guanidine => "guanidine",
            BaseClass::Amidine => "amidine",
            BaseClass::Amine => "amine",
            BaseClass::Aniline => "aniline",
            BaseClass::Triazole => "triazole",
            BaseClass::Imidazole => "imidazole",
            BaseClass::Pyrazole => "pyrazole",
            BaseClass::Thiazole => "thiazole",
            BaseClass::Pyridazine => "pyridazine",
            BaseClass::Pyrimidine => "pyrimidine",
            BaseClass::Pyrazine => "pyrazine",
            BaseClass::Pyridine => "pyridine",
            BaseClass::Nitrile => "nitrile",
            BaseClass::Phosphine => "phosphine",
            BaseClass::Water => "water",
            BaseClass::Alcohol => "alcohol",
            BaseClass::Ether => "ether",
            BaseClass::Amide => "amide C=O",
            BaseClass::CarboxylicAcid => "carboxylic acid C=O",
            BaseClass::Ester => "ester C=O",
            BaseClass::Ketone => "ketone C=O",
            BaseClass::Sulfoxide => "sulfoxide",
            BaseClass::Sulfide => "sulfide",
        }
    }

    /// Returns the pKa of the conjugate acid of the class, from the row of
    /// the class in `data/acidity.rs`.
    pub(crate) fn conjugate_acid(self) -> Pka {
        BASES
            .iter()
            .find(|row| row.class == self)
            .and_then(|row| Pka::new(row.pka))
            .expect("the table has one row with a finite pKa for each class")
    }
}

/// An atom that can lose a hydrogen.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Acid {
    atom: AtomId,
    class: AcidClass,
    pka: Pka,
    source: &'static str,
}

impl Acid {
    /// Returns the atom that loses the hydrogen.
    pub fn atom(&self) -> AtomId {
        self.atom
    }

    /// Returns the class of the site.
    pub fn class(&self) -> AcidClass {
        self.class
    }

    /// Returns the pKa of the class on the aqueous scale.
    pub fn pka(&self) -> Pka {
        self.pka
    }

    /// Returns the compound and the table that the pKa comes from, for
    /// example `acetic acid (Evans)`.
    pub fn source(&self) -> &'static str {
        self.source
    }
}

/// An atom that can gain a hydrogen.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Base {
    atom: AtomId,
    class: BaseClass,
    conjugate_acid: Pka,
    source: &'static str,
}

impl Base {
    /// Returns the atom that gains the hydrogen.
    pub fn atom(&self) -> AtomId {
        self.atom
    }

    /// Returns the class of the site.
    pub fn class(&self) -> BaseClass {
        self.class
    }

    /// Returns the pKa of the conjugate acid of the class on the aqueous
    /// scale. A higher value means a stronger base.
    pub fn conjugate_acid(&self) -> Pka {
        self.conjugate_acid
    }

    /// Returns the compound and the table that the pKa of the conjugate
    /// acid comes from, for example `methanol (Evans)`.
    pub fn source(&self) -> &'static str {
        self.source
    }
}

/// The acids and bases of a molecule, as [`acidity`] returns them.
#[derive(Debug, Clone, PartialEq)]
pub struct Acidity {
    acids: Vec<Acid>,
    bases: Vec<Base>,
}

impl Acidity {
    /// Returns the acid sites, in order of atom.
    pub fn acids(&self) -> &[Acid] {
        &self.acids
    }

    /// Returns the base sites, in order of atom.
    pub fn bases(&self) -> &[Base] {
        &self.bases
    }

    /// Returns the acid with the lowest pKa, or `None` if there is no acid.
    /// If two acids have the same pKa, returns the first.
    pub fn strongest_acid(&self) -> Option<&Acid> {
        self.acids
            .iter()
            .reduce(|best, acid| if acid.pka < best.pka { acid } else { best })
    }

    /// Returns the base with the highest pKa of its conjugate acid, or
    /// `None` if there is no base. If two bases have the same value,
    /// returns the first.
    pub fn strongest_base(&self) -> Option<&Base> {
        self.bases.iter().reduce(|best, base| {
            if base.conjugate_acid > best.conjugate_acid {
                base
            } else {
                best
            }
        })
    }
}

/// Finds the atoms of the molecule of `reactant` that can lose a hydrogen
/// (acids) and the atoms that can gain one (bases), with a pKa for each.
///
/// The molecule is used as written. An amine is a base and an ammonium ion
/// is an acid. A covalent bond to a metal is also used as written: a
/// carbon bonded to lithium or magnesium is a [`BaseClass::Carbanion`], but
/// the oxygen of `CCO[Na]` is not an alkoxide. Write the salt as ions
/// (`CC[O-].[Na+]`) to get the alkoxide.
///
/// An atom can be both an acid and a base, as the oxygen of water or of an
/// alcohol is.
///
/// # The pKa
///
/// The pKa is on the aqueous scale. The values below 0 and above 14 are the
/// extrapolated values that the published tables give. Each class has one
/// value: the pKa of one published compound of the class. The effect of
/// other substituents is not modelled. A second group that stabilises the
/// anion on the same carbon is modelled only where the table has a class
/// for the pair ([`AcidClass::BetaDiketone`], [`AcidClass::Malonate`] and
/// others). The pKa of a real molecule can therefore differ by several
/// units from the value of its class: trifluoroethanol (12.5) gets the
/// value of an alcohol (15.5).
///
/// The pKa of a base is the pKa of its conjugate acid. Compare it with the
/// pKa of an acid to find the direction of an acid–base reaction: the
/// reaction goes to the side of the weaker acid.
///
/// An atom with no class in the table is not listed, although it can still
/// gain or lose a hydrogen.
///
/// ```
/// use mm_react::{AcidClass, BaseClass, Reactant, acidity};
///
/// // Acetylacetone and ethoxide.
/// let acac = mm_parse::smiles::molecule("CC(=O)CC(C)=O").unwrap();
/// let acid = acidity(&Reactant::new(&acac));
/// let acid = acid.strongest_acid().unwrap();
/// assert_eq!(acid.class(), AcidClass::BetaDiketone);
/// assert_eq!(acid.atom().index(), 3);
///
/// let ethoxide = mm_parse::smiles::molecule("CC[O-]").unwrap();
/// let base = acidity(&Reactant::new(&ethoxide));
/// let base = base.strongest_base().unwrap();
/// assert_eq!(base.class(), BaseClass::Alkoxide);
/// // Ethoxide removes the hydrogen: ethanol is the weaker acid.
/// assert!(base.conjugate_acid() > acid.pka());
/// ```
pub fn acidity(reactant: &Reactant) -> Acidity {
    let target = reactant.target();
    Acidity {
        acids: sites(target, &ACID_PATTERNS)
            .map(|(atom, pattern)| Acid {
                atom,
                class: pattern.class,
                pka: pattern.pka,
                source: pattern.source,
            })
            .collect(),
        bases: sites(target, &BASE_PATTERNS)
            .map(|(atom, pattern)| Base {
                atom,
                class: pattern.class,
                conjugate_acid: pattern.pka,
                source: pattern.source,
            })
            .collect(),
    }
}

/// A row of a table with its parsed pattern.
struct Pattern<C> {
    class: C,
    query: Query,
    site: QueryAtomId,
    pka: Pka,
    source: &'static str,
}

impl<C: Copy> Pattern<C> {
    fn new(row: &Row<C>) -> Pattern<C> {
        let query = smarts::parse(row.smarts)
            .unwrap_or_else(|error| panic!("the pattern {} is not valid: {error}", row.smarts));
        let site = query.atoms().last().expect("a pattern has atoms");
        Pattern {
            class: row.class,
            query,
            site,
            pka: Pka::new(row.pka).expect("the table has a finite pKa for each row"),
            source: row.source,
        }
    }
}

static ACID_PATTERNS: LazyLock<Vec<Pattern<AcidClass>>> =
    LazyLock::new(|| ACIDS.iter().map(Pattern::new).collect());

static BASE_PATTERNS: LazyLock<Vec<Pattern<BaseClass>>> =
    LazyLock::new(|| BASES.iter().map(Pattern::new).collect());

/// Returns each atom that a pattern of `patterns` matches at its site,
/// with the first such pattern, in order of atom.
fn sites<'p, C>(
    target: &Target<'_>,
    patterns: &'p [Pattern<C>],
) -> impl Iterator<Item = (AtomId, &'p Pattern<C>)> {
    // Every map, not one map for each set of atoms. In a symmetric pattern,
    // such as that of a terminal alkyne, two maps cover the same atoms with
    // a different site.
    let options = MatchOptions {
        uniqueness: Uniqueness::Mapping,
        ..MatchOptions::default()
    };
    let mut found: Vec<(AtomId, usize)> = patterns
        .iter()
        .enumerate()
        .flat_map(|(at, pattern)| {
            pattern
                .query
                .matches(target, options)
                .map(move |found| (found[pattern.site], at))
        })
        .collect();
    // For each atom, keep the first pattern in the table.
    found.sort_unstable();
    found.dedup_by_key(|(atom, _)| *atom);
    found
        .into_iter()
        .map(move |(atom, at)| (atom, &patterns[at]))
}
