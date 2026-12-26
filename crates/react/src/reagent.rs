//! The roles of a reagent: [`reagent`].

use std::sync::LazyLock;

use mm_algo::{Pka, components};
use mm_core::{
    Atom, AtomId, AtomMap, AtomRef, BondEdit, BondRef, CheckedMolecule, Element, Hydrogens,
    Molecule, MoleculeBuilder,
};
use mm_parse::{smarts, smiles};
use mm_query::{Query, Target};

use crate::data::reagents::REAGENTS;
use crate::reactivity::{Hardness, Role, SiteKind, reactive_sites};
use crate::{BaseClass, Reactant, acidity};

/// The strength of a base, a nucleophile or a Brønsted acid.
///
/// The order is from weak to strong. [`Strength::of_base`],
/// [`Strength::of_acid`] and [`Strength::of_nucleophile`] give the limits
/// for a reagent that is not in the table of named reagents.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Strength {
    Weak,
    Moderate,
    Strong,
}

impl Strength {
    /// Returns the strength of a base from the pKa of its conjugate acid,
    /// or `None` if the pKa is below 3 and the atom is not a useful base.
    ///
    /// - `Strong`: 14 or more. Hydroxide, alkoxides, amide ions,
    ///   carbanions and the hydride ion.
    /// - `Moderate`: from 7 to 14. Amines and phenoxides.
    /// - `Weak`: from 3 to 7. Carboxylates, pyridines and anilines.
    pub fn of_base(conjugate_acid: Pka) -> Option<Strength> {
        match conjugate_acid.value() {
            pka if pka >= 14.0 => Some(Strength::Strong),
            pka if pka >= 7.0 => Some(Strength::Moderate),
            pka if pka >= 3.0 => Some(Strength::Weak),
            _ => None,
        }
    }

    /// Returns the strength of a Brønsted acid from its pKa, or `None` if
    /// the pKa is 11 or more and the molecule is not a useful acid.
    ///
    /// - `Strong`: below 1. The hydrogen halides except HF, sulfonic acids
    ///   and the hydronium ion.
    /// - `Moderate`: from 1 to 7. Carboxylic acids, phosphoric acid and
    ///   HF.
    /// - `Weak`: from 7 to 11. Phenols, thiols, β-diketones and ammonium
    ///   ions.
    ///
    /// Water and alcohols (pKa 14 and above) are not acids by this rule.
    pub fn of_acid(pka: Pka) -> Option<Strength> {
        match pka.value() {
            pka if pka < 1.0 => Some(Strength::Strong),
            pka if pka < 7.0 => Some(Strength::Moderate),
            pka if pka < 11.0 => Some(Strength::Weak),
            _ => None,
        }
    }

    /// Returns the strength of a nucleophile from the score of its site in
    /// [`reactive_sites`], or `None` if the score is below 0.4.
    ///
    /// - `Strong`: 0.7 or more. Thiolates, alkoxides, amines, the iodide
    ///   ion and carbanions.
    /// - `Moderate`: from 0.5 to 0.7. The bromide and chloride ions,
    ///   carboxylates.
    /// - `Weak`: from 0.4 to 0.5. Water, alcohols, ethers and the fluoride
    ///   ion.
    pub fn of_nucleophile(score: f64) -> Option<Strength> {
        match score {
            score if score >= 0.7 => Some(Strength::Strong),
            score if score >= 0.5 => Some(Strength::Moderate),
            score if score >= 0.4 => Some(Strength::Weak),
            _ => None,
        }
    }

    /// Returns the name of the strength, for example `moderate`.
    pub const fn name(self) -> &'static str {
        match self {
            Strength::Weak => "weak",
            Strength::Moderate => "moderate",
            Strength::Strong => "strong",
        }
    }
}

/// The strength of a hydride donor, by the groups that it reduces.
///
/// The order is from weak to strong.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum HydrideStrength {
    /// Reduces an iminium ion faster than a ketone, as in a reductive
    /// amination: sodium cyanoborohydride, sodium triacetoxyborohydride.
    Weak,
    /// Reduces an aldehyde and a ketone, but not an ester or an amide:
    /// sodium borohydride.
    Moderate,
    /// Reduces an ester, a carboxylic acid and an amide: lithium aluminium
    /// hydride, DIBAL.
    Strong,
}

impl HydrideStrength {
    /// Returns the name of the strength, for example `moderate`.
    pub const fn name(self) -> &'static str {
        match self {
            HydrideStrength::Weak => "weak",
            HydrideStrength::Moderate => "moderate",
            HydrideStrength::Strong => "strong",
        }
    }
}

/// The kind of an oxidant.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum OxidantKind {
    /// Oxidises a primary alcohol to an aldehyde and stops there: PCC,
    /// Dess–Martin periodinane.
    Mild,
    /// Oxidises a primary alcohol or an aldehyde to a carboxylic acid:
    /// chromic acid, dichromate, permanganate.
    Strong,
    /// Gives an epoxide from a C=C: a peroxy acid such as mCPBA.
    Epoxidation,
    /// Gives a 1,2-diol from a C=C with syn addition: osmium tetroxide,
    /// cold permanganate.
    Dihydroxylation,
    /// Cuts a C=C into two C=O: ozone.
    Ozonolysis,
}

impl OxidantKind {
    /// Returns the name of the kind, for example `epoxidation`.
    pub const fn name(self) -> &'static str {
        match self {
            OxidantKind::Mild => "mild",
            OxidantKind::Strong => "strong",
            OxidantKind::Epoxidation => "epoxidation",
            OxidantKind::Dihydroxylation => "dihydroxylation",
            OxidantKind::Ozonolysis => "ozonolysis",
        }
    }
}

/// The kind of a reductant that is not a hydride donor.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ReductantKind {
    /// Adds hydrogen to a π bond with a metal catalyst: hydrogen gas.
    Hydrogenation,
    /// Gives electrons from a metal in liquid ammonia: lithium, sodium,
    /// potassium.
    DissolvingMetal,
    /// Takes an oxygen atom, as in the work-up of an ozonide: dimethyl
    /// sulfide, triphenylphosphine.
    OxygenAcceptor,
}

impl ReductantKind {
    /// Returns the name of the kind, for example `dissolving metal`.
    pub const fn name(self) -> &'static str {
        match self {
            ReductantKind::Hydrogenation => "hydrogenation",
            ReductantKind::DissolvingMetal => "dissolving metal",
            ReductantKind::OxygenAcceptor => "oxygen acceptor",
        }
    }
}

/// The metal of a catalyst of a cross-coupling or a cycloaddition.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CatalystMetal {
    /// Palladium, for the Suzuki, Sonogashira and Buchwald–Hartwig
    /// couplings: Pd(PPh₃)₄, Pd(OAc)₂, Pd₂(dba)₃.
    Palladium,
    /// Copper, for the azide–alkyne cycloaddition: CuI, CuSO₄ with sodium
    /// ascorbate.
    Copper,
}

impl CatalystMetal {
    /// Returns the name of the metal, for example `palladium`.
    pub const fn name(self) -> &'static str {
        match self {
            CatalystMetal::Palladium => "palladium",
            CatalystMetal::Copper => "copper",
        }
    }

    /// Returns the element of the metal.
    pub const fn element(self) -> Element {
        match self {
            CatalystMetal::Palladium => Element::Palladium,
            CatalystMetal::Copper => Element::Copper,
        }
    }
}

/// The role of a reagent in a reaction. A reagent can have several roles.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ReagentRole {
    /// Removes a hydrogen ion. `bulky` is true if the basic atom is
    /// hindered, which favours the less substituted alkene in an
    /// elimination.
    Base { strength: Strength, bulky: bool },
    /// Gives an electron pair to an electrophile.
    Nucleophile {
        strength: Strength,
        hardness: Hardness,
    },
    /// Gives a hydrogen ion.
    BronstedAcid { strength: Strength },
    /// Accepts an electron pair into an empty orbital.
    LewisAcid,
    /// Gives a hydride ion.
    HydrideDonor(HydrideStrength),
    /// Takes electrons from the substrate.
    Oxidant(OxidantKind),
    /// Gives electrons to the substrate, but not as a hydride ion.
    Reductant(ReductantKind),
    /// Gives an electrophilic or a radical halogen atom: Br₂, NBS.
    HalogenSource,
    /// Gives radicals when it is heated or irradiated: AIBN, benzoyl
    /// peroxide. The reagent itself has no unpaired electrons.
    RadicalInitiator,
    /// Replaces the OH of an alcohol or of a carboxylic acid with a
    /// halogen: thionyl chloride, phosphorus tribromide.
    Deoxyhalogenation,
    /// Gives the hydroxide ion, which hydrolyses an ester. An alkoxide is a
    /// base and a nucleophile, but it does not hydrolyse an ester: it
    /// exchanges the alkoxy group of the ester.
    Hydroxide,
    /// Activates the OH of a carboxylic acid, so that an amine or an
    /// alcohol replaces it: a carbodiimide (DCC, EDC), a uronium or
    /// phosphonium salt (HATU, HBTU, PyBOP), or CDI.
    CouplingAgent,
    /// Takes two hydrogen atoms in a Mitsunobu reaction: an ester or an
    /// amide of azodicarboxylic acid (DEAD, DIAD, ADDP).
    Azodicarboxylate,
    /// Attacks two carbonyl groups and closes a ring with both of its
    /// nitrogens: hydrazine, its hydrate, its salts or a hydrazine with one
    /// alkyl group.
    Hydrazine,
    /// Cleaves the bond from the oxygen to the alkyl group of an alkyl aryl
    /// ether: a trihalide of boron, aluminium chloride or hydrogen bromide.
    EtherCleavage,
    /// Catalyses a cross-coupling or a cycloaddition with this metal.
    MetalCatalyst(CatalystMetal),
}

impl ReagentRole {
    /// Returns the name of the role without its details, for example
    /// `hydride donor`.
    pub const fn name(self) -> &'static str {
        match self {
            ReagentRole::Base { .. } => "base",
            ReagentRole::Nucleophile { .. } => "nucleophile",
            ReagentRole::BronstedAcid { .. } => "Brønsted acid",
            ReagentRole::LewisAcid => "Lewis acid",
            ReagentRole::HydrideDonor(_) => "hydride donor",
            ReagentRole::Oxidant(_) => "oxidant",
            ReagentRole::Reductant(_) => "reductant",
            ReagentRole::HalogenSource => "halogen source",
            ReagentRole::RadicalInitiator => "radical initiator",
            ReagentRole::Deoxyhalogenation => "deoxyhalogenation",
            ReagentRole::Hydroxide => "hydroxide",
            ReagentRole::CouplingAgent => "coupling agent",
            ReagentRole::Azodicarboxylate => "azodicarboxylate",
            ReagentRole::Hydrazine => "hydrazine",
            ReagentRole::EtherCleavage => "ether cleavage",
            ReagentRole::MetalCatalyst(_) => "metal catalyst",
        }
    }
}

/// A reagent of the table of named reagents. The name of the variant is the
/// usual form of the reagent. The counter-ion is ignored, so the variant
/// also stands for the same ion with another counter-ion.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum KnownReagent {
    SodiumBorohydride,
    SodiumCyanoborohydride,
    SodiumTriacetoxyborohydride,
    LithiumAluminiumHydride,
    /// Diisobutylaluminium hydride.
    Dibal,
    SodiumHydride,
    /// Lithium diisopropylamide.
    Lda,
    PotassiumTertButoxide,
    SodiumEthoxide,
    SodiumMethoxide,
    SodiumHydroxide,
    SodiumAmide,
    Butyllithium,
    MethylmagnesiumBromide,
    EthylmagnesiumBromide,
    PhenylmagnesiumBromide,
    /// 1,8-Diazabicyclo[5.4.0]undec-7-ene.
    Dbu,
    PotassiumCarbonate,
    SodiumBicarbonate,
    SodiumCyanide,
    SodiumAzide,
    SodiumIodide,
    SulfuricAcid,
    /// para-Toluenesulfonic acid.
    TosicAcid,
    TrifluoroaceticAcid,
    HydrogenChloride,
    HydrogenBromide,
    AluminiumChloride,
    IronTribromide,
    BoronTrifluoride,
    Borane,
    /// Pyridinium chlorochromate.
    Pcc,
    DessMartinPeriodinane,
    ChromiumTrioxide,
    PotassiumDichromate,
    PotassiumPermanganate,
    /// meta-Chloroperoxybenzoic acid.
    Mcpba,
    OsmiumTetroxide,
    Ozone,
    Bromine,
    Chlorine,
    Iodine,
    /// N-Bromosuccinimide.
    Nbs,
    /// N-Chlorosuccinimide.
    Ncs,
    /// Azobisisobutyronitrile.
    Aibn,
    BenzoylPeroxide,
    Hydrogen,
    Lithium,
    Sodium,
    Potassium,
    DimethylSulfide,
    Triphenylphosphine,
    ThionylChloride,
    PhosphorusTribromide,
    OxalylChloride,
    PhosphorusPentachloride,
}

impl KnownReagent {
    /// Returns the reagents of the table, in the order of the table.
    pub fn all() -> impl Iterator<Item = KnownReagent> {
        REAGENTS.iter().map(|&(known, _, _)| known)
    }

    /// Returns the SMILES of the reagent in the table, without its
    /// spectator ions.
    pub fn smiles(self) -> &'static str {
        REAGENTS
            .iter()
            .find(|&&(known, _, _)| known == self)
            .map(|&(_, input, _)| input)
            .expect("the table has a row for each reagent")
    }

    /// Returns the name of the reagent, for example `sodium borohydride`.
    pub const fn name(self) -> &'static str {
        match self {
            KnownReagent::SodiumBorohydride => "sodium borohydride",
            KnownReagent::SodiumCyanoborohydride => "sodium cyanoborohydride",
            KnownReagent::SodiumTriacetoxyborohydride => "sodium triacetoxyborohydride",
            KnownReagent::LithiumAluminiumHydride => "lithium aluminium hydride",
            KnownReagent::Dibal => "DIBAL",
            KnownReagent::SodiumHydride => "sodium hydride",
            KnownReagent::Lda => "LDA",
            KnownReagent::PotassiumTertButoxide => "potassium tert-butoxide",
            KnownReagent::SodiumEthoxide => "sodium ethoxide",
            KnownReagent::SodiumMethoxide => "sodium methoxide",
            KnownReagent::SodiumHydroxide => "sodium hydroxide",
            KnownReagent::SodiumAmide => "sodium amide",
            KnownReagent::Butyllithium => "butyllithium",
            KnownReagent::MethylmagnesiumBromide => "methylmagnesium bromide",
            KnownReagent::EthylmagnesiumBromide => "ethylmagnesium bromide",
            KnownReagent::PhenylmagnesiumBromide => "phenylmagnesium bromide",
            KnownReagent::Dbu => "DBU",
            KnownReagent::PotassiumCarbonate => "potassium carbonate",
            KnownReagent::SodiumBicarbonate => "sodium bicarbonate",
            KnownReagent::SodiumCyanide => "sodium cyanide",
            KnownReagent::SodiumAzide => "sodium azide",
            KnownReagent::SodiumIodide => "sodium iodide",
            KnownReagent::SulfuricAcid => "sulfuric acid",
            KnownReagent::TosicAcid => "tosic acid",
            KnownReagent::TrifluoroaceticAcid => "trifluoroacetic acid",
            KnownReagent::HydrogenChloride => "hydrogen chloride",
            KnownReagent::HydrogenBromide => "hydrogen bromide",
            KnownReagent::AluminiumChloride => "aluminium chloride",
            KnownReagent::IronTribromide => "iron(III) bromide",
            KnownReagent::BoronTrifluoride => "boron trifluoride",
            KnownReagent::Borane => "borane",
            KnownReagent::Pcc => "PCC",
            KnownReagent::DessMartinPeriodinane => "Dess–Martin periodinane",
            KnownReagent::ChromiumTrioxide => "chromium trioxide",
            KnownReagent::PotassiumDichromate => "potassium dichromate",
            KnownReagent::PotassiumPermanganate => "potassium permanganate",
            KnownReagent::Mcpba => "mCPBA",
            KnownReagent::OsmiumTetroxide => "osmium tetroxide",
            KnownReagent::Ozone => "ozone",
            KnownReagent::Bromine => "bromine",
            KnownReagent::Chlorine => "chlorine",
            KnownReagent::Iodine => "iodine",
            KnownReagent::Nbs => "NBS",
            KnownReagent::Ncs => "NCS",
            KnownReagent::Aibn => "AIBN",
            KnownReagent::BenzoylPeroxide => "benzoyl peroxide",
            KnownReagent::Hydrogen => "hydrogen",
            KnownReagent::Lithium => "lithium",
            KnownReagent::Sodium => "sodium",
            KnownReagent::Potassium => "potassium",
            KnownReagent::DimethylSulfide => "dimethyl sulfide",
            KnownReagent::Triphenylphosphine => "triphenylphosphine",
            KnownReagent::ThionylChloride => "thionyl chloride",
            KnownReagent::PhosphorusTribromide => "phosphorus tribromide",
            KnownReagent::OxalylChloride => "oxalyl chloride",
            KnownReagent::PhosphorusPentachloride => "phosphorus pentachloride",
        }
    }
}

/// The roles of a reagent, as [`reagent`] returns them.
#[derive(Debug, Clone, PartialEq)]
pub struct Reagent {
    known: Option<KnownReagent>,
    roles: Vec<ReagentRole>,
    spectators: Vec<AtomId>,
}

impl Reagent {
    /// Returns the reagent, if it is in the table of named reagents.
    pub fn known(&self) -> Option<KnownReagent> {
        self.known
    }

    /// Returns the roles of the reagent.
    pub fn roles(&self) -> &[ReagentRole] {
        &self.roles
    }

    /// Returns the atoms of the ions that take no part, in order of atom.
    pub fn spectators(&self) -> &[AtomId] {
        &self.spectators
    }
}

/// Returns the roles of the reagent `molecule`.
///
/// # Spectator ions
///
/// First, these rules read the ions of the reagent:
///
/// - A bond from a metal of group 1 or group 2 to nitrogen, oxygen,
///   sulfur or a halogen is ionic. The metal gets a positive charge and the
///   other atom a negative charge. `CCO[Na]` is therefore read as
///   `CC[O-].[Na+]`.
/// - A bond from such a metal to carbon is ionic, except for a bond from
///   lithium or magnesium. The carbon of butyllithium or of a Grignard
///   reagent keeps its bond, and is a carbanion equivalent.
/// - The hydrogens of such a metal are hydride ions: `[NaH]` is read as
///   `[Na+].[H-]`.
///
/// Then a monatomic cation of a group 1 or group 2 metal is a spectator ion,
/// and so is a quaternary ammonium ion with four carbon neighbours. In a
/// Grignard reagent, a reagent with a bond from magnesium to carbon, the
/// halide ion is also a spectator. Methylmagnesium chloride, bromide and
/// iodide are therefore one reagent.
///
/// If the rest of the reagent has exactly one cation of boron or
/// aluminium, each hydride ion becomes a hydrogen of that cation, and the
/// charge of the cation decreases by one for each. Patents write lithium
/// aluminium hydride as `[H-].[H-].[H-].[H-].[Li+].[Al+3]` and DIBAL as
/// `[H-].CC(C)C[Al+]CC(C)C`. These are read as `[AlH4-]` and
/// `CC(C)C[AlH]CC(C)C`.
///
/// # Roles
///
/// The reagent without its spectator ions is compared with each row of the
/// table of named reagents by [`Molecule::is_same_molecule`]. The
/// counter-ion is therefore ignored: lithium borohydride is
/// [`KnownReagent::SodiumBorohydride`]. The roles of a named reagent come
/// from the table.
///
/// A reagent that is not in the table gets its roles from [`acidity`] and
/// [`reactive_sites`], with the limits of [`Strength`]:
///
/// - a base from the pKa of the conjugate acid of its strongest base;
/// - a nucleophile from the score of its strongest nucleophile. A carbon
///   that becomes a nucleophile only after a base removes its hydrogen
///   ([`SiteKind::AlphaCarbon`]) does not count. If the strongest base is
///   a carbon bonded to lithium or magnesium, the nucleophile is strong and
///   soft, as for the named organolithium and Grignard reagents;
/// - a Brønsted acid from its lowest pKa.
///
/// A base is bulky if a neighbour of the basic atom is a carbon with three
/// other carbon neighbours, or if two neighbours are carbons with two or
/// more other carbon neighbours each.
///
/// These roles come from the structure, for a named reagent too:
///
/// - [`ReagentRole::Hydroxide`] if the reagent without its spectator ions
///   has a hydroxide ion. Lithium hydroxide monohydrate (`O.[Li+].[OH-]`)
///   and barium hydroxide are therefore hydroxide too;
/// - a coupling agent if the reagent without its spectator ions matches a
///   pattern of a coupling agent: a carbodiimide (`N=C=N`), the
///   uronium or phosphonium ester of an N-hydroxy azole (HATU, HBTU,
///   PyBOP), a carbonyl between two aromatic nitrogens (CDI), a
///   tetramethylguanidinium salt, T3P, a chloroformate, or HOBt and HOAt;
/// - a hydrogenation reductant ([`ReductantKind::Hydrogenation`]) if the
///   reagent without its spectator ions is palladium, platinum, nickel or
///   rhodium, as the metal or with oxygen only (Pd/C, PtO₂, Pd(OH)₂);
/// - an oxygen acceptor ([`ReductantKind::OxygenAcceptor`]) if the reagent
///   has a phosphorus with bonds to three carbons only (a phosphine);
/// - an azodicarboxylate if the reagent has the group `O=C–N=N–C=O` with an
///   oxygen or a nitrogen on each carbon (DEAD, DIAD, ADDP);
/// - a hydrazine if the reagent has an N–N bond with two hydrogens on one
///   nitrogen, and with one or more hydrogens and no group other than an
///   alkyl group on the other;
/// - a Lewis acid and an ether-cleavage reagent if the reagent is a
///   trichloride, a tribromide or a triiodide of boron;
/// - a metal catalyst for each atom of palladium or copper in the reagent.
///   The ligands and the oxidation state are not checked.
///
/// ```
/// use mm_react::{KnownReagent, ReagentRole, Strength, reagent};
///
/// let lialh4 = mm_parse::smiles::molecule("[Li+].[AlH4-]").unwrap();
/// let found = reagent(&lialh4);
/// assert_eq!(found.known(), Some(KnownReagent::LithiumAluminiumHydride));
/// assert_eq!(found.spectators().len(), 1);
///
/// // Triethylamine is not in the table.
/// let et3n = mm_parse::smiles::molecule("CCN(CC)CC").unwrap();
/// let found = reagent(&et3n);
/// assert_eq!(found.known(), None);
/// assert!(found.roles().contains(&ReagentRole::Base {
///     strength: Strength::Moderate,
///     bulky: false,
/// }));
/// ```
pub fn reagent(molecule: &CheckedMolecule) -> Reagent {
    let ions = ionised(molecule);
    let spectator = spectators(&ions);
    let mut b = MoleculeBuilder::new();
    b.append(&ions, |atom| (!spectator[atom.id()]).then_some(*atom));
    let rest = complexed(
        &b.build(Hydrogens::AsStated)
            .expect("a copy of whole components of a valid molecule is valid"),
    )
    .checked()
    .expect("the ions and their copies keep or set each hydrogen count");
    let known = KNOWN
        .iter()
        .find(|(_, row, _)| row.is_same_molecule(&rest))
        .map(|&(known, _, roles)| (known, roles));
    let roles = match known {
        Some((_, roles)) => roles.to_vec(),
        None => derived_roles(&rest),
    };
    let structural: Vec<ReagentRole> = coupling_agent(&rest)
        .into_iter()
        .chain(hydroxide(&rest))
        .chain(hydrogenation_catalyst(&rest))
        .chain(phosphine(&rest))
        .chain(azodicarboxylate(&rest))
        .chain(hydrazine(&rest))
        .chain(boron_trihalide(&rest))
        .chain(metal_catalysts(molecule))
        .filter(|role| !roles.contains(role))
        .collect();
    let roles = roles.into_iter().chain(structural).collect();
    Reagent {
        known: known.map(|(known, _)| known),
        roles,
        spectators: molecule
            .atoms()
            .map(|atom| atom.id())
            .filter(|&id| spectator[id])
            .collect(),
    }
}

/// The patterns of a coupling agent: a carbodiimide, the uronium or
/// phosphonium ester of an N-hydroxy azole, a carbonyl between two
/// aromatic nitrogens, a tetramethylguanidinium salt (HATU and HBTU in
/// their N-oxide form, as the patents often write them), a cyclic
/// phosphonic anhydride (T3P), a chloroformate, which activates the acid
/// as a mixed anhydride, and an N-hydroxy benzotriazole (HOBt, HOAt). HOBt
/// and HOAt are additives of a carbodiimide. A record that names one of
/// them and no carbodiimide leaves out the carbodiimide.
static COUPLING_AGENTS: LazyLock<Vec<Query>> = LazyLock::new(|| {
    [
        "N=C=N",
        "[#7]C(=[N+])O[#7]",
        "[P+]O[#7]",
        "O=C(n)n",
        "[NX3]C([NX3])=[N+]",
        "P1(=O)OP(=O)OP(=O)O1",
        "ClC(=O)O[#6]",
        "[OX2H1,OX1-]n1nnc2c1****2",
    ]
    .into_iter()
    .map(|pattern| smarts::parse(pattern).expect("each coupling-agent pattern is valid SMARTS"))
    .collect()
});

/// Returns [`ReagentRole::CouplingAgent`] if `molecule` matches a pattern
/// of a coupling agent.
fn coupling_agent(molecule: &CheckedMolecule) -> Option<ReagentRole> {
    let target = Target::new(molecule);
    COUPLING_AGENTS
        .iter()
        .any(|query| query.has_match(&target))
        .then_some(ReagentRole::CouplingAgent)
}

/// Returns [`ReagentRole::Hydroxide`] if `molecule` has a hydroxide ion:
/// an oxygen with the charge −1, one hydrogen and no neighbours.
fn hydroxide(molecule: &CheckedMolecule) -> Option<ReagentRole> {
    molecule
        .atoms()
        .any(|atom| {
            atom.is(Element::Oxygen)
                && atom.charge == -1
                && atom.degree() == 0
                && molecule.hydrogens(atom.id()) == 1
        })
        .then_some(ReagentRole::Hydroxide)
}

/// Returns [`ReagentRole::Reductant`] of the kind
/// [`ReductantKind::Hydrogenation`] if `molecule` is a heterogeneous
/// hydrogenation catalyst: palladium, platinum, nickel or rhodium as the
/// metal, or with oxygen only, as PtO₂ and Pd(OH)₂ are. A record of a
/// hydrogenation often names the catalyst and not the hydrogen gas, so the
/// catalyst stands for both. A complex of the metal with carbon, a halogen
/// or phosphorus, such as Pd(OAc)₂ or Pd(PPh₃)₄, is not a hydrogenation
/// catalyst.
fn hydrogenation_catalyst(molecule: &CheckedMolecule) -> Option<ReagentRole> {
    let metal = |atom: &AtomRef<'_>| {
        matches!(
            atom.element(),
            Some(Element::Palladium | Element::Platinum | Element::Nickel | Element::Rhodium)
        )
    };
    let allowed = |atom: &AtomRef<'_>| {
        metal(atom) || matches!(atom.element(), Some(Element::Oxygen | Element::Hydrogen))
    };
    (molecule.atoms().any(|atom| metal(&atom)) && molecule.atoms().all(|atom| allowed(&atom)))
        .then_some(ReagentRole::Reductant(ReductantKind::Hydrogenation))
}

/// The pattern of a phosphine: a phosphorus with bonds to three carbons.
const PHOSPHINE: &str = "[PX3]([#6])([#6])[#6]";

/// Returns [`ReagentRole::Reductant`] of the kind
/// [`ReductantKind::OxygenAcceptor`] if `molecule` has a phosphine.
fn phosphine(molecule: &CheckedMolecule) -> Option<ReagentRole> {
    static QUERY: LazyLock<Query> =
        LazyLock::new(|| smarts::parse(PHOSPHINE).expect("the pattern is valid SMARTS"));
    QUERY
        .has_match(&Target::new(molecule))
        .then_some(ReagentRole::Reductant(ReductantKind::OxygenAcceptor))
}

/// Returns [`ReagentRole::Azodicarboxylate`] if `molecule` has the N=N of an
/// ester or an amide of azodicarboxylic acid.
fn azodicarboxylate(molecule: &CheckedMolecule) -> Option<ReagentRole> {
    static QUERY: LazyLock<Query> = LazyLock::new(|| {
        smarts::parse("O=C([O,N])N=NC(=O)[O,N]").expect("the pattern is valid SMARTS")
    });
    QUERY
        .has_match(&Target::new(molecule))
        .then_some(ReagentRole::Azodicarboxylate)
}

/// Returns [`ReagentRole::Hydrazine`] if `molecule` has a hydrazine with no
/// acyl group and no aryl group.
fn hydrazine(molecule: &CheckedMolecule) -> Option<ReagentRole> {
    static QUERY: LazyLock<Query> = LazyLock::new(|| {
        smarts::parse("[$([NX3;H2]),$([NX4+;H3])]-[$([NX3;H2]),$([NX4+;H3]),$([NX3;H1][CX4])]")
            .expect("the pattern is valid SMARTS")
    });
    QUERY
        .has_match(&Target::new(molecule))
        .then_some(ReagentRole::Hydrazine)
}

/// Returns the roles of a trichloride, a tribromide or a triiodide of
/// boron, or no role for another molecule.
fn boron_trihalide(molecule: &CheckedMolecule) -> impl Iterator<Item = ReagentRole> + use<> {
    static QUERY: LazyLock<Query> = LazyLock::new(|| {
        smarts::parse("[BX3]([Cl,Br,I])([Cl,Br,I])[Cl,Br,I]").expect("the pattern is valid SMARTS")
    });
    QUERY
        .has_match(&Target::new(molecule))
        .then_some([ReagentRole::LewisAcid, ReagentRole::EtherCleavage])
        .into_iter()
        .flatten()
}

/// The patterns of a ligand of a palladium(0) complex for a
/// cross-coupling: a phosphine, its phosphonium salt, and
/// dibenzylideneacetone (dba).
static PALLADIUM_LIGANDS: LazyLock<Vec<Query>> = LazyLock::new(|| {
    [
        PHOSPHINE,
        "[PX4+;H1]([#6])([#6])[#6]",
        "O=C(C=Cc1ccccc1)C=Cc1ccccc1",
    ]
    .into_iter()
    .map(|pattern| smarts::parse(pattern).expect("each ligand pattern is valid SMARTS"))
    .collect()
});

/// Returns `true` if `molecule` is a ligand of a palladium(0) complex for a
/// cross-coupling: a phosphine or dba. A record often writes such a
/// complex, for example Pd₂(dba)₃, as palladium atoms and separate
/// ligands. In a flask with such a ligand, a palladium atom is the
/// complex, and not a hydrogenation catalyst.
///
/// ```
/// use mm_react::is_palladium_ligand;
///
/// let read = |input: &str| mm_parse::smiles::molecule(input).unwrap();
/// assert!(is_palladium_ligand(&read("P(c1ccccc1)(c1ccccc1)c1ccccc1")));
/// assert!(is_palladium_ligand(&read("O=C(/C=C/c1ccccc1)/C=C/c1ccccc1")));
/// assert!(!is_palladium_ligand(&read("[Pd]")));
/// ```
pub fn is_palladium_ligand(molecule: &CheckedMolecule) -> bool {
    let target = Target::new(molecule);
    PALLADIUM_LIGANDS
        .iter()
        .any(|query| query.has_match(&target))
}

/// Returns a [`ReagentRole::MetalCatalyst`] for each metal of
/// [`CatalystMetal`] that `molecule` has.
fn metal_catalysts(molecule: &CheckedMolecule) -> impl Iterator<Item = ReagentRole> + '_ {
    [CatalystMetal::Palladium, CatalystMetal::Copper]
        .into_iter()
        .filter(|metal| molecule.atoms().any(|atom| atom.is(metal.element())))
        .map(ReagentRole::MetalCatalyst)
}

/// The rows of the table of named reagents, with each SMILES read.
static KNOWN: LazyLock<Vec<(KnownReagent, Molecule, &'static [ReagentRole])>> =
    LazyLock::new(|| {
        REAGENTS
            .iter()
            .map(|&(known, input, roles)| {
                let molecule = smiles::parse(input)
                    .unwrap_or_else(|error| panic!("the SMILES of {known:?} is not valid: {error}"))
                    .into_molecule();
                (known, molecule, roles)
            })
            .collect()
    });

/// Returns `true` for a metal of group 1 or group 2.
fn is_ionic_metal(atom: AtomRef<'_>) -> bool {
    atom.element()
        .is_some_and(|element| element.is_metal() && matches!(element.group().number(), 1 | 2))
}

/// Returns `true` if the bond from `metal` to `other` is ionic.
fn is_ionic(metal: AtomRef<'_>, other: AtomRef<'_>) -> bool {
    is_ionic_metal(metal)
        && match other.element() {
            Some(
                Element::Nitrogen
                | Element::Oxygen
                | Element::Sulfur
                | Element::Fluorine
                | Element::Chlorine
                | Element::Bromine
                | Element::Iodine,
            ) => true,
            Some(Element::Carbon) => {
                !matches!(metal.element(), Some(Element::Lithium | Element::Magnesium))
            }
            _ => false,
        }
}

fn is_ionic_bond(bond: BondRef<'_>) -> bool {
    let (a, b) = bond.ends();
    is_ionic(a, b) || is_ionic(b, a)
}

/// Returns `molecule` with each ionic bond to a metal removed and with the
/// hydrogens of a metal as hydride ions. The atoms of `molecule` keep their
/// ids. The hydride ions are added after them.
fn ionised(molecule: &Molecule) -> Molecule {
    // The change of the charge of each atom: one for each ionic bond, and
    // one for each hydrogen of a metal.
    let change = |atom: AtomRef<'_>| -> i8 {
        let bonds = atom
            .bonds()
            .filter(|(bond, _)| is_ionic_bond(*bond))
            .count();
        let count = i8::try_from(bonds).expect("an atom has fewer than 128 bonds");
        if is_ionic_metal(atom) {
            count + hydrides(atom)
        } else {
            -count
        }
    };
    let mut b = MoleculeBuilder::new();
    b.append_with(
        molecule,
        |atom| {
            Some(Atom {
                charge: atom.charge + change(atom),
                hydrogens: if is_ionic_metal(atom) {
                    Some(0)
                } else {
                    atom.hydrogens
                },
                ..*atom
            })
        },
        |bond| {
            if is_ionic_bond(bond) {
                BondEdit::Remove
            } else {
                BondEdit::Keep
            }
        },
    );
    let count: i8 = molecule.atoms().map(hydrides).sum();
    (0..count).for_each(|_| {
        b.add_atom(Atom {
            kind: Element::Hydrogen.into(),
            charge: -1,
            isotope: None,
            hydrogens: Some(0),
        });
    });
    b.build(Hydrogens::AsStated)
        .expect("removing bonds and adding single atoms keeps a molecule valid")
}

/// Returns `molecule` with each hydride ion moved onto its cation of boron
/// or aluminium, if it has exactly one such cation. Otherwise returns a
/// copy of `molecule`.
fn complexed(molecule: &Molecule) -> Molecule {
    let is_hydride =
        |atom: AtomRef<'_>| atom.is(Element::Hydrogen) && atom.charge == -1 && atom.degree() == 0;
    let cations: Vec<AtomId> = molecule
        .atoms()
        .filter(|atom| {
            matches!(atom.element(), Some(Element::Boron | Element::Aluminium)) && atom.charge > 0
        })
        .map(|atom| atom.id())
        .collect();
    let count = molecule.atoms().filter(|&atom| is_hydride(atom)).count();
    let ([cation], 1..) = (cations.as_slice(), count) else {
        return molecule.clone();
    };
    let count = u8::try_from(count).expect("a reagent has fewer than 256 hydride ions");
    let mut b = MoleculeBuilder::new();
    b.append(molecule, |atom| {
        if is_hydride(atom) {
            None
        } else if atom.id() == *cation {
            Some(Atom {
                charge: atom.charge - i8::try_from(count).expect("fewer than 128 hydride ions"),
                hydrogens: Some(atom.hydrogens.unwrap_or(0) + count),
                ..*atom
            })
        } else {
            Some(*atom)
        }
    });
    b.build(Hydrogens::AsStated)
        .expect("removing single atoms and adding hydrogens to a cation keeps a molecule valid")
}

/// Returns the number of hydride ions that the implicit hydrogens of `atom`
/// give.
fn hydrides(atom: AtomRef<'_>) -> i8 {
    if is_ionic_metal(atom) {
        i8::try_from(atom.hydrogens.unwrap_or(0)).expect("an atom has fewer than 128 hydrogens")
    } else {
        0
    }
}

/// Returns, for each atom of `ions`, whether it is in a spectator ion.
fn spectators(ions: &Molecule) -> AtomMap<bool> {
    let mut spectator = AtomMap::new(ions, false);
    let grignard = ions.atoms().any(|atom| {
        atom.is(Element::Magnesium) && atom.neighbours().any(|to| to.is(Element::Carbon))
    });
    components(ions)
        .into_iter()
        .filter(|atoms| {
            let charge: i32 = atoms
                .iter()
                .map(|&id| i32::from(ions.atom(id).charge))
                .sum();
            let quaternary = |id: AtomId| {
                let atom = ions.atom(id);
                atom.is(Element::Nitrogen)
                    && atom.charge == 1
                    && atom.degree() == 4
                    && atom.neighbours().all(|to| to.is(Element::Carbon))
            };
            match atoms.as_slice() {
                [only] if charge < 0 => grignard && is_halogen(ions.atom(*only)),
                [only] => is_ionic_metal(ions.atom(*only)) && charge > 0,
                _ => charge == 1 && atoms.iter().any(|&id| quaternary(id)),
            }
        })
        .flatten()
        .for_each(|id| spectator[id] = true);
    spectator
}

/// Returns `true` for a fluorine, chlorine, bromine or iodine atom.
fn is_halogen(atom: AtomRef<'_>) -> bool {
    matches!(
        atom.element(),
        Some(Element::Fluorine | Element::Chlorine | Element::Bromine | Element::Iodine)
    )
}

/// Returns the roles of a reagent that is not in the table.
fn derived_roles(molecule: &CheckedMolecule) -> Vec<ReagentRole> {
    let reactant = Reactant::new(molecule);
    let found = acidity(&reactant);
    let base = found.strongest_base().and_then(|base| {
        Strength::of_base(base.conjugate_acid()).map(|strength| ReagentRole::Base {
            strength,
            bulky: is_bulky(molecule.atom(base.atom())),
        })
    });
    // `reactive_sites` does not score an atom bonded to a metal. The carbon
    // of an organolithium or a Grignard reagent gets the nucleophile role of
    // the named reagents of this kind.
    let organometallic = found
        .strongest_base()
        .filter(|base| {
            base.class() == BaseClass::Carbanion
                && molecule
                    .atom(base.atom())
                    .neighbours()
                    .any(|to| matches!(to.element(), Some(Element::Lithium | Element::Magnesium)))
        })
        .map(|_| ReagentRole::Nucleophile {
            strength: Strength::Strong,
            hardness: Hardness::Soft,
        });
    let sites = reactive_sites(&reactant);
    let from_sites = sites
        .of(Role::Nucleophile)
        .iter()
        .filter(|site| site.kind != SiteKind::AlphaCarbon)
        .reduce(|best, site| if site.score > best.score { site } else { best })
        .and_then(|site| {
            Strength::of_nucleophile(site.score).map(|strength| ReagentRole::Nucleophile {
                strength,
                hardness: site.hardness,
            })
        });
    let nucleophile = organometallic.or(from_sites);
    let acid = found
        .strongest_acid()
        .and_then(|acid| Strength::of_acid(acid.pka()))
        .map(|strength| ReagentRole::BronstedAcid { strength });
    [base, nucleophile, acid].into_iter().flatten().collect()
}

/// Returns `true` if the basic atom `atom` is hindered by its neighbours.
fn is_bulky(atom: AtomRef<'_>) -> bool {
    // The number of carbon neighbours of each carbon neighbour of `atom`,
    // other than `atom`.
    let branches: Vec<usize> = atom
        .heavy_neighbours()
        .filter(|to| to.is(Element::Carbon))
        .map(|carbon| {
            carbon
                .heavy_neighbours()
                .filter(|to| *to != atom && to.is(Element::Carbon))
                .count()
        })
        .collect();
    branches.iter().any(|&n| n >= 3) || branches.iter().filter(|&&n| n >= 2).count() >= 2
}
