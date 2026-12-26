//! The named reagents that [`reagent`](crate::reagent) recognises, with
//! the roles of each.
//!
//! Each row is a SMILES of the reagent without its spectator ions, and the
//! roles of the reagent in the reactions of introductory organic
//! chemistry. The roles are the usual textbook roles, not values from a
//! measurement.

use crate::reactivity::Hardness::{self, Borderline, Hard, Soft};
use crate::reagent::KnownReagent::{self, *};
use crate::reagent::ReagentRole::{self, *};
use crate::reagent::Strength::{Moderate, Strong, Weak};
use crate::reagent::{HydrideStrength, OxidantKind, ReductantKind, Strength};

const fn base(strength: Strength, bulky: bool) -> ReagentRole {
    Base { strength, bulky }
}

const fn nucleophile(strength: Strength, hardness: Hardness) -> ReagentRole {
    Nucleophile { strength, hardness }
}

const fn acid(strength: Strength) -> ReagentRole {
    BronstedAcid { strength }
}

pub(crate) const REAGENTS: &[(KnownReagent, &str, &[ReagentRole])] = &[
    // Hydride donors.
    (
        SodiumBorohydride,
        "[BH4-]",
        &[HydrideDonor(HydrideStrength::Moderate)],
    ),
    (
        SodiumCyanoborohydride,
        "[BH3-]C#N",
        &[HydrideDonor(HydrideStrength::Weak)],
    ),
    (
        SodiumTriacetoxyborohydride,
        "CC(=O)O[BH-](OC(C)=O)OC(C)=O",
        &[HydrideDonor(HydrideStrength::Weak)],
    ),
    (
        LithiumAluminiumHydride,
        "[AlH4-]",
        &[HydrideDonor(HydrideStrength::Strong), base(Strong, false)],
    ),
    (
        Dibal,
        "CC(C)C[AlH]CC(C)C",
        &[HydrideDonor(HydrideStrength::Strong), LewisAcid],
    ),
    // Bases.
    (SodiumHydride, "[H-]", &[base(Strong, false)]),
    (Lda, "CC(C)[N-]C(C)C", &[base(Strong, true)]),
    (PotassiumTertButoxide, "CC(C)(C)[O-]", &[base(Strong, true)]),
    (
        SodiumEthoxide,
        "CC[O-]",
        &[base(Strong, false), nucleophile(Strong, Hard)],
    ),
    (
        SodiumMethoxide,
        "C[O-]",
        &[base(Strong, false), nucleophile(Strong, Hard)],
    ),
    (
        SodiumHydroxide,
        "[OH-]",
        &[base(Strong, false), nucleophile(Strong, Hard)],
    ),
    (
        SodiumAmide,
        "[NH2-]",
        &[base(Strong, false), nucleophile(Strong, Hard)],
    ),
    (
        Butyllithium,
        "CCCC[Li]",
        &[base(Strong, false), nucleophile(Strong, Soft)],
    ),
    // Grignard reagents. The halide ion is a spectator, so the row has
    // only the cation.
    (
        MethylmagnesiumBromide,
        "C[Mg+]",
        &[base(Strong, false), nucleophile(Strong, Soft)],
    ),
    (
        EthylmagnesiumBromide,
        "CC[Mg+]",
        &[base(Strong, false), nucleophile(Strong, Soft)],
    ),
    (
        PhenylmagnesiumBromide,
        "[Mg+]c1ccccc1",
        &[base(Strong, false), nucleophile(Strong, Soft)],
    ),
    (Dbu, "C1CCC2=NCCCN2CC1", &[base(Strong, false)]),
    (
        PotassiumCarbonate,
        "[O-]C([O-])=O",
        &[base(Moderate, false)],
    ),
    (SodiumBicarbonate, "OC([O-])=O", &[base(Weak, false)]),
    // Nucleophiles.
    (
        SodiumCyanide,
        "[C-]#N",
        &[nucleophile(Strong, Soft), base(Moderate, false)],
    ),
    (
        SodiumAzide,
        "[N-]=[N+]=[N-]",
        &[nucleophile(Strong, Borderline)],
    ),
    (SodiumIodide, "[I-]", &[nucleophile(Strong, Soft)]),
    // Brønsted acids.
    (SulfuricAcid, "OS(=O)(=O)O", &[acid(Strong)]),
    (TosicAcid, "Cc1ccc(cc1)S(=O)(=O)O", &[acid(Strong)]),
    (TrifluoroaceticAcid, "OC(=O)C(F)(F)F", &[acid(Strong)]),
    (HydrogenChloride, "Cl", &[acid(Strong)]),
    (HydrogenBromide, "Br", &[acid(Strong), EtherCleavage]),
    // Lewis acids.
    (
        AluminiumChloride,
        "Cl[Al](Cl)Cl",
        &[LewisAcid, EtherCleavage],
    ),
    (IronTribromide, "Br[Fe](Br)Br", &[LewisAcid]),
    (BoronTrifluoride, "FB(F)F", &[LewisAcid]),
    // Borane is also a hydride donor. It reduces a carboxylic acid and an
    // amide fast, and an ester slowly.
    (
        Borane,
        "B",
        &[LewisAcid, HydrideDonor(HydrideStrength::Strong)],
    ),
    // Oxidants.
    (
        Pcc,
        "[O-][Cr](=O)(=O)Cl.c1cc[nH+]cc1",
        &[Oxidant(OxidantKind::Mild)],
    ),
    (
        DessMartinPeriodinane,
        "CC(=O)OI1(OC(C)=O)(OC(C)=O)OC(=O)c2ccccc21",
        &[Oxidant(OxidantKind::Mild)],
    ),
    (
        ChromiumTrioxide,
        "O=[Cr](=O)=O",
        &[Oxidant(OxidantKind::Strong)],
    ),
    (
        PotassiumDichromate,
        "[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]",
        &[Oxidant(OxidantKind::Strong)],
    ),
    (
        PotassiumPermanganate,
        "[O-][Mn](=O)(=O)=O",
        &[
            Oxidant(OxidantKind::Strong),
            Oxidant(OxidantKind::Dihydroxylation),
        ],
    ),
    (
        Mcpba,
        "OOC(=O)c1cccc(Cl)c1",
        &[Oxidant(OxidantKind::Epoxidation), acid(Weak)],
    ),
    (
        OsmiumTetroxide,
        "O=[Os](=O)(=O)=O",
        &[Oxidant(OxidantKind::Dihydroxylation)],
    ),
    (Ozone, "[O-][O+]=O", &[Oxidant(OxidantKind::Ozonolysis)]),
    // Halogen sources.
    (Bromine, "BrBr", &[HalogenSource]),
    (Chlorine, "ClCl", &[HalogenSource]),
    (Iodine, "II", &[HalogenSource]),
    (Nbs, "BrN1C(=O)CCC1=O", &[HalogenSource]),
    (Ncs, "ClN1C(=O)CCC1=O", &[HalogenSource]),
    // Reagents that replace an OH with a halogen.
    (ThionylChloride, "O=S(Cl)Cl", &[Deoxyhalogenation]),
    (PhosphorusTribromide, "BrP(Br)Br", &[Deoxyhalogenation]),
    (OxalylChloride, "O=C(Cl)C(=O)Cl", &[Deoxyhalogenation]),
    (
        PhosphorusPentachloride,
        "ClP(Cl)(Cl)(Cl)Cl",
        &[Deoxyhalogenation],
    ),
    // Radical initiators.
    (Aibn, "CC(C)(C#N)N=NC(C)(C)C#N", &[RadicalInitiator]),
    (
        BenzoylPeroxide,
        "O=C(OOC(=O)c1ccccc1)c1ccccc1",
        &[RadicalInitiator],
    ),
    // Reductants that are not hydride donors.
    (
        Hydrogen,
        "[H][H]",
        &[Reductant(ReductantKind::Hydrogenation)],
    ),
    (
        Lithium,
        "[Li]",
        &[Reductant(ReductantKind::DissolvingMetal)],
    ),
    (Sodium, "[Na]", &[Reductant(ReductantKind::DissolvingMetal)]),
    (
        Potassium,
        "[K]",
        &[Reductant(ReductantKind::DissolvingMetal)],
    ),
    (
        DimethylSulfide,
        "CSC",
        &[
            Reductant(ReductantKind::OxygenAcceptor),
            nucleophile(Moderate, Soft),
        ],
    ),
    (
        Triphenylphosphine,
        "P(c1ccccc1)(c1ccccc1)c1ccccc1",
        &[
            Reductant(ReductantKind::OxygenAcceptor),
            nucleophile(Strong, Soft),
        ],
    ),
];
