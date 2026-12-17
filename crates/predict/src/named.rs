//! The table of named reactions: [`NAMED_REACTIONS`]. Each has a forward
//! and a retrosynthetic transform, its reagents and its conditions.

use mm_react::{HydrideStrength, ReductantKind, Strength};
use mm_rxn::Transform;

use crate::rule::{Need, Requirements, Rule, Sites};

/// A reagent of a [`NamedReaction`]: its name, and its SMILES if it can be
/// drawn.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Reagent {
    /// The name, for example `HATU`.
    pub name: &'static str,
    /// The SMILES, or `None` for a reagent that is a large complex or a
    /// material, such as Pd(PPh3)4 or Pd/C. Such a reagent is always
    /// written as its name.
    pub smiles: Option<&'static str>,
}

impl Reagent {
    /// Returns a reagent with a SMILES.
    const fn drawn(name: &'static str, smiles: &'static str) -> Reagent {
        Reagent {
            name,
            smiles: Some(smiles),
        }
    }

    /// Returns a reagent that is always written as its name.
    const fn named(name: &'static str) -> Reagent {
        Reagent { name, smiles: None }
    }
}

/// A common reaction: a forward transform for prediction, a
/// retrosynthetic transform for routes, the usual reagents and the
/// conditions.
///
/// The two transforms are written separately. The reverse of a
/// retrosynthetic transform is too general for prediction: the reverse of
/// the amide disconnection has the reactant template `[N:3]`, which
/// matches every nitrogen.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NamedReaction {
    /// The name, for example `amide coupling`.
    pub name: &'static str,
    /// The reaction SMARTS in the forward direction: the reactant
    /// templates, then the product templates.
    pub forward: &'static str,
    /// The reaction SMARTS in the retrosynthetic direction: the product
    /// template, then the reactant templates. Each template is limited to
    /// the bonds that the reaction usually makes. For example, an amide
    /// disconnection does not break a ring bond. `None` for a reaction
    /// that the route search does not use.
    pub retro: Option<&'static str>,
    /// The reagent roles that the forward rule needs.
    pub needs: &'static [Need],
    /// The template atoms of `forward` that the score uses.
    pub sites: Sites,
    /// The usual reagents, written above the arrow.
    pub reagents: &'static [Reagent],
    /// The usual solvent and temperature, written below the arrow.
    pub conditions: &'static str,
}

impl NamedReaction {
    /// Returns the named reaction of [`NAMED_REACTIONS`] with the name
    /// `name`, or `None` if no named reaction has that name.
    ///
    /// ```
    /// use mm_predict::NamedReaction;
    ///
    /// assert!(NamedReaction::by_name("amide coupling").is_some());
    /// assert!(NamedReaction::by_name("alchemy").is_none());
    /// ```
    pub fn by_name(name: &str) -> Option<&'static NamedReaction> {
        NAMED_REACTIONS.iter().find(|named| named.name == name)
    }

    /// Returns the forward rule.
    pub fn rule(&self) -> Rule {
        let forward =
            Transform::parse(self.forward).expect("each forward template is valid reaction SMARTS");
        let requires = Requirements {
            reagents: self.needs.to_vec(),
        };
        Rule::new(self.name, forward, requires, self.sites)
            .expect("the sites of each named reaction are classes of its templates")
    }

    /// Returns the retrosynthetic transform, or `None` if the reaction has
    /// none.
    pub fn retro_transform(&self) -> Option<Transform> {
        self.retro.map(|retro| {
            Transform::parse(retro).expect("each retrosynthetic template is valid reaction SMARTS")
        })
    }
}

/// A nitrogen with one or two hydrogens that can form a new bond: not
/// aromatic, not charged, and not bonded to the carbon or sulfur of a
/// C=O, C=S, C=N, S=O or P=O. The nitrogen of an amide, a sulfonamide or a
/// pyrrole is excluded.
macro_rules! amine {
    ($class:literal) => {
        concat!(
            "[NX3;H1,H2;+0;!a;!$(N[#6,#16,#15]=[#8,#16,#7]):",
            $class,
            "]"
        )
    };
}

/// The common reactions. [`RuleSet::standard`](crate::RuleSet::standard)
/// has the forward rule of each. The first 13 are the reactions of the
/// route search. The others are textbook reactions with no
/// retrosynthetic transform.
pub const NAMED_REACTIONS: &[NamedReaction] = &[
    NamedReaction {
        name: "amide coupling",
        forward: concat!("[CX3:1](=[O:2])[OX2H1].", amine!(3), ">>[C:1](=[O:2])[N:3]"),
        retro: Some("[#6:4][C:1](=[O:2])!@[N;H0,H1;!$(N(C=O)C=O):3]>>[#6:4][C:1](=[O:2])O.[N:3]"),
        needs: &[],
        sites: Sites::Nucleophile { nucleophile: 3 },
        reagents: &[
            Reagent::drawn("HATU", "CN(C)C(=[N+](C)C)On1nnc2cccnc21.F[P-](F)(F)(F)(F)F"),
            Reagent::drawn("DIPEA", "CCN(C(C)C)C(C)C"),
        ],
        conditions: "DMF, rt",
    },
    NamedReaction {
        name: "Steglich esterification",
        forward: "[CX3:1](=[O:2])[OX2H1].[OX2H1;$(O[#6;!$(C=[O,S,N])]):3]>>[C:1](=[O:2])[O:3]",
        retro: Some("[#6:4][C:1](=[O:2])!@[O:3][#6;!$(C=O):5]>>[#6:4][C:1](=[O:2])O.[O:3][#6:5]"),
        needs: &[],
        sites: Sites::Nucleophile { nucleophile: 3 },
        reagents: &[
            Reagent::drawn("EDC", "CCN=C=NCCCN(C)C"),
            Reagent::drawn("DMAP", "CN(C)c1ccncc1"),
        ],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "sulfonamide formation",
        forward: concat!(
            "[#6:5][S:1](=[O:2])(=[O:3])Cl.",
            amine!(4),
            ">>[#6:5][S:1](=[O:2])(=[O:3])[N:4]"
        ),
        retro: Some(
            "[#6:5][S:1](=[O:2])(=[O:3])!@[N;H0,H1:4]>>[#6:5][S:1](=[O:2])(=[O:3])Cl.[N:4]",
        ),
        needs: &[],
        sites: Sites::Nucleophile { nucleophile: 4 },
        reagents: &[Reagent::drawn("Et3N", "CCN(CC)CC")],
        conditions: "CH2Cl2, 0 °C",
    },
    NamedReaction {
        name: "Suzuki coupling",
        forward: "[c:1]B(O)O.[c:2][Br,I]>>[c:1]-[c:2]",
        retro: Some("[c:1]!@[c:2]>>[c:1]B(O)O.[c:2]Br"),
        needs: &[],
        sites: Sites::CrossCoupling { carbon: 2 },
        reagents: &[
            Reagent::named("Pd(PPh3)4"),
            Reagent::drawn("K2CO3", "[K+].[K+].[O-]C([O-])=O"),
        ],
        conditions: "dioxane/H2O, 90 °C",
    },
    NamedReaction {
        name: "Sonogashira coupling",
        forward: "[c:1][I,Br].[CH:2]#[C:3]>>[c:1]-[C:2]#[C:3]",
        retro: Some("[c:1]!@[C:2]#[C:3]>>[c:1]I.[CH:2]#[C:3]"),
        needs: &[],
        sites: Sites::CrossCoupling { carbon: 1 },
        reagents: &[
            Reagent::named("Pd(PPh3)2Cl2"),
            Reagent::drawn("CuI", "[Cu+].[I-]"),
            Reagent::drawn("Et3N", "CCN(CC)CC"),
        ],
        conditions: "THF, rt",
    },
    NamedReaction {
        name: "Buchwald–Hartwig amination",
        forward: concat!("[c:1][Br,I].", amine!(2), ">>[c:1]-[N:2]"),
        retro: Some("[c:1]!@[N;!H2;!$(N[#6,#16]=[#7,#8,#16]);!$(N=*);!$([N+]):2]>>[c:1]Br.[N:2]"),
        needs: &[Need::Base(Strength::Moderate)],
        sites: Sites::CrossCoupling { carbon: 1 },
        reagents: &[
            Reagent::named("Pd2(dba)3"),
            Reagent::drawn(
                "XPhos",
                "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
            ),
            Reagent::drawn("NaOtBu", "CC(C)(C)[O-].[Na+]"),
        ],
        conditions: "toluene, 100 °C",
    },
    NamedReaction {
        name: "reductive amination",
        forward: concat!(
            amine!(1),
            ".[CX3;!$(C[!#6;!#1]):2](=O)[#6:3]>>[N:1][C:2][#6:3]"
        ),
        retro: Some(
            "[N;!$(N[#6,#16]=[#7,#8,#16]);!$(N=*);!$([N+]):1]!@[CX4;H1,H2:2][#6:3]>>[N:1].[C:2](=O)[#6:3]",
        ),
        needs: &[Need::HydrideDonor(HydrideStrength::Weak)],
        sites: Sites::Nucleophile { nucleophile: 1 },
        reagents: &[Reagent::drawn(
            "NaBH(OAc)3",
            "CC(=O)O[BH-](OC(C)=O)OC(C)=O.[Na+]",
        )],
        conditions: "DCE, rt",
    },
    NamedReaction {
        name: "Williamson ether synthesis",
        forward: "[c:1][OX2H1:2].[CH2;!$(C=*):3][Br,I]>>[c:1][O:2][C:3]",
        retro: Some("[c:1][O:2]!@[CH2;!$(C=*):3]>>[c:1][O:2].[C:3]Br"),
        needs: &[Need::Base(Strength::Moderate)],
        sites: Sites::Nucleophile { nucleophile: 2 },
        reagents: &[Reagent::drawn("K2CO3", "[K+].[K+].[O-]C([O-])=O")],
        conditions: "DMF, 60 °C",
    },
    NamedReaction {
        name: "CuAAC click reaction",
        forward: "[#6:6][N:1]=[N+:5]=[N-:4].[CH:2]#[C:3][#6:7]\
                  >>[#6:6][N+0:1]1[CH:2]=[C:3]([#6:7])[N+0:4]=[N+0:5]1",
        retro: Some(
            "[#6:6][n:1]1[cH:2][c:3]([#6:7])[n:4][n:5]1>>[#6:6][N:1]=[N+:5]=[N-:4].[CH:2]#[C:3][#6:7]",
        ),
        needs: &[],
        sites: Sites::Unscored,
        reagents: &[
            Reagent::drawn("CuSO4", "[Cu+2].[O-]S([O-])(=O)=O"),
            Reagent::drawn(
                "sodium ascorbate",
                "OC[C@H](O)[C@H]1OC(=O)C(O)=C1[O-].[Na+]",
            ),
        ],
        conditions: "tBuOH/H2O, rt",
    },
    NamedReaction {
        name: "ester hydrolysis",
        forward: "[#6:4][C:1](=[O:2])[O:3][CH3]>>[#6:4][C:1](=[O:2])[O:3]",
        retro: Some("[#6:4][C:1](=[O:2])[OH:3]>>[#6:4][C:1](=[O:2])[O:3]C"),
        needs: &[
            Need::Base(Strength::Strong),
            Need::Nucleophile(Strength::Strong),
        ],
        sites: Sites::Unscored,
        reagents: &[Reagent::drawn("LiOH", "[Li+].[OH-]")],
        conditions: "THF/H2O, rt",
    },
    NamedReaction {
        name: "Boc deprotection",
        forward: "[N;!a:1]C(=O)OC([CH3])([CH3])[CH3]>>[N:1]",
        retro: Some(
            "[N;H1,H2;!$(N[#6,#16]=[#7,#8,#16]);!$(Na);!$(N=*);!$([N+]):1]>>[N:1]C(=O)OC(C)(C)C",
        ),
        needs: &[Need::BronstedAcid(Strength::Strong)],
        sites: Sites::Unscored,
        reagents: &[Reagent::drawn("TFA", "OC(=O)C(F)(F)F")],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "carbonyl reduction",
        forward: "[#6:3][CX3;!$(C[!#6;!#1]):1]=[O:2]>>[#6:3][C:1][O:2]",
        retro: Some("[#6:3][CX4;H1,H2;!$(C[!#6;!#1;!$([OH])]):1][OH:2]>>[#6:3][C:1]=[O:2]"),
        needs: &[Need::HydrideDonor(HydrideStrength::Moderate)],
        sites: Sites::Reduction { carbon: 1 },
        reagents: &[Reagent::drawn("NaBH4", "[BH4-].[Na+]")],
        conditions: "MeOH, 0 °C",
    },
    NamedReaction {
        name: "nitro reduction",
        forward: "[c:1][N+:2](=O)[O-]>>[c:1][N+0:2]",
        retro: Some("[c:1][NH2:2]>>[c:1][N+:2](=O)[O-]"),
        needs: &[Need::Reductant(ReductantKind::Hydrogenation)],
        sites: Sites::Unscored,
        reagents: &[Reagent::drawn("H2", "[H][H]"), Reagent::named("Pd/C")],
        conditions: "EtOH, rt",
    },
    NamedReaction {
        name: "ester reduction",
        forward: "[#6:3][C:1](=[O:2])!@[O:4][#6:5]>>[#6:3][C:1][O:2].[O:4][#6:5]",
        retro: None,
        needs: &[Need::HydrideDonor(HydrideStrength::Strong)],
        sites: Sites::Reduction { carbon: 1 },
        reagents: &[Reagent::drawn("LiAlH4", "[Li+].[AlH4-]")],
        conditions: "THF, 0 °C",
    },
    NamedReaction {
        name: "amide reduction",
        forward: "[#6:3][C:1](=O)[NX3:2]>>[#6:3][C:1][N:2]",
        retro: None,
        needs: &[Need::HydrideDonor(HydrideStrength::Strong)],
        sites: Sites::Reduction { carbon: 1 },
        reagents: &[Reagent::drawn("LiAlH4", "[Li+].[AlH4-]")],
        conditions: "THF, reflux",
    },
    NamedReaction {
        name: "carboxylic acid reduction",
        forward: "[#6:3][C:1](=[O:2])[OX2H1]>>[#6:3][C:1][O:2]",
        retro: None,
        needs: &[Need::HydrideDonor(HydrideStrength::Strong)],
        sites: Sites::Reduction { carbon: 1 },
        reagents: &[Reagent::drawn("LiAlH4", "[Li+].[AlH4-]")],
        conditions: "THF, reflux",
    },
    NamedReaction {
        name: "addition of HBr",
        forward: "[C:1]=[C:2].[BrH1:3]>>[C:1]-[C:2]-[Br:3]",
        retro: None,
        needs: &[],
        sites: Sites::Addition { carbon: 1 },
        reagents: &[],
        conditions: "CH2Cl2, 0 °C",
    },
    NamedReaction {
        name: "hydroboration–oxidation",
        forward: "[C:1]=[C:2].[BH3]>>[C:1]-[C:2]-[OH]",
        retro: None,
        needs: &[],
        sites: Sites::Addition { carbon: 2 },
        reagents: &[
            Reagent::drawn("H2O2", "OO"),
            Reagent::drawn("NaOH", "[Na+].[OH-]"),
        ],
        conditions: "THF, then H2O2/NaOH",
    },
    NamedReaction {
        name: "aromatic bromination",
        forward: "[cH:1].[Br:2][Br]>>[c:1]-[Br:2]",
        retro: None,
        needs: &[],
        sites: Sites::AromaticSubstitution { carbon: 1 },
        reagents: &[Reagent::drawn("FeBr3", "Br[Fe](Br)Br")],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "aromatic nitration",
        forward: "[cH:1].[OX2H1][N+:2](=[O:3])[O-:4]>>[c:1]-[N+:2](=[O:3])[O-:4]",
        retro: None,
        needs: &[Need::BronstedAcid(Strength::Strong)],
        sites: Sites::AromaticSubstitution { carbon: 1 },
        reagents: &[Reagent::drawn("H2SO4", "OS(=O)(=O)O")],
        conditions: "0 °C",
    },
    NamedReaction {
        name: "SN2 substitution",
        forward: "[CX4:1][Cl,Br,I:3].[O-,S-,N-,C-:2]>>[C:1]-[+0:2].[-:3]",
        retro: None,
        needs: &[],
        sites: Sites::Substitution {
            nucleophile: 2,
            carbon: 1,
        },
        reagents: &[],
        conditions: "DMF, rt",
    },
    NamedReaction {
        name: "E2 elimination",
        forward: "[CX4;!H0:3][CX4:1][Cl,Br,I:4].[O-,N-;!$(*~[#6,#7,#15,#16]=O):2]\
                  >>[C:3]=[C:1].[+0:2].[-:4]",
        retro: None,
        needs: &[],
        sites: Sites::Elimination {
            base: 2,
            carbon: 1,
            beta: 3,
        },
        reagents: &[],
        conditions: "EtOH, reflux",
    },
];
