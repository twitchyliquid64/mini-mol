//! The table of reactions: [`NAMED_REACTIONS`]. Each has a forward
//! transform, the reagents and conditions that it needs, and its usual
//! reagents and conditions. The reactions of synthesis also have a
//! retrosynthetic transform.

use mm_react::{CatalystMetal, HydrideStrength, OxidantKind, ReductantKind, Strength};
use mm_rxn::{CentreChange, Transform};

use crate::rule::{Condition, Need, RateModel, Requirements, Template};

/// A reagent of a [`NamedReaction`]: its name, its SMILES if it has one,
/// and how a reaction scheme writes it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Reagent {
    /// The name, for example `HATU`.
    pub name: &'static str,
    /// The SMILES, or `None` for a material such as Pd/C. A flask of the
    /// usual reagents has each reagent with a SMILES.
    pub smiles: Option<&'static str>,
    /// How a reaction scheme writes the reagent.
    pub written: Written,
}

/// How a reaction scheme writes a [`Reagent`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Written {
    /// As its structure, if the scheme draws structures, and else as its
    /// name.
    AsStructure,
    /// Always as its name, for example a large complex such as Pd(PPh3)4
    /// or a material such as Pd/C.
    AsName,
}

impl Reagent {
    /// Returns a reagent with a SMILES that a scheme can draw.
    const fn drawn(name: &'static str, smiles: &'static str) -> Reagent {
        Reagent {
            name,
            smiles: Some(smiles),
            written: Written::AsStructure,
        }
    }

    /// Returns a complex with a SMILES that a scheme writes as its name.
    const fn complex(name: &'static str, smiles: &'static str) -> Reagent {
        Reagent {
            name,
            smiles: Some(smiles),
            written: Written::AsName,
        }
    }

    /// Returns a material with no SMILES, always written as its name.
    const fn material(name: &'static str) -> Reagent {
        Reagent {
            name,
            smiles: None,
            written: Written::AsName,
        }
    }

    /// Returns the SMILES to draw, or `None` if a scheme writes the reagent
    /// as its name.
    pub fn drawing(&self) -> Option<&'static str> {
        match self.written {
            Written::AsStructure => self.smiles,
            Written::AsName => None,
        }
    }
}

/// Triphenylphosphine, a ligand of the palladium complexes.
macro_rules! pph3 {
    () => {
        "P(c1ccccc1)(c1ccccc1)c1ccccc1"
    };
}

/// Dibenzylideneacetone, a ligand of Pd₂(dba)₃.
macro_rules! dba {
    () => {
        "O=C(/C=C/c1ccccc1)/C=C/c1ccccc1"
    };
}

/// A common reaction: a forward transform for prediction, a
/// retrosynthetic transform for routes, the usual reagents and the
/// conditions.
///
/// The two transforms are written separately. The reverse of a
/// retrosynthetic transform is too general for prediction: the reverse of
/// the amide disconnection has the reactant template `[N:3]`, which
/// matches every nitrogen.
#[derive(Debug, Clone, Copy, PartialEq)]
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
    /// The conditions of the flask that the forward rule needs.
    pub needs_conditions: &'static [Condition],
    /// The rate model of the forward rule: the terms of its score.
    pub rate: RateModel,
    /// The rate of the forward rule on its reference sites: the log₁₀ of
    /// the rate constant at 25 °C, relative to 10⁻³ L/(mol·s). The value 0
    /// is the rate constant of a typical SN2 reaction of an amine with a
    /// primary alkyl bromide. A rule with no value in the table also has 0.
    /// Each value that is not 0 has its source beside it in the table. The
    /// values are orders of magnitude from the literature. They are not
    /// fitted.
    pub reference_rate: f64,
    /// The log₁₀ of the equilibrium constant of the reaction, for amounts
    /// in moles in one litre, or `None` for a reaction that goes to
    /// completion. [`course`](crate::course) stops a reaction with a
    /// constant at its equilibrium.
    pub log_k: Option<f64>,
    /// The changes of chirality that the forward templates do not state:
    /// the class of an atom and its change. An SN2 substitution inverts its
    /// carbon, and a substitution through a carbocation removes the
    /// chirality of its carbon.
    pub centres: &'static [(u32, CentreChange)],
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
    pub fn rule(&self) -> Template {
        let forward = self.centres.iter().fold(
            Transform::parse(self.forward).expect("each forward template is valid reaction SMARTS"),
            |forward, &(class, change)| {
                forward.with_centre_change(class, change).expect(
                    "each class of a centre change is a mapped atom of the forward template",
                )
            },
        );
        let requires = Requirements {
            reagents: self.needs.to_vec(),
            conditions: self.needs_conditions.to_vec(),
        };
        let rule = Template::new(self.name, forward, requires, self.rate)
            .expect("the classes of the rate model of each named reaction are in its templates")
            .with_reference_rate(self.reference_rate);
        self.log_k
            .map_or(rule.clone(), |log_k| rule.with_equilibrium(log_k))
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

/// A carboxylic acid: the carbon of the C=O has the class 1, the oxygen of
/// the C=O the class 2 and the oxygen of the OH the class 8. The third neighbour of the carbon is a carbon or a
/// hydrogen, so carbonic acid, hydrogen carbonate and a carbamic acid are
/// not matched.
macro_rules! acid {
    () => {
        "[CX3;!$(C(=O)(O)[!#6]):1](=[O:2])[OX2H1:8]"
    };
}

/// An alcohol, a phenol or water that can be a nucleophile: an oxygen with
/// one or two hydrogens that is not bonded to the carbon of a C=O, C=S or
/// C=N.
macro_rules! hydroxy {
    ($class:literal) => {
        concat!("[OX2;H1,H2;$([OH2]),$(O[#6;!$(C=[O,S,N])]):", $class, "]")
    };
}

/// A leaving group on a saturated carbon: a chlorine, a bromine, an iodine
/// or the oxygen of a sulfonate ester, such as a tosylate or a mesylate.
macro_rules! leaving {
    ($class:literal) => {
        concat!("[Cl,Br,I,$([OX2]S(=O)(=O)[#6]):", $class, "]")
    };
}

/// An anion that can be the nucleophile of an SN2 substitution: an anion of
/// oxygen, sulfur, nitrogen or carbon, or a chloride, bromide or iodide
/// ion.
macro_rules! anion {
    ($class:literal) => {
        concat!("[O-,S-,N-,C-,Cl-,Br-,I-:", $class, "]")
    };
}

/// The recursive SMARTS of an aromatic carbon in a ring with a strong
/// donor: an OH, an O⁻, an alkoxy group or an amino group that is not an
/// amide, or a carbon of a five-membered ring with one nitrogen that has
/// three bonds, one oxygen or one sulfur, as in pyrrole, furan, thiophene
/// and indole. Such a ring reacts with bromine with no Lewis acid. The carbon
/// can be ortho, meta or para to the donor. The score of the outcome
/// orders the positions.
macro_rules! activated {
    () => {
        concat!(
            "$(c1:a(-",
            donor!(),
            "):a:a:a:a1),$(c1:a:a(-",
            donor!(),
            "):a:a:a1),$(c1:a:a:a(-",
            donor!(),
            "):a:a1),$(c1[nX3,o,s]ccc1),$(c1c[nX3,o,s]cc1)"
        )
    };
}

/// A strong donor on an aromatic ring: see [`activated!`].
macro_rules! donor {
    () => {
        "[$([OX2H1]),$([OX1-]),$([OX2][CX4]),$([NX3;!a;!$(N[#6,#16]=[#7,#8,#16])])]"
    };
}

/// The common reactions. [`RuleSet::standard`](crate::RuleSet::standard)
/// has the forward rule of each. The reactions with a retrosynthetic
/// transform are the reactions of the route search. The others are
/// textbook reactions with no retrosynthetic transform.
///
/// If two rules give the same products with the same score, the outcome
/// of the earlier rule is kept. So the Fischer esterification comes before
/// the Steglich esterification, and the aromatic bromination with a Lewis
/// acid comes before the bromination of an activated ring with no
/// catalyst.
///
/// A rule needs the reagents that the reaction cannot run without: a
/// coupling agent for an amide coupling or a Steglich esterification, a
/// palladium catalyst and a base for a cross-coupling, a copper catalyst
/// for the click reaction, and a Lewis acid for the bromination of a ring
/// that is not activated.
pub const NAMED_REACTIONS: &[NamedReaction] = &[
    NamedReaction {
        name: "amide coupling",
        forward: concat!(acid!(), ".", amine!(3), ">>[C:1](=[O:2])[N:3].[O:8]"),
        retro: Some("[#6:4][C:1](=[O:2])!@[N;H0,H1;!$(N(C=O)C=O):3]>>[#6:4][C:1](=[O:2])O.[N:3]"),
        needs: &[Need::CouplingAgent],
        needs_conditions: &[],
        rate: RateModel::Nucleophile { nucleophile: 3 },
        // The aminolysis of an active ester of HOBt or HOAt: 1 to 100 L/(mol·s).
        reference_rate: 4.0,
        log_k: None,
        centres: &[],
        reagents: &[
            Reagent::drawn("HATU", "CN(C)C(=[N+](C)C)On1nnc2cccnc21.F[P-](F)(F)(F)(F)F"),
            Reagent::drawn("DIPEA", "CCN(C(C)C)C(C)C"),
        ],
        conditions: "DMF, rt",
    },
    NamedReaction {
        name: "Fischer esterification",
        forward: concat!(
            acid!(),
            ".[OX2H1;$(O[#6;!$(C=[O,S,N])]):3]>>[C:1](=[O:2])[O:3].[O:8]"
        ),
        retro: None,
        needs: &[Need::BronstedAcid(Strength::Strong)],
        needs_conditions: &[],
        rate: RateModel::Nucleophile { nucleophile: 3 },
        reference_rate: 0.0,
        // K is about 4 for acetic acid and ethanol.
        log_k: Some(0.602),
        centres: &[],
        reagents: &[Reagent::drawn("H2SO4", "OS(=O)(=O)O")],
        conditions: "reflux",
    },
    NamedReaction {
        name: "Steglich esterification",
        forward: concat!(
            acid!(),
            ".[OX2H1;$(O[#6;!$(C=[O,S,N])]):3]>>[C:1](=[O:2])[O:3].[O:8]"
        ),
        retro: Some("[#6:4][C:1](=[O:2])!@[O:3][#6;!$(C=O):5]>>[#6:4][C:1](=[O:2])O.[O:3][#6:5]"),
        needs: &[Need::CouplingAgent],
        needs_conditions: &[],
        rate: RateModel::Nucleophile { nucleophile: 3 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[
            Reagent::drawn("EDC", "CCN=C=NCCCN(C)C"),
            Reagent::drawn("DMAP", "CN(C)c1ccncc1"),
        ],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "sulfonamide formation",
        forward: concat!(
            "[#6:5][S:1](=[O:2])(=[O:3])[Cl:6].",
            amine!(4),
            ">>[#6:5][S:1](=[O:2])(=[O:3])[N:4].[Cl:6]"
        ),
        retro: Some(
            "[#6:5][S:1](=[O:2])(=[O:3])!@[N;H0,H1:4]>>[#6:5][S:1](=[O:2])(=[O:3])Cl.[N:4]",
        ),
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Nucleophile { nucleophile: 4 },
        // A sulfonyl chloride and an alkylamine: about 1 L/(mol·s).
        reference_rate: 3.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("Et3N", "CCN(CC)CC")],
        conditions: "CH2Cl2, 0 °C",
    },
    NamedReaction {
        name: "Suzuki coupling",
        forward: "[c:1][B:3]([O:4])[O:5].[c:2][Br,I:6]>>[c:1]-[c:2].[*:6][B:3]([O:4])[O:5]",
        retro: Some("[c:1]!@[c:2]>>[c:1]B(O)O.[c:2]Br"),
        needs: &[
            Need::MetalCatalyst(CatalystMetal::Palladium),
            Need::Base(Strength::Weak),
        ],
        needs_conditions: &[],
        rate: RateModel::CrossCoupling { carbon: 2 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[
            Reagent::complex(
                "Pd(PPh3)4",
                concat!("[Pd].", pph3!(), ".", pph3!(), ".", pph3!(), ".", pph3!()),
            ),
            Reagent::drawn("K2CO3", "[K+].[K+].[O-]C([O-])=O"),
        ],
        conditions: "dioxane/H2O, 90 °C",
    },
    NamedReaction {
        name: "Sonogashira coupling",
        forward: "[c:1][I,Br:4].[CH:2]#[C:3]>>[c:1]-[C:2]#[C:3].[*:4]",
        retro: Some("[c:1]!@[C:2]#[C:3]>>[c:1]I.[CH:2]#[C:3]"),
        needs: &[
            Need::MetalCatalyst(CatalystMetal::Palladium),
            Need::Base(Strength::Weak),
        ],
        needs_conditions: &[],
        rate: RateModel::CrossCoupling { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[
            Reagent::complex("Pd(PPh3)2Cl2", concat!("Cl[Pd]Cl.", pph3!(), ".", pph3!())),
            Reagent::drawn("CuI", "[Cu+].[I-]"),
            Reagent::drawn("Et3N", "CCN(CC)CC"),
        ],
        conditions: "THF, rt",
    },
    NamedReaction {
        name: "Buchwald–Hartwig amination",
        forward: concat!("[c:1][Br,I:3].", amine!(2), ">>[c:1]-[N:2].[*:3]"),
        retro: Some("[c:1]!@[N;!H2;!$(N[#6,#16]=[#7,#8,#16]);!$(N=*);!$([N+]):2]>>[c:1]Br.[N:2]"),
        needs: &[
            Need::MetalCatalyst(CatalystMetal::Palladium),
            Need::Base(Strength::Moderate),
        ],
        needs_conditions: &[],
        rate: RateModel::CrossCoupling { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[
            Reagent::complex(
                "Pd2(dba)3",
                concat!("[Pd].[Pd].", dba!(), ".", dba!(), ".", dba!()),
            ),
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
            ".[CX3;!$(C[!#6;!#1]):2](=[O:4])[#6:3]>>[N:1][C:2][#6:3].[O:4]"
        ),
        retro: Some(
            "[N;!$(N[#6,#16]=[#7,#8,#16]);!$(N=*);!$([N+]):1]!@[CX4;H1,H2:2][#6:3]>>[N:1].[C:2](=O)[#6:3]",
        ),
        needs: &[Need::HydrideDonor(HydrideStrength::Weak)],
        needs_conditions: &[],
        rate: RateModel::Nucleophile { nucleophile: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn(
            "NaBH(OAc)3",
            "CC(=O)O[BH-](OC(C)=O)OC(C)=O.[Na+]",
        )],
        conditions: "DCE, rt",
    },
    NamedReaction {
        name: "Williamson ether synthesis",
        forward: "[c:1][OX2H1:2].[CH2;!$(C=*):3][Br,I:4]>>[c:1][O:2][C:3].[*:4]",
        retro: Some("[c:1][O:2]!@[CH2;!$(C=*):3]>>[c:1][O:2].[C:3]Br"),
        needs: &[Need::Base(Strength::Moderate)],
        needs_conditions: &[],
        rate: RateModel::Nucleophile { nucleophile: 2 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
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
        needs: &[Need::MetalCatalyst(CatalystMetal::Copper)],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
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
        forward: "[#6:4][C:1](=[O:2])[O:3][CH3,$([CH2][CH3]):5]>>[#6:4][C:1](=[O:2])O.[O:3][C:5]",
        retro: Some("[#6:4][C:1](=[O:2])[OH:3]>>[#6:4][C:1](=[O:2])[O:3]C"),
        needs: &[
            Need::Base(Strength::Strong),
            Need::Nucleophile(Strength::Strong),
        ],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        // Methyl acetate and hydroxide in water at 25 °C: 0.15 L/(mol·s), which
        // is the value +2. The value here is 0, because the rules that
        // compete with this rule in a flask with a base (the cross-couplings
        // and the reductions by a hydride) have no value. With +2, the
        // hydrolysis is first in three rows of the USPTO sample in which the
        // patent has the other reaction.
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("LiOH", "[Li+].[OH-]")],
        conditions: "THF/H2O, rt",
    },
    NamedReaction {
        name: "Boc deprotection",
        forward: "[N;!a:1][C:2](=[O:3])[O:4][C:5]([CH3:6])([CH3:7])[CH3:8]>>[N:1].[O:3]=[C:2]=[O:4].[C:5](=[C:6])([C:7])[C:8]",
        retro: Some(
            "[N;H1,H2;!$(N[#6,#16]=[#7,#8,#16]);!$(Na);!$(N=*);!$([N+]):1]>>[N:1]C(=O)OC(C)(C)C",
        ),
        needs: &[Need::BronstedAcid(Strength::Strong)],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("TFA", "OC(=O)C(F)(F)F")],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "carbonyl reduction",
        forward: "[#6:3][CX3;!$(C[!#6;!#1]):1]=[O:2]>>[#6:3][C:1][O:2]",
        retro: Some("[#6:3][CX4;H1,H2;!$(C[!#6;!#1;!$([OH])]):1][OH:2]>>[#6:3][C:1]=[O:2]"),
        needs: &[Need::HydrideDonor(HydrideStrength::Moderate)],
        needs_conditions: &[],
        rate: RateModel::Reduction { carbon: 1 },
        // Acetone and NaBH4 in 2-propanol at 25 °C: 1.5 × 10⁻³ L/(mol·s) (Brown,
        // Wheeler and Ichikawa, Tetrahedron 1957, 1, 214). This is the zero
        // of the scale.
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("NaBH4", "[BH4-].[Na+]")],
        conditions: "MeOH, 0 °C",
    },
    NamedReaction {
        name: "nitro reduction",
        forward: "[c:1][N+:2](=[O:3])[O-:4]>>[c:1][N+0:2].[O:3].[O+0:4]",
        retro: Some("[c:1][NH2:2]>>[c:1][N+:2](=O)[O-]"),
        needs: &[Need::Reductant(ReductantKind::Hydrogenation)],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("H2", "[H][H]"), Reagent::material("Pd/C")],
        conditions: "EtOH, rt",
    },
    NamedReaction {
        name: "ester reduction",
        forward: "[#6:3][C:1](=[O:2])!@[O:4][#6:5]>>[#6:3][C:1][O:2].[O:4][#6:5]",
        retro: None,
        needs: &[Need::HydrideDonor(HydrideStrength::Strong)],
        needs_conditions: &[],
        rate: RateModel::Reduction { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("LiAlH4", "[Li+].[AlH4-]")],
        conditions: "THF, 0 °C",
    },
    NamedReaction {
        name: "amide reduction",
        forward: "[#6:3][C:1](=[O:4])[NX3:2]>>[#6:3][C:1][N:2].[O:4]",
        retro: None,
        needs: &[Need::HydrideDonor(HydrideStrength::Strong)],
        needs_conditions: &[],
        rate: RateModel::Reduction { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("LiAlH4", "[Li+].[AlH4-]")],
        conditions: "THF, reflux",
    },
    NamedReaction {
        name: "carboxylic acid reduction",
        forward: "[#6:3][C:1](=[O:2])[OX2H1:4]>>[#6:3][C:1][O:2].[O:4]",
        retro: None,
        needs: &[Need::HydrideDonor(HydrideStrength::Strong)],
        needs_conditions: &[],
        rate: RateModel::Reduction { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("LiAlH4", "[Li+].[AlH4-]")],
        conditions: "THF, reflux",
    },
    NamedReaction {
        name: "addition of HBr",
        forward: "[C:1]=[C:2].[BrH1:3]>>[C:1]-[C:2]-[Br:3]",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Addition { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "CH2Cl2, 0 °C",
    },
    NamedReaction {
        name: "hydroboration–oxidation",
        forward: "[C:1]=[C:2].[BH3:3]>>[C:1]-[C:2]-[OH].[B:3](O)(O)O",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Addition { carbon: 2 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[
            Reagent::drawn("H2O2", "OO"),
            Reagent::drawn("NaOH", "[Na+].[OH-]"),
        ],
        conditions: "THF, then H2O2/NaOH",
    },
    NamedReaction {
        name: "aromatic bromination",
        forward: "[cH:1].[Br:2][Br:3]>>[c:1]-[Br:2].[Br:3]",
        retro: None,
        needs: &[Need::LewisAcid],
        needs_conditions: &[],
        rate: RateModel::AromaticSubstitution { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("FeBr3", "Br[Fe](Br)Br")],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "aromatic bromination of an activated ring",
        forward: concat!(
            "[cH;",
            activated!(),
            ":1].[Br:2][Br:3]>>[c:1]-[Br:2].[Br:3]"
        ),
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::AromaticSubstitution { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "H2O or CH2Cl2, rt",
    },
    NamedReaction {
        name: "aromatic nitration",
        forward: "[cH:1].[OX2H1:5][N+:2](=[O:3])[O-:4]>>[c:1]-[N+:2](=[O:3])[O-:4].[O:5]",
        retro: None,
        needs: &[Need::BronstedAcid(Strength::Strong)],
        needs_conditions: &[],
        rate: RateModel::AromaticSubstitution { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("H2SO4", "OS(=O)(=O)O")],
        conditions: "0 °C",
    },
    NamedReaction {
        name: "SN2 substitution",
        forward: concat!(
            "[CX4:1]",
            leaving!(3),
            ".",
            anion!(2),
            ">>[C:1]-[+0:2].[-:3]"
        ),
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Substitution {
            nucleophile: 2,
            carbon: 1,
        },
        reference_rate: 0.0,
        log_k: None,
        centres: &[(1, CentreChange::Inverted)],
        reagents: &[],
        conditions: "DMF, rt",
    },
    NamedReaction {
        name: "E2 elimination",
        forward: concat!(
            "[CX4;!H0:3][CX4:1]",
            leaving!(4),
            ".[O-,N-;!$(*~[#6,#7,#15,#16]=O):2]>>[C:3]=[C:1].[+0:2].[-:4]"
        ),
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Elimination {
            base: 2,
            carbon: 1,
            beta: 3,
        },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "EtOH, reflux",
    },
    NamedReaction {
        name: "addition of HCl",
        forward: "[C:1]=[C:2].[ClH1:3]>>[C:1]-[C:2]-[Cl:3]",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Addition { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "CH2Cl2, 0 °C",
    },
    NamedReaction {
        name: "halogen addition",
        forward: "[C:1]=[C:2].[Cl,Br,I:3]-[Cl,Br,I:4]>>[*:3]-[C:1]-[C:2]-[*:4]",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        // Propene and bromine in methanol at 25 °C: about 10³ L/(mol·s)
        // (Dubois and Mouvier, Bull. Soc. Chim. Fr. 1968, 1426).
        reference_rate: 6.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "alkene hydrogenation",
        forward: "[C:1]=[C:2]>>[C:1]-[C:2]",
        retro: None,
        needs: &[Need::Reductant(ReductantKind::Hydrogenation)],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("H2", "[H][H]"), Reagent::material("Pd/C")],
        conditions: "EtOH, rt",
    },
    NamedReaction {
        name: "alkene hydration",
        forward: "[C:1]=[C:2].[OH2:3]>>[C:1]-[C:2]-[O:3]",
        retro: None,
        needs: &[Need::BronstedAcid(Strength::Strong)],
        needs_conditions: &[],
        rate: RateModel::Addition { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("H2SO4", "OS(=O)(=O)O")],
        conditions: "H2O, heat",
    },
    NamedReaction {
        name: "dihydroxylation",
        forward: "[C:1]=[C:2]>>[OH]-[C:1]-[C:2]-[OH]",
        retro: None,
        needs: &[Need::Oxidant(OxidantKind::Dihydroxylation)],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("KMnO4", "[K+].[O-][Mn](=O)(=O)=O")],
        conditions: "cold, dilute, basic",
    },
    NamedReaction {
        name: "epoxidation",
        forward: "[C:1]=[C:2]>>[C:1]1-[C:2]-O-1",
        retro: None,
        needs: &[Need::Oxidant(OxidantKind::Epoxidation)],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("mCPBA", "OOC(=O)c1cccc(Cl)c1")],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "radical halogenation",
        forward: "[CX4;!H0:1].[Cl,Br:2]-[Cl,Br:3]>>[C:1]-[*:2].[*:3]",
        retro: None,
        needs: &[],
        needs_conditions: &[Condition::Light],
        rate: RateModel::RadicalSubstitution {
            carbon: 1,
            halogen: 2,
        },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "hν",
    },
    NamedReaction {
        name: "oxidation to an aldehyde",
        forward: "[#6:3][CH2:1][OX2H1:2]>>[#6:3][C:1]=[O:2]",
        retro: None,
        needs: &[Need::Oxidant(OxidantKind::Mild)],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("PCC", "[O-][Cr](=O)(=O)Cl.c1cc[nH+]cc1")],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "oxidation to a carboxylic acid",
        forward: "[#6:3][CH2:1][OX2H1:2]>>[#6:3][C:1](=[O:2])-O",
        retro: None,
        needs: &[Need::Oxidant(OxidantKind::Strong)],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[
            Reagent::drawn("K2Cr2O7", "[K+].[K+].[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]"),
            Reagent::drawn("H2SO4", "OS(=O)(=O)O"),
        ],
        conditions: "H2O, reflux",
    },
    NamedReaction {
        name: "oxidation to a ketone",
        forward: "[#6:3][CH1:1]([#6:4])[OX2H1:2]>>[#6:3][C:1]([#6:4])=[O:2]",
        retro: None,
        needs: &[Need::AlcoholOxidant],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[
            Reagent::drawn("K2Cr2O7", "[K+].[K+].[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]"),
            Reagent::drawn("H2SO4", "OS(=O)(=O)O"),
        ],
        conditions: "H2O, heat",
    },
    NamedReaction {
        name: "aldehyde oxidation",
        forward: "[#6:3][CH1:1]=[O:2]>>[#6:3][C:1](=[O:2])-O",
        retro: None,
        needs: &[Need::Oxidant(OxidantKind::Strong)],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[
            Reagent::drawn("K2Cr2O7", "[K+].[K+].[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]"),
            Reagent::drawn("H2SO4", "OS(=O)(=O)O"),
        ],
        conditions: "H2O, reflux",
    },
    NamedReaction {
        name: "alcohol dehydration",
        forward: "[CX4;!H0:3][CX4:1][OX2H1:4]>>[C:3]=[C:1].[O:4]",
        retro: None,
        needs: &[Need::BronstedAcid(Strength::Strong)],
        needs_conditions: &[Condition::Heat],
        rate: RateModel::Dehydration { carbon: 1, beta: 3 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("H2SO4", "OS(=O)(=O)O")],
        conditions: "170 °C",
    },
    NamedReaction {
        name: "alkyl halide from an alcohol and HX",
        forward: "[CX4:1][OX2H1:3].[Cl,Br,I;H1:2]>>[C:1]-[*:2].[O:3]",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[(1, CentreChange::Removed)],
        reagents: &[],
        conditions: "heat",
    },
    NamedReaction {
        name: "alkyl halide from an alcohol and SOCl2 or PX",
        forward: "[CX4:1][OX2H1:3].[Cl,Br:2][$([SX3](=O)Cl),PX3,PX5:4]>>[C:1]-[*:2].[O:3][*:4]",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[(1, CentreChange::Inverted)],
        reagents: &[],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "amine alkylation",
        forward: concat!(
            "[CX4;!$(C([Cl,Br,I])[Cl,Br,I]):1]",
            leaving!(3),
            ".[NX3;!H0;+0;!a;!$(N[#6,#16,#15]=[#8,#16,#7]):2]>>[C:1]-[N:2].[*:3]"
        ),
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Substitution {
            nucleophile: 2,
            carbon: 1,
        },
        reference_rate: 0.0,
        log_k: None,
        centres: &[(1, CentreChange::Inverted)],
        reagents: &[],
        conditions: "EtOH, heat",
    },
    NamedReaction {
        name: "N-acylation",
        forward: "[CX3:1](=[O:2])[Cl,$([OX2]([CX3]=O)[CX3]=O):4]\
                  .[NX3;H1,H2,H3;+0;!a;!$(N[#6,#16,#15]=[#8,#16,#7]):3]>>[C:1](=[O:2])[N:3].[*:4]",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Nucleophile { nucleophile: 3 },
        // An acyl chloride or an anhydride and an alkylamine: 10² to 10⁵ L/(mol·s).
        reference_rate: 6.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "CH2Cl2, 0 °C",
    },
    NamedReaction {
        name: "O-acylation",
        forward: concat!(
            "[CX3:1](=[O:2])[Cl,$([OX2]([CX3]=O)[CX3]=O):4].",
            hydroxy!(3),
            ">>[C:1](=[O:2])[O:3].[*:4]"
        ),
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Nucleophile { nucleophile: 3 },
        // The same electrophiles as the N-acylation. The nucleophile term has
        // the lower rate of an alcohol.
        reference_rate: 6.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "pyridine, rt",
    },
    NamedReaction {
        name: "acid-catalysed ester hydrolysis",
        forward: "[#6:4][C:1](=[O:2])[O:3][CX4:5].[OH2:6]>>[#6:4][C:1](=[O:2])[O:6].[C:5][O:3]",
        retro: None,
        needs: &[Need::BronstedAcid(Strength::Strong)],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        // The reverse of the Fischer esterification: K is about 1/4.
        log_k: Some(-0.602),
        centres: &[],
        reagents: &[Reagent::drawn("H2SO4", "OS(=O)(=O)O")],
        conditions: "H2O, reflux",
    },
    NamedReaction {
        name: "cyanohydrin formation",
        forward: "[#6:3][CX3;!$(C[!#6;!#1]):1]=[O:2].[CH1:4]#[N:5]\
                  >>[#6:3][C:1](-[O:2])-[C:4]#[N:5]",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "H2O, pH 8",
    },
    NamedReaction {
        name: "Grignard addition",
        forward: "[#6:3][CX3;!$(C[!#6;!#1]):1]=[O:2].[#6:4][Mg:5]>>[#6:3][C:1](-[O:2])-[#6:4].O[Mg:5]",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        // A Grignard reagent and a ketone in ether: 10 to 10³ L/(mol·s).
        reference_rate: 5.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "Et2O, then H3O+",
    },
    NamedReaction {
        name: "Friedel–Crafts alkylation",
        forward: "[cH:1].[CX4:2][Cl,Br:3]>>[c:1]-[C:2].[*:3]",
        retro: None,
        needs: &[Need::LewisAcid],
        needs_conditions: &[],
        rate: RateModel::AromaticSubstitution { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[(2, CentreChange::Removed)],
        reagents: &[Reagent::drawn("AlCl3", "Cl[Al](Cl)Cl")],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "Friedel–Crafts acylation",
        forward: "[cH:1].[CX3:2](=[O:3])[Cl:4]>>[c:1]-[C:2]=[O:3].[Cl:4]",
        retro: None,
        needs: &[Need::LewisAcid],
        needs_conditions: &[],
        rate: RateModel::AromaticSubstitution { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("AlCl3", "Cl[Al](Cl)Cl")],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "imine formation",
        forward: "[#6:4][CX3;!$(C[!#6;!#1]):1]=[O:5].[NX3;H2;+0;!$(N[#6,#16]=[O,S,N]):3]\
                  >>[#6:4][C:1]=[N:3].[O:5]",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Equilibrium,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "EtOH, H+",
    },
    NamedReaction {
        name: "nitrile hydrolysis",
        forward: "[#6:3][C:1]#[N:4]>>[#6:3][C:1](=O)-O.[N:4]",
        retro: None,
        needs: &[Need::BronstedAcid(Strength::Strong)],
        needs_conditions: &[Condition::Heat],
        rate: RateModel::Slow,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("HCl", "Cl")],
        conditions: "H2O, reflux",
    },
    NamedReaction {
        name: "amide hydrolysis",
        forward: "[#6:3][C:1](=[O:2])!@[NX3:4]>>[#6:3][C:1](=[O:2])-O.[N:4]",
        retro: None,
        needs: &[Need::BronstedAcid(Strength::Strong)],
        needs_conditions: &[Condition::Heat],
        rate: RateModel::Slow,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("HCl", "Cl")],
        conditions: "H2O, reflux",
    },
    NamedReaction {
        name: "nitrile reduction",
        forward: "[#6:3][C:1]#[N:2]>>[#6:3][C:1]-[N:2]",
        retro: None,
        needs: &[Need::HydrideDonor(HydrideStrength::Strong)],
        needs_conditions: &[],
        rate: RateModel::Reduction { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("LiAlH4", "[Li+].[AlH4-]")],
        conditions: "Et2O, then H2O",
    },
    NamedReaction {
        name: "aromatic chlorination",
        forward: "[cH:1].[Cl:2][Cl:3]>>[c:1]-[Cl:2].[Cl:3]",
        retro: None,
        needs: &[Need::LewisAcid],
        needs_conditions: &[],
        rate: RateModel::AromaticSubstitution { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("AlCl3", "Cl[Al](Cl)Cl")],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "alkyne hydrogenation",
        forward: "[C:1]#[C:2]>>[C:1]-[C:2]",
        retro: None,
        needs: &[Need::Reductant(ReductantKind::Hydrogenation)],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[Reagent::drawn("H2", "[H][H]"), Reagent::material("Pd/C")],
        conditions: "EtOH, rt",
    },
    NamedReaction {
        name: "Grignard carboxylation",
        forward: "[O:1]=[C:2]=[O:3].[#6:4][Mg:5]>>[O:1]=[C:2](-[O:3])-[#6:4].O[Mg:5]",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        // As the Grignard addition.
        reference_rate: 5.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "Et2O, then H3O+",
    },
    NamedReaction {
        name: "SN1 substitution",
        forward: concat!(
            "[CX4;H0,H1;!$(C([Cl,Br,I])[F,Cl,Br,I]):1]",
            leaving!(3),
            ".[OX2;H1,H2;$([OH2]),$([OH][CX4]):2]>>[C:1]-[O:2].[*:3]"
        ),
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Ionisation { carbon: 1 },
        // tert-Butyl bromide in 80% ethanol at 25 °C: 3.6 × 10⁻⁴ s⁻¹.
        reference_rate: -0.5,
        log_k: None,
        centres: &[(1, CentreChange::Removed)],
        reagents: &[],
        conditions: "H2O or ROH, rt",
    },
    NamedReaction {
        name: "Grignard addition to an ester",
        forward: "[#6:3][CX3:1](=[O:2])[OX2:6][#6:7].[#6:4][Mg:5]\
                  >>[#6:3][C:1](=[O:2])[#6:4].[#6:7][O:6][Mg:5]",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        // An ester reacts with a Grignard reagent about 100 times more slowly
        // than a ketone. The ketone that forms therefore reacts again.
        reference_rate: 3.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "Et2O",
    },
    NamedReaction {
        name: "protonation of a Grignard reagent",
        forward: "[#6:1][Mg:2].[O,S;X2;!H0:3]>>[#6:1].[*:3][Mg:2]",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Unscored,
        // The transfer of a hydrogen ion from an O–H to the carbon of a
        // Grignard reagent is faster than each other reaction of the reagent.
        // The value is above the values of the other rules and below the
        // term of a reaction of ions in water. It is not a measured rate.
        reference_rate: 6.5,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "Et2O",
    },
    NamedReaction {
        name: "1,4-addition of HX to a diene",
        forward: "[C:1]=[C:2]-[C:3]=[C:4].[Cl,Br,I;H1:5]>>[C:1]-[C:2]=[C:3]-[C:4]-[*:5]",
        retro: None,
        needs: &[],
        needs_conditions: &[],
        rate: RateModel::Addition { carbon: 1 },
        reference_rate: 0.0,
        log_k: None,
        centres: &[],
        reagents: &[],
        conditions: "CH2Cl2, 40 °C",
    },
];

#[cfg(test)]
mod tests {
    use mm_parse::{smarts, smiles};
    use mm_query::Target;

    /// Returns the SMILES of `inputs` that the SMARTS `pattern` matches.
    fn matched<'a>(pattern: &str, inputs: &[&'a str]) -> Vec<&'a str> {
        let query = smarts::parse(pattern).unwrap();
        inputs
            .iter()
            .filter(|input| query.has_match(&Target::new(&smiles::molecule(input).unwrap())))
            .copied()
            .collect()
    }

    #[test]
    fn a_leaving_group_is_a_heavy_halogen_or_a_sulfonate_ester() {
        let pattern = leaving!(1);
        assert_eq!(pattern, "[Cl,Br,I,$([OX2]S(=O)(=O)[#6]):1]");
        let found = matched(
            pattern,
            &[
                "CCCl",
                "CCBr",
                "CCI",
                "CCOS(C)(=O)=O",
                "Cc1ccc(S(=O)(=O)OCC)cc1",
            ],
        );
        assert_eq!(found.len(), 5);
        assert!(matched(pattern, &["CCF", "CCO", "CCOC(C)=O", "CCOS(=O)(=O)O"]).is_empty());
    }

    #[test]
    fn an_anion_is_a_nucleophile_of_an_sn2_substitution() {
        let pattern = anion!(1);
        assert_eq!(pattern, "[O-,S-,N-,C-,Cl-,Br-,I-:1]");
        let found = matched(
            pattern,
            &[
                "C[O-]",
                "[SH-]",
                "[N-]=[N+]=[N-]",
                "[C-]#N",
                "[Cl-]",
                "[Br-]",
                "[I-]",
            ],
        );
        assert_eq!(found.len(), 7);
        assert!(matched(pattern, &["[F-]", "CO", "CN", "[Na+]", "C[NH3+]"]).is_empty());
    }
}
