//! The table of reactions: [`NAMED_REACTIONS`]. Each has a forward
//! transform, the reagents and conditions that it needs, and its usual
//! reagents and conditions. The reactions of synthesis also have a
//! retrosynthetic transform.

use mm_react::{CatalystMetal, HydrideStrength, OxidantKind, ReductantKind, Solvent, Strength};
use mm_rxn::{CentreChange, Transform};

use crate::probability::Probability;
use crate::rule::{Condition, Kinetics, Need, RateModel, Requirements, Template};

/// The name of the imine formation, which is an equilibrium
/// ([`EQUILIBRIUM_RULES`](crate::EQUILIBRIUM_RULES)).
pub(crate) const IMINE_FORMATION: &str = "imine formation";

/// The rate of the loss of a Boc group, which is fitted to patent reactions
/// (`tests/data/uspto_fit.txt`). It is also the rate of the lactam that the
/// released amine closes, because the loss of the Boc group is the slow step.
const BOC_CLEAVAGE: f64 = -6.48;

/// The reference rate of the hydrogenolysis of a benzyl group (Cbz, a
/// benzyl ester, a benzyl ether). The value puts the hydrogenolysis after
/// the reduction of a nitro group or of an alkene, which are faster on
/// palladium. It is an assumption, and it is not fitted.
const HYDROGENOLYSIS: f64 = -1.0;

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

/// The ring that a reaction closes ([`Transform::with_ring_closure`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RingClosure {
    /// The classes of the two atoms of the new bond.
    pub bond: (u32, u32),
    /// The permitted numbers of atoms of the ring.
    pub sizes: &'static [usize],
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
    /// disconnection does not break a ring bond. A reaction has more than one
    /// template if its reactants differ, such as an alkyl bromide and
    /// iodomethane. It is empty for a reaction that the route search does not
    /// use.
    pub retro: &'static [&'static str],
    /// The reagent roles that the forward rule needs.
    pub needs: &'static [Need],
    /// The class of the atom that a base deprotonates before the reaction
    /// ([`Template::conjugate_base`]), or `None`.
    pub conjugate_base: Option<u32>,
    /// The conditions of the flask that the forward rule needs.
    pub needs_conditions: &'static [Condition],
    /// The rate model of the forward rule: the terms of its score.
    pub rate: RateModel,
    /// The rate of the forward rule on its reference sites, the fitted
    /// correction to that rate and the equilibrium constant of its
    /// reaction. A rule with no reference rate in the table has 0. Each
    /// reference rate that is not 0 has its source beside it in the table.
    /// The reference rates are orders of magnitude from the literature. They
    /// are not fitted. The fitted rates are the values of
    /// `tests/data/uspto_fit.txt`, and a rule with no value there has 0.
    pub kinetics: Kinetics,
    /// The probability that the recorded product of a patent reaction is
    /// one of the listed outcomes, if the first product is of this reaction
    /// ([`Rule::listed`](crate::Rule::listed)). The values are those of
    /// `tests/data/uspto_fit.txt`. `None` for a reaction with too few rows.
    pub listed: Option<Probability>,
    /// The changes of chirality that the forward templates do not state:
    /// the class of an atom and its change. An SN2 substitution inverts its
    /// carbon, and a substitution through a carbocation removes the
    /// chirality of its carbon.
    pub centres: &'static [(u32, CentreChange)],
    /// The classes of the two atoms of a new double bond that is mainly
    /// trans ([`Transform::with_trans_bond`]), or `None` if the reaction
    /// makes no such bond or if its geometry is not predicted.
    pub trans: Option<(u32, u32)>,
    /// The ring that the forward rule must close, or `None` if the rule has
    /// no such limit.
    pub ring: Option<RingClosure>,
    /// The usual reagents, written above the arrow.
    pub reagents: &'static [Reagent],
    /// The usual solvent and temperature, written below the arrow.
    pub conditions: &'static str,
    /// The name of the usual solvent ([`Solvent::named`]), or `None` if
    /// the reaction has no single usual solvent in the table of
    /// [`Solvent`]: the usual solvent is a mixture, it is not in the
    /// table, or `conditions` states none. If `conditions` gives two
    /// solvents, this is the first. [`NamedReaction::usual_solvent`]
    /// returns the solvent.
    pub solvent: Option<&'static str>,
}

impl NamedReaction {
    /// Returns a named reaction with the name `name`, the forward template
    /// `forward` and the rate model `rate`. It has no retrosynthetic
    /// transform, no needs, the reference rate 0, the fitted rate 0, no equilibrium constant, no listed probability,
    /// no centre changes, no usual reagents and no usual conditions. The
    /// other methods that take `self` set these values.
    pub const fn new(name: &'static str, forward: &'static str, rate: RateModel) -> NamedReaction {
        NamedReaction {
            name,
            forward,
            retro: &[],
            needs: &[],
            conjugate_base: None,
            needs_conditions: &[],
            rate,
            kinetics: Kinetics::NONE,
            listed: None,
            centres: &[],
            trans: None,
            ring: None,
            reagents: &[],
            conditions: "",
            solvent: None,
        }
    }

    /// Returns the reaction with the retrosynthetic templates `retro`.
    pub const fn retro(self, retro: &'static [&'static str]) -> NamedReaction {
        NamedReaction { retro, ..self }
    }

    /// Returns the reaction with the reagent roles `needs`.
    pub const fn needs(self, needs: &'static [Need]) -> NamedReaction {
        NamedReaction { needs, ..self }
    }

    /// Returns the reaction with the atom of the class `class` as the atom
    /// that a base deprotonates before the reaction.
    pub const fn conjugate_base(self, class: u32) -> NamedReaction {
        NamedReaction {
            conjugate_base: Some(class),
            ..self
        }
    }

    /// Returns the reaction with the needed conditions `needs_conditions`.
    pub const fn needs_conditions(self, needs_conditions: &'static [Condition]) -> NamedReaction {
        NamedReaction {
            needs_conditions,
            ..self
        }
    }

    /// Returns the reaction with the reference rate `reference_rate`
    /// ([`Kinetics::reference_rate`]).
    pub const fn reference_rate(self, reference_rate: f64) -> NamedReaction {
        NamedReaction {
            kinetics: Kinetics {
                reference_rate,
                ..self.kinetics
            },
            ..self
        }
    }

    /// Returns the reaction with the fitted rate `fitted_rate`
    /// ([`Kinetics::fitted_rate`]).
    pub const fn fitted_rate(self, fitted_rate: f64) -> NamedReaction {
        NamedReaction {
            kinetics: Kinetics {
                fitted_rate,
                ..self.kinetics
            },
            ..self
        }
    }

    /// Returns the reaction with the listed probability `listed`
    /// ([`NamedReaction::listed`](field@NamedReaction::listed)).
    ///
    /// ```
    /// use mm_predict::NamedReaction;
    ///
    /// let amide = *NamedReaction::by_name("amide coupling").unwrap();
    /// assert_eq!(amide.listed(0.5).listed.unwrap().value(), 0.5);
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if `listed` is not from 0 to 1. In a constant, this is an
    /// error of the compiler.
    pub const fn listed(self, listed: f64) -> NamedReaction {
        match Probability::new(listed) {
            Some(listed) => NamedReaction {
                listed: Some(listed),
                ..self
            },
            None => panic!("a listed probability is from 0 to 1"),
        }
    }

    /// Returns the reaction with the log₁₀ of its equilibrium constant
    /// `log_k` ([`Kinetics::log_k`]).
    pub const fn log_k(self, log_k: f64) -> NamedReaction {
        NamedReaction {
            kinetics: Kinetics {
                log_k: Some(log_k),
                ..self.kinetics
            },
            ..self
        }
    }

    /// Returns the reaction with the centre changes `centres`.
    pub const fn centres(self, centres: &'static [(u32, CentreChange)]) -> NamedReaction {
        NamedReaction { centres, ..self }
    }

    /// Returns the reaction with a trans double bond between the atoms with
    /// the classes `a` and `b`.
    pub const fn trans(self, a: u32, b: u32) -> NamedReaction {
        NamedReaction {
            trans: Some((a, b)),
            ..self
        }
    }

    /// Returns the reaction with a limit on the ring that the bond between
    /// the atoms with the classes `a` and `b` closes. The number of atoms of
    /// the ring must be in `sizes`.
    pub const fn ring(self, a: u32, b: u32, sizes: &'static [usize]) -> NamedReaction {
        NamedReaction {
            ring: Some(RingClosure {
                bond: (a, b),
                sizes,
            }),
            ..self
        }
    }

    /// Returns the reaction with the usual reagents `reagents`.
    pub const fn reagents(self, reagents: &'static [Reagent]) -> NamedReaction {
        NamedReaction { reagents, ..self }
    }

    /// Returns the reaction with the need of a catalytic hydrogenation
    /// ([`ReductantKind::Hydrogenation`]) and its usual reagents, H₂ and
    /// Pd/C.
    const fn hydrogenation(self) -> NamedReaction {
        const NEEDS: &[Need] = &[Need::Reductant(ReductantKind::Hydrogenation)];
        const REAGENTS: &[Reagent] = &[Reagent::drawn("H2", "[H][H]"), Reagent::material("Pd/C")];
        self.needs(NEEDS).reagents(REAGENTS)
    }

    /// Returns the reaction with the usual conditions `conditions`.
    pub const fn conditions(self, conditions: &'static str) -> NamedReaction {
        NamedReaction { conditions, ..self }
    }

    /// Returns the reaction with the usual solvent that has the name
    /// `solvent` ([`Solvent::named`]).
    pub const fn solvent(self, solvent: &'static str) -> NamedReaction {
        NamedReaction {
            solvent: Some(solvent),
            ..self
        }
    }

    /// Returns the usual solvent of the reaction, or `None` if the
    /// reaction has no single usual solvent in the table of [`Solvent`].
    ///
    /// ```
    /// use mm_predict::NamedReaction;
    /// use mm_react::Solvent;
    ///
    /// let substitution = NamedReaction::by_name("SN2 substitution").unwrap();
    /// assert_eq!(substitution.usual_solvent(), Solvent::named("DMF"));
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if the name of the usual solvent is not in the table. A test
    /// checks each reaction of [`NAMED_REACTIONS`].
    pub fn usual_solvent(&self) -> Option<Solvent> {
        self.solvent.map(|name| {
            Solvent::named(name).unwrap_or_else(|| {
                panic!(
                    "the usual solvent {name} of {} is not in the table",
                    self.name
                )
            })
        })
    }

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
    ///
    /// # Panics
    ///
    /// Panics if the forward template is not valid reaction SMARTS, if a
    /// class of [`NamedReaction::centres`], [`NamedReaction::trans`] or
    /// [`NamedReaction::ring`] is not a mapped atom of the template, or if a
    /// class of the rate model is not in the template.
    /// The tests check each reaction of [`NAMED_REACTIONS`].
    pub fn rule(&self) -> Template {
        let forward = self.with_centres(
            Transform::parse(self.forward).expect("each forward template is valid reaction SMARTS"),
        );
        let forward = match self.trans {
            Some((a, b)) => forward
                .with_trans_bond(a, b)
                .expect("the classes of a trans bond are mapped atoms of the forward template"),
            None => forward,
        };
        let forward = match self.ring {
            Some(RingClosure {
                bond: (a, b),
                sizes,
            }) => forward
                .with_ring_closure(a, b, sizes)
                .expect("the classes of a ring closure are mapped atoms of the forward template"),
            None => forward,
        };
        let requires = Requirements {
            reagents: self.needs.to_vec(),
            conditions: self.needs_conditions.to_vec(),
        };
        let rule = Template::new(self.name, forward, requires, self.rate)
            .expect("the classes of the rate model of each named reaction are in its templates")
            .with_kinetics(self.kinetics)
            .with_listed(self.listed);
        match self.conjugate_base {
            Some(class) => rule.with_conjugate_base(class).expect(
                "the class of the conjugate base of each named reaction is in its templates",
            ),
            None => rule,
        }
    }

    /// Returns the retrosynthetic transforms. There are none if the route
    /// search does not use the reaction. A centre that the reaction inverts
    /// is also inverted from the product to the reactant.
    ///
    /// ```
    /// use mm_parse::smiles;
    /// use mm_predict::NamedReaction;
    ///
    /// let mitsunobu = NamedReaction::by_name("Mitsunobu reaction").unwrap();
    /// let ether = smiles::molecule("CC[C@H](C)Oc1ccccc1").unwrap();
    /// let transform = mitsunobu.retro_transforms().next().unwrap();
    /// let outcome = transform.run(&[&ether]).unwrap().next().unwrap();
    /// let alcohol = smiles::molecule("CC[C@@H](C)O").unwrap();
    /// assert_eq!(
    ///     outcome.reaction().products()[0].canonical_smiles(),
    ///     smiles::write_canonical(&alcohol)
    /// );
    /// ```
    ///
    /// # Panics
    ///
    /// The iterator panics if a retrosynthetic template is not valid
    /// reaction SMARTS, or if a class of [`NamedReaction::centres`] is not a
    /// mapped atom of the template. The tests check each reaction of
    /// [`NAMED_REACTIONS`].
    pub fn retro_transforms(&self) -> impl Iterator<Item = Transform> + '_ {
        self.retro.iter().map(|retro| {
            self.with_centres(
                Transform::parse(retro)
                    .expect("each retrosynthetic template is valid reaction SMARTS"),
            )
        })
    }

    /// Returns `transform` with the changes of [`NamedReaction::centres`].
    ///
    /// # Panics
    ///
    /// Panics if the class of a change is not a mapped atom of the template.
    fn with_centres(&self, transform: Transform) -> Transform {
        self.centres
            .iter()
            .fold(transform, |transform, &(class, change)| {
                transform
                    .with_centre_change(class, change)
                    .expect("each class of a centre change is a mapped atom of the template")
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

/// An aromatic carbon that a nucleophilic aromatic substitution (SNAr)
/// activates: ortho or para to a ring nitrogen like that of pyridine, at
/// the 2 position of an azole, or ortho or para to a nitro or a cyano
/// group. A carbon with no such group does not react.
macro_rules! snar_carbon {
    ($class:literal) => {
        concat!(
            "[c;$(c1:[nX2]:a:a:a:a1),$(c1:a:a:[nX2]:a:a1),$(c1:[nX2]:a:a:[o,s,nX3]1),\
             $(c:a-[$([N+](=O)[O-]),$(C#N)]),$(c1:a:a:c(-[$([N+](=O)[O-]),$(C#N)]):a:a1):",
            $class,
            "]"
        )
    };
}

/// A carboxylic acid: the carbon of the C=O has the class 1, the oxygen of
/// the C=O the class 2 and the oxygen of the OH the class 8. The third
/// neighbour of the carbon is a carbon or a hydrogen, so carbonic acid,
/// hydrogen carbonate and a carbamic acid are not matched.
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

/// The nitrogen of an amine that a deprotection releases, if the amine can
/// close a lactam of 5 or 6 atoms with a methyl or a primary alkyl ester of
/// the same molecule. The macro gives a list for the inside of an atom. The
/// ester and the amine must be able to meet: the chain has no double bond
/// outside a ring, and two groups on a ring are on adjacent atoms.
macro_rules! near_an_ester {
    () => {
        concat!(
            "$(N[CX4]~*!@;-[#6]C(=O)O[CH3,$([CH2][#6])]),",
            "$(N[CX4]!@;-*-,@[#6]C(=O)O[CH3,$([CH2][#6])]),",
            "$(N[CX4]~*!@;-*-,@[#6]C(=O)O[CH3,$([CH2][#6])]),",
            "$(N[CX4]!@;-*@*!@;-[#6]C(=O)O[CH3,$([CH2][#6])])"
        )
    };
}

/// The ester of [`near_an_ester`], seen from its carbon: the carbon with the
/// class `$carbon`, its C=O oxygen `$oxo`, and the oxygen `$oxygen` and the
/// carbon `$alkyl` that leave as the alcohol. `$amine` is the protected
/// nitrogen with its protecting group.
macro_rules! ester_near {
    ($amine:literal, $carbon:literal, $oxo:literal, $oxygen:literal, $alkyl:literal) => {
        concat!(
            "[CX3;$(C[#6]!@;-*~[CX4]",
            $amine,
            "),$(C[#6]-,@*!@;-[CX4]",
            $amine,
            "),$(C[#6]-,@*!@;-*~[CX4]",
            $amine,
            "),$(C[#6]!@;-*@*!@;-[CX4]",
            $amine,
            "):",
            $carbon,
            "](=[O:",
            $oxo,
            "])[OX2:",
            $oxygen,
            "][CH3,$([CH2][#6]):",
            $alkyl,
            "]"
        )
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
/// ion. The oxygen anion of a nitro group, an N-oxide, a sulfonate, a
/// sulfate or a phosphate is not a nucleophile, because its charge is
/// spread over the group. The oxygen anion of a thiosulfonate written as
/// `S(=O)(=S)[O-]` stays a nucleophile: the patents write the
/// S-alkylation of a thiosulfonate in this form. The
/// carboxylate of an amino acid zwitterion is also excluded, because its
/// ammonium group cancels the charge. Carbonate and hydrogen carbonate are
/// bases and not nucleophiles: the patents use them to remove a proton.
/// The terminal nitrogen of an organic azide, written `N=[N+]=[N-]`, is not
/// an anion: the molecule has no charge.
macro_rules! anion {
    ($class:literal) => {
        concat!(
            "[O-&!$([O-][#7+])&!$([O-]S(=O)=O)&!$([O-]P=O)&!$([O-]C(=O)[CX4][NX4+])&!$([O-]C(=O)[OX1-,OX2H1])",
            ",S-,N-&!$([N-]~[N+]~N[#6]),C-,Cl-,Br-,I-:",
            $class,
            "]"
        )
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

/// A donor on an aromatic ring that is stronger than an alkoxy group: an
/// OH, or an NH2 or NHR group that is not an amide.
macro_rules! strong_donor {
    () => {
        "[$([OX2H1]),$([NX3;H1,H2;!a;!$(N[#6,#16]=[#7,#8,#16])])]"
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
    NamedReaction::new(
        "amide coupling",
        concat!(acid!(), ".", amine!(3), ">>[C:1](=[O:2])[N:3].[O:8]"),
        RateModel::Nucleophile { nucleophile: 3 },
    )
    .listed(0.88)
    .retro(&["[#6:4][C:1](=[O:2])!@[N;H0,H1;!$(N(C=O)C=O):3]>>[#6:4][C:1](=[O:2])O.[N:3]"])
    .needs(&[Need::CouplingAgent])
    // The aminolysis of an active ester of HOBt or HOAt: 1 to 100 L/(mol·s).
    .reference_rate(4.0)
    .reagents(&[
        Reagent::drawn("HATU", "CN(C)C(=[N+](C)C)On1nnc2cccnc21.F[P-](F)(F)(F)(F)F"),
        Reagent::drawn("DIPEA", "CCN(C(C)C)C(C)C"),
    ])
    .solvent("DMF")
    .conditions("DMF, rt"),
    NamedReaction::new(
        "Fischer esterification",
        concat!(
            acid!(),
            ".[OX2H1;$(O[#6;!$(C=[O,S,N])]):3]>>[C:1](=[O:2])[O:3].[O:8]"
        ),
        RateModel::Nucleophile { nucleophile: 3 },
    )
    .listed(0.76)
    .needs(&[Need::BronstedAcid(Strength::Strong)])
    // K is about 4 for acetic acid and ethanol.
    .log_k(0.602)
    .reagents(&[Reagent::drawn("H2SO4", "OS(=O)(=O)O")])
    .conditions("reflux"),
    NamedReaction::new(
        "Steglich esterification",
        concat!(
            acid!(),
            ".[OX2H1;$(O[#6;!$(C=[O,S,N])]):3]>>[C:1](=[O:2])[O:3].[O:8]"
        ),
        RateModel::Nucleophile { nucleophile: 3 },
    )
    .fitted_rate(5.07)
    .listed(0.80)
    .retro(&["[#6:4][C:1](=[O:2])!@[O:3][#6;!$(C=O):5]>>[#6:4][C:1](=[O:2])O.[O:3][#6:5]"])
    .needs(&[Need::CouplingAgent])
    .reagents(&[
        Reagent::drawn("EDC", "CCN=C=NCCCN(C)C"),
        Reagent::drawn("DMAP", "CN(C)c1ccncc1"),
    ])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, rt"),
    NamedReaction::new(
        "sulfonamide formation",
        concat!(
            "[#6:5][S:1](=[O:2])(=[O:3])[Cl:6].",
            amine!(4),
            ">>[#6:5][S:1](=[O:2])(=[O:3])[N:4].[Cl:6]"
        ),
        RateModel::Nucleophile { nucleophile: 4 },
    )
    .listed(0.86)
    .retro(&["[#6:5][S:1](=[O:2])(=[O:3])!@[N;H0,H1:4]>>[#6:5][S:1](=[O:2])(=[O:3])Cl.[N:4]"])
    // A sulfonyl chloride and an alkylamine: about 1 L/(mol·s).
    .reference_rate(3.0)
    .reagents(&[Reagent::drawn("Et3N", "CCN(CC)CC")])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, 0 °C"),
    NamedReaction::new(
        "Suzuki coupling",
        "[c:1][B:3]([O:4])[O:5].[c:2][Cl,Br,I:6]>>[c:1]-[c:2].[*:6][B:3]([O:4])[O:5]",
        RateModel::CrossCoupling { carbon: 2 },
    )
    .listed(0.85)
    .retro(&["[c:1]!@[c:2]>>[c:1]B(O)O.[c:2]Br"])
    .needs(&[
        Need::MetalCatalyst(CatalystMetal::Palladium),
        Need::Base(Strength::Weak),
    ])
    .reagents(&[
        Reagent::complex(
            "Pd(PPh3)4",
            concat!("[Pd].", pph3!(), ".", pph3!(), ".", pph3!(), ".", pph3!()),
        ),
        Reagent::drawn("K2CO3", "[K+].[K+].[O-]C([O-])=O"),
    ])
    .conditions("dioxane/H2O, 90 °C"),
    NamedReaction::new(
        "Sonogashira coupling",
        "[c:1][I,Br:4].[CH:2]#[C:3]>>[c:1]-[C:2]#[C:3].[*:4]",
        RateModel::CrossCoupling { carbon: 1 },
    )
    .listed(0.83)
    .retro(&["[c:1]!@[C:2]#[C:3]>>[c:1]I.[CH:2]#[C:3]"])
    .needs(&[
        Need::MetalCatalyst(CatalystMetal::Palladium),
        Need::Base(Strength::Weak),
    ])
    .reagents(&[
        Reagent::complex("Pd(PPh3)2Cl2", concat!("Cl[Pd]Cl.", pph3!(), ".", pph3!())),
        Reagent::drawn("CuI", "[Cu+].[I-]"),
        Reagent::drawn("Et3N", "CCN(CC)CC"),
    ])
    .solvent("THF")
    .conditions("THF, rt"),
    // The nucleophile is an amine. A weak nucleophile does not react: the
    // NH of a diarylamine, an NH on the carbon next to a ring nitrogen (as
    // in 2-aminopyridine), and cyanamide. The leaving group is a halide, or
    // the sulfur of an alkyl sulfoxide or of an alkyl sulfone. A diaryl
    // sulfone and a methylthio group are not leaving groups here.
    NamedReaction::new(
        "nucleophilic aromatic substitution",
        concat!(
            snar_carbon!(1),
            "-[F,Cl,$([SX3](=O)[CH3,$([CH2][CX4])]),$([SX4](=O)(=O)[CH3,$([CH2][CX4])]):3].\
             [NX3;H1,H2;+0;!a;!$(N[#6,#16,#15]=[#8,#16,#7]);!$(N(-a)-a);!$(N-c:n);!$(NC#N):2]\
             >>[c:1]-[N:2].[*:3]"
        ),
        RateModel::AromaticNucleophile {
            nucleophile: 2,
            carbon: 1,
        },
    )
    .fitted_rate(1.92)
    .listed(0.82)
    .reagents(&[Reagent::drawn("DIPEA", "CCN(C(C)C)C(C)C")])
    .solvent("DMF")
    .conditions("DMF or iPrOH, heat"),
    // The nucleophile is the anion of an alcohol or a phenol, which the
    // base makes.
    NamedReaction::new(
        "nucleophilic aromatic substitution by an alkoxide",
        concat!(
            snar_carbon!(1),
            "-[F,Cl:3].[OX2H1;$(O[#6;!$(C=[O,S,N])]):2]>>[c:1]-[O:2].[*:3]"
        ),
        RateModel::AromaticNucleophile {
            nucleophile: 2,
            carbon: 1,
        },
    )
    .fitted_rate(6.01)
    .listed(0.92)
    .needs(&[Need::Base(Strength::Moderate)])
    .conjugate_base(2)
    .reagents(&[Reagent::drawn("Cs2CO3", "[Cs+].[Cs+].[O-]C([O-])=O")])
    .solvent("DMF")
    .conditions("DMF, heat"),
    // The amine attacks the CH2 of a terminal epoxide, the less hindered
    // carbon (SN2), and the oxygen becomes an OH.
    NamedReaction::new(
        "epoxide opening by an amine",
        concat!(
            "[CH2:1]1[O:2][C:3]1.",
            amine!(4),
            ">>[N:4][CH2:1][C:3][O:2]"
        ),
        RateModel::Nucleophile { nucleophile: 4 },
    )
    .listed(0.82)
    .solvent("EtOH")
    .conditions("EtOH or iPrOH, heat"),
    // An amine adds to the C=N of an isocyanate.
    NamedReaction::new(
        "urea from an isocyanate",
        concat!("[N:1]=[C:2]=[O:3].", amine!(4), ">>[N:1][C:2](=[O:3])[N:4]"),
        RateModel::Nucleophile { nucleophile: 4 },
    )
    .listed(0.80)
    .solvent("CH2Cl2")
    .conditions("CH2Cl2 or THF, rt"),
    // The base takes the hydrogen of the NH of a pyrrole, an indole or a
    // carbazole, and the anion is the nucleophile of an SN2 reaction. A
    // ring with a second nitrogen (pyrazole, imidazole, triazole) has two
    // nitrogens that can react. The rule does not choose between them.
    NamedReaction::new(
        "N-alkylation of a pyrrole",
        concat!(
            "[CX4;!$(C([Cl,Br,I])[Cl,Br,I]):1]",
            leaving!(3),
            ".[nH;r5;!$(n1aaaa1[n,o,s]);!$(n1:a:[n,o,s]:a:a1);!$(n1:[n,o,s]:a:a:a1):2]\
             >>[C:1]-[n:2].[*:3]"
        ),
        RateModel::Substitution {
            nucleophile: 2,
            carbon: 1,
        },
    )
    .listed(0.75)
    .needs(&[Need::Base(Strength::Moderate)])
    .conjugate_base(2)
    .reagents(&[Reagent::drawn("K2CO3", "[K+].[K+].[O-]C([O-])=O")])
    .solvent("DMF")
    .conditions("DMF, rt to 80 °C"),
    NamedReaction::new(
        "Buchwald–Hartwig amination",
        concat!("[c:1][Br,I:3].", amine!(2), ">>[c:1]-[N:2].[*:3]"),
        RateModel::CrossCoupling { carbon: 1 },
    )
    .listed(0.85)
    .retro(&["[c:1]!@[N;!H2;!$(N[#6,#16]=[#7,#8,#16]);!$(N=*);!$([N+]):2]>>[c:1]Br.[N:2]"])
    .needs(&[
        Need::MetalCatalyst(CatalystMetal::Palladium),
        Need::Base(Strength::Moderate),
    ])
    .reagents(&[
        Reagent::complex(
            "Pd2(dba)3",
            concat!("[Pd].[Pd].", dba!(), ".", dba!(), ".", dba!()),
        ),
        Reagent::drawn(
            "XPhos",
            "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
        ),
        Reagent::drawn("NaOtBu", "CC(C)(C)[O-].[Na+]"),
    ])
    .solvent("toluene")
    .conditions("toluene, 100 °C"),
    NamedReaction::new(
        "reductive amination",
        concat!(
            amine!(1),
            ".[CX3;!$(C[!#6;!#1]):2](=[O:4])[#6:3]>>[N:1][C:2][#6:3].[O:4]"
        ),
        RateModel::Nucleophile { nucleophile: 1 },
    )
    .listed(0.91)
    .retro(&[
        "[N;!$(N[#6,#16]=[#7,#8,#16]);!$(N=*);!$([N+]):1]!@[CX4;H1,H2:2][#6:3]\
         >>[N:1].[C:2](=O)[#6:3]",
    ])
    .needs(&[Need::HydrideDonor(HydrideStrength::Weak)])
    .reagents(&[Reagent::drawn(
        "NaBH(OAc)3",
        "CC(=O)O[BH-](OC(C)=O)OC(C)=O.[Na+]",
    )])
    .conditions("DCE, rt"),
    // The carbon of the leaving group is a CH2 or a CH, because a tertiary
    // carbon gives the alkene.
    NamedReaction::new(
        "Williamson ether synthesis",
        concat!(
            "[c:1][OX2H1:2].[CX4;H1,H2;!$(C([Cl,Br,I])[Cl,Br,I]):3]",
            leaving!(4),
            ">>[c:1][O:2][C:3].[*:4]"
        ),
        RateModel::Nucleophile { nucleophile: 2 },
    )
    .fitted_rate(7.23)
    .listed(0.85)
    .centres(&[(3, CentreChange::Inverted)])
    .retro(&["[c:1][O:2]!@[CH2;!$(C=*):3]>>[c:1][O:2].[C:3]Br"])
    .needs(&[Need::Base(Strength::Moderate)])
    .conjugate_base(2)
    .reagents(&[Reagent::drawn("K2CO3", "[K+].[K+].[O-]C([O-])=O")])
    .solvent("DMF")
    .conditions("DMF, 60 °C"),
    // A strong base makes the alkoxide of an aliphatic alcohol. The carbon
    // of the leaving group is a CH3 or a CH2, because an alkoxide gives
    // mostly the alkene with a secondary halide. A carbon next to a C=O is
    // excluded: the base takes its hydrogen, or attacks the C=O.
    NamedReaction::new(
        "Williamson ether synthesis from an alcohol",
        concat!(
            "[CX4:1][OX2H1:2].[CX4;H2,H3;!$(C([Cl,Br,I])[Cl,Br,I]);!$(CC=O):3]",
            leaving!(4),
            ">>[C:1][O:2][C:3].[*:4]"
        ),
        RateModel::Nucleophile { nucleophile: 2 },
    )
    .listed(0.85)
    // A primary alkyl bromide, and iodomethane for each methyl ether. The
    // bromide has no aryl group on the next carbon, because a strong base
    // makes a styrene from it. The prediction does not have this elimination,
    // so the cost of the step does not show it. An acetal is not in the
    // templates, and the forward rule does not take a carbon next to a C=O.
    .retro(&[
        "[CX4;!H3;!$(C([#8,#7,#16])[#8,#7,#16]):1][OX2:2]!@[CH2;$(C[#6]);!$(CC=[O,N]);!$(CC#N);!$(C[CX4]c):3]\
         >>[C:1][O:2].[C:3]Br",
        "[CX4;!$(C([#8,#7,#16])[#8,#7,#16]);!H3:1][OX2:2][CH3:3]>>[C:1][O:2].[C:3]I",
    ])
    .needs(&[Need::Base(Strength::Strong)])
    .conjugate_base(2)
    .reagents(&[Reagent::drawn("NaH", "[H-].[Na+]")])
    .solvent("THF")
    .conditions("THF or DMF, 0 °C to rt"),
    NamedReaction::new(
        "CuAAC click reaction",
        "[#6:6][N:1]=[N+:5]=[N-:4].[CH:2]#[C:3][#6:7]\
                  >>[#6:6][N+0:1]1[CH:2]=[C:3]([#6:7])[N+0:4]=[N+0:5]1",
        RateModel::Unscored,
    )
    .retro(&["[#6:6][n:1]1[cH:2][c:3]([#6:7])[n:4][n:5]1\
         >>[#6:6][N:1]=[N+:5]=[N-:4].[CH:2]#[C:3][#6:7]"])
    .needs(&[Need::MetalCatalyst(CatalystMetal::Copper)])
    .reagents(&[
        Reagent::drawn("CuSO4", "[Cu+2].[O-]S([O-])(=O)=O"),
        Reagent::drawn(
            "sodium ascorbate",
            "OC[C@H](O)[C@H]1OC(=O)C(O)=C1[O-].[Na+]",
        ),
    ])
    .conditions("tBuOH/H2O, rt"),
    NamedReaction::new(
        "ester hydrolysis",
        "[#6:4][C:1](=[O:2])[O:3][CH3,$([CH2][CH3]):5]>>[#6:4][C:1](=[O:2])O.[O:3][C:5]",
        RateModel::Unscored,
    )
    .fitted_rate(-4.69)
    .listed(0.82)
    .retro(&["[#6:4][C:1](=[O:2])[OH:3]>>[#6:4][C:1](=[O:2])[O:3]C"])
    // Only hydroxide hydrolyses an ester. An alkoxide exchanges the alkoxy
    // group, and an organolithium adds to the C=O.
    .needs(&[Need::Hydroxide])
    // Methyl acetate and hydroxide in water at 25 °C: 0.15 L/(mol·s), which
    // is the value +2. The value here is 0, because the rules that
    // compete with this rule in a flask with a base (the cross-couplings
    // and the reductions by a hydride) have no value. With +2, the
    // hydrolysis is first in three rows of the USPTO sample in which the
    // patent has the other reaction.
    .reference_rate(0.0)
    .reagents(&[Reagent::drawn("LiOH", "[Li+].[OH-]")])
    .conditions("THF/H2O, rt"),
    // Hydroxide hydrolyses the ester of a larger primary or secondary
    // alcohol, such as the glycerol triester of a fat. The rule "ester
    // hydrolysis" has the methyl and the ethyl esters. A second
    // heteroatom on the carbon of the alcohol (an acyloxymethyl or an
    // aminal) is excluded, because such an ester is often a prodrug or a
    // protecting group that a patent treats differently. The ester bond is
    // not in a ring, so a lactone is excluded.
    //
    // A version of this pattern that makes claims failed the gate of a
    // rare rule (`docs/validation.md`, "Saponification"). So the rule has
    // no listed fraction and makes no claim. In a patent with hydroxide, a
    // larger ester is often a protecting group that stays.
    NamedReaction::new(
        "saponification",
        "[#6:4][C:1](=[O:2])!@[O:3][CX4;H1,H2;!$([CH2][CH3]);!$(C(~[!#6;!#1])~[!#6;!#1]):5]\
         >>[#6:4][C:1](=[O:2])O.[O:3][C:5]",
        RateModel::Unscored,
    )
    .needs(&[Need::Hydroxide])
    // Isopropyl acetate and hydroxide react about 0.8 log units more
    // slowly than methyl acetate. The value is the total rate of "ester
    // hydrolysis" minus 0.8. That total is the sum of its reference rate 0
    // and its fitted rate −4.39. The value is an assumption, and it is not
    // fitted. A methyl or an ethyl ester in the same flask therefore reacts
    // first.
    .reference_rate(-5.2)
    .reagents(&[Reagent::drawn("NaOH", "[Na+].[OH-]")])
    .conditions("H2O/EtOH, reflux"),
    NamedReaction::new(
        "Boc deprotection",
        "[N;!a:1][C:2](=[O:3])[O:4][C:5]([CH3:6])([CH3:7])[CH3:8]\
         >>[N:1].[O:3]=[C:2]=[O:4].[C:5](=[C:6])([C:7])[C:8]",
        RateModel::Unscored,
    )
    .fitted_rate(BOC_CLEAVAGE)
    .listed(0.72)
    .retro(&["[N;H1,H2;!$(N[#6,#16]=[#7,#8,#16]);!$(Na);!$(N=*);!$([N+]):1]>>[N:1]C(=O)OC(C)(C)C"])
    .needs(&[Need::BronstedAcid(Strength::Strong)])
    .reagents(&[Reagent::drawn("TFA", "OC(=O)C(F)(F)F")])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, rt"),
    // The primary amine that the deprotection releases can close a lactam
    // with an ester of the same molecule. The acid makes the amine an
    // ammonium ion, which is not a nucleophile, so the rule also needs a
    // base. A secondary amine is not in the pattern: in the patents it
    // usually stays an amine (`docs/validation.md`). The two parts of the
    // pattern can match an amine and the ester near another amine. The limit
    // on the ring removes this pair.
    NamedReaction::new(
        "Boc deprotection to a lactam",
        concat!(
            "([NX3;H1;",
            near_an_ester!(),
            ":1][C:2](=[O:3])[O:4][C:5]([CH3:6])([CH3:7])[CH3:8].",
            ester_near!("[NH]C(=O)OC(C)(C)C", 9, 10, 11, 12),
            ")>>[N:1][C:9]=[O:10].[O:3]=[C:2]=[O:4].[C:5](=[C:6])([C:7])[C:8].[O:11][C:12]"
        ),
        RateModel::Unscored,
    )
    .reference_rate(BOC_CLEAVAGE)
    .ring(1, 9, &[5, 6])
    .needs(&[
        Need::BronstedAcid(Strength::Strong),
        Need::Base(Strength::Moderate),
    ])
    .reagents(&[
        Reagent::drawn("TFA", "OC(=O)C(F)(F)F"),
        Reagent::drawn("Et3N", "CCN(CC)CC"),
    ])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, rt; then base"),
    NamedReaction::new(
        "carbonyl reduction",
        "[#6:3][CX3;!$(C[!#6;!#1]):1]=[O:2]>>[#6:3][C:1][O:2]",
        RateModel::Reduction { carbon: 1 },
    )
    .listed(0.80)
    .retro(&["[#6:3][CX4;H1,H2;!$(C[!#6;!#1;!$([OH])]):1][OH:2]>>[#6:3][C:1]=[O:2]"])
    .needs(&[Need::HydrideDonor(HydrideStrength::Moderate)])
    // Acetone and NaBH4 in 2-propanol at 25 °C: 1.5 × 10⁻³ L/(mol·s) (Brown,
    // Wheeler and Ichikawa, Tetrahedron 1957, 1, 214). This is the zero
    // of the scale.
    .reference_rate(0.0)
    .reagents(&[Reagent::drawn("NaBH4", "[BH4-].[Na+]")])
    .solvent("MeOH")
    .conditions("MeOH, 0 °C"),
    NamedReaction::new(
        "nitro reduction",
        "[c:1][N+:2](=[O:3])[O-:4]>>[c:1][N+0:2].[O:3].[O+0:4]",
        RateModel::Unscored,
    )
    .listed(0.81)
    .retro(&["[c:1][NH2:2]>>[c:1][N+:2](=O)[O-]"])
    .hydrogenation()
    .solvent("EtOH")
    .conditions("EtOH, rt"),
    NamedReaction::new(
        "ester reduction",
        "[#6:3][C:1](=[O:2])!@[O:4][#6:5]>>[#6:3][C:1][O:2].[O:4][#6:5]",
        RateModel::Reduction { carbon: 1 },
    )
    .listed(0.77)
    .needs(&[Need::HydrideDonor(HydrideStrength::Strong)])
    .reagents(&[Reagent::drawn("LiAlH4", "[Li+].[AlH4-]")])
    .solvent("THF")
    .conditions("THF, 0 °C"),
    NamedReaction::new(
        "amide reduction",
        "[#6:3][C:1](=[O:4])[NX3:2]>>[#6:3][C:1][N:2].[O:4]",
        RateModel::Reduction { carbon: 1 },
    )
    .listed(0.81)
    .needs(&[Need::HydrideDonor(HydrideStrength::Strong)])
    .reagents(&[Reagent::drawn("LiAlH4", "[Li+].[AlH4-]")])
    .solvent("THF")
    .conditions("THF, reflux"),
    NamedReaction::new(
        "carboxylic acid reduction",
        "[#6:3][C:1](=[O:2])[OX2H1:4]>>[#6:3][C:1][O:2].[O:4]",
        RateModel::Reduction { carbon: 1 },
    )
    .listed(0.85)
    .needs(&[Need::HydrideDonor(HydrideStrength::Strong)])
    .reagents(&[Reagent::drawn("LiAlH4", "[Li+].[AlH4-]")])
    .solvent("THF")
    .conditions("THF, reflux"),
    NamedReaction::new(
        "addition of HBr",
        "[C:1]=[C:2].[BrH1:3]>>[C:1]-[C:2]-[Br:3]",
        RateModel::Addition { carbon: 1 },
    )
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, 0 °C"),
    NamedReaction::new(
        "hydroboration–oxidation",
        "[C:1]=[C:2].[BH3:3]>>[C:1]-[C:2]-[OH].[B:3](O)(O)O",
        RateModel::Addition { carbon: 2 },
    )
    .reagents(&[
        Reagent::drawn("H2O2", "OO"),
        Reagent::drawn("NaOH", "[Na+].[OH-]"),
    ])
    .solvent("THF")
    .conditions("THF, then H2O2/NaOH"),
    NamedReaction::new(
        "aromatic bromination",
        "[cH:1].[Br:2][Br:3]>>[c:1]-[Br:2].[Br:3]",
        RateModel::AromaticSubstitution { carbon: 1 },
    )
    .needs(&[Need::LewisAcid])
    .reagents(&[Reagent::drawn("FeBr3", "Br[Fe](Br)Br")])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, rt"),
    NamedReaction::new(
        "aromatic bromination of an activated ring",
        concat!(
            "[cH;",
            activated!(),
            ":1].[Br:2][Br:3]>>[c:1]-[Br:2].[Br:3]"
        ),
        RateModel::AromaticSubstitution { carbon: 1 },
    )
    .listed(0.74)
    .solvent("H2O")
    .conditions("H2O or CH2Cl2, rt"),
    // N-Bromosuccinimide and other N-bromo imides brominate a ring with an
    // OH or an NH group (not an amide) at an ortho or para position, or a five-membered
    // ring, with no Lewis acid. A ring with only an alkoxy group reacts more
    // slowly, and it is not in the pattern.
    NamedReaction::new(
        "aromatic bromination by an N-bromo imide",
        concat!(
            "[cH;",
            "$(c1:a(-",
            strong_donor!(),
            "):a:a:a:a1),$(c1:a:a:a(-",
            strong_donor!(),
            "):a:a1),$(c1:a:a:a:a1):1].[Br:2][$(N(C=O)C=O):3]>>[c:1]-[Br:2].[*:3]"
        ),
        RateModel::AromaticSubstitution { carbon: 1 },
    )
    .listed(0.89)
    .solvent("DMF")
    .conditions("DMF or MeCN, rt"),
    // A radical initiator starts a chain in which a bromine atom takes a
    // hydrogen of a methyl group on an aromatic ring. A CH2 or a CH next to
    // the ring is not in the pattern: the patents seldom record the bromide
    // of such a carbon as the product.
    NamedReaction::new(
        "benzylic bromination by an N-bromo imide",
        "[CX4;H3;$(Cc):1].[Br:2][$(N(C=O)C=O):3]>>[C:1]-[Br:2].[*:3]",
        RateModel::RadicalSubstitution {
            carbon: 1,
            halogen: 2,
        },
    )
    .listed(0.91)
    .needs(&[Need::RadicalInitiator])
    // The value puts the radical chain before the bromination of the ring
    // in a flask with an initiator. It is an assumption, and it is not
    // fitted.
    .reference_rate(3.0)
    .reagents(&[Reagent::drawn("AIBN", "CC(C)(C#N)N=NC(C)(C)C#N")])
    .solvent("CCl4")
    .conditions("CCl4, reflux"),
    NamedReaction::new(
        "aromatic nitration",
        "[cH:1].[OX2H1:5][N+:2](=[O:3])[O-:4]>>[c:1]-[N+:2](=[O:3])[O-:4].[O:5]",
        RateModel::AromaticSubstitution { carbon: 1 },
    )
    .listed(0.89)
    .needs(&[Need::BronstedAcid(Strength::Strong)])
    .reagents(&[Reagent::drawn("H2SO4", "OS(=O)(=O)O")])
    .conditions("0 °C"),
    NamedReaction::new(
        "SN2 substitution",
        // A carbon with two or more halogens, as in dichloromethane or
        // chloroform, reacts too slowly to be a substrate.
        concat!(
            "[CX4;!$(C([Cl,Br,I])[Cl,Br,I]):1]",
            leaving!(3),
            ".",
            anion!(2),
            ">>[C:1]-[+0:2].[-:3]"
        ),
        RateModel::Substitution {
            nucleophile: 2,
            carbon: 1,
        },
    )
    .listed(0.62)
    .centres(&[(1, CentreChange::Inverted)])
    .solvent("DMF")
    .conditions("DMF, rt"),
    NamedReaction::new(
        "E2 elimination",
        concat!(
            "[CX4;!H0:3][CX4:1]",
            leaving!(4),
            ".[O-,N-;!$(*~[#6,#7,#15,#16]=O):2]>>[C:3]=[C:1].[+0:2].[-:4]"
        ),
        RateModel::Elimination {
            base: 2,
            carbon: 1,
            beta: 3,
        },
    )
    .listed(0.63)
    .solvent("EtOH")
    .conditions("EtOH, reflux"),
    NamedReaction::new(
        "addition of HCl",
        "[C:1]=[C:2].[ClH1:3]>>[C:1]-[C:2]-[Cl:3]",
        RateModel::Addition { carbon: 1 },
    )
    .fitted_rate(-0.08)
    .listed(0.17)
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, 0 °C"),
    NamedReaction::new(
        "halogen addition",
        "[C:1]=[C:2].[Cl,Br,I:3]-[Cl,Br,I:4]>>[*:3]-[C:1]-[C:2]-[*:4]",
        RateModel::Unscored,
    )
    // Propene and bromine in methanol at 25 °C: about 10³ L/(mol·s)
    // (Dubois and Mouvier, Bull. Soc. Chim. Fr. 1968, 1426).
    .reference_rate(6.0)
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, rt"),
    // Hydrogen and palladium break the bond from the CH2 of a benzyl group
    // to an oxygen. The benzyl group leaves as toluene. A benzyl
    // carbamate (Cbz) also loses CO2 and gives the amine.
    NamedReaction::new(
        "Cbz deprotection",
        "[N:1]-[C:2](=[O:3])-[O:4]-[CH2:5]-[c;$(c1ccccc1):6]\
         >>[N:1].[O:3]=[C:2]=[O:4].[CH3:5]-[c:6]",
        RateModel::Unscored,
    )
    .listed(0.90)
    .reference_rate(HYDROGENOLYSIS)
    .hydrogenation()
    .solvent("MeOH")
    .conditions("MeOH, rt"),
    NamedReaction::new(
        "benzyl ester hydrogenolysis",
        "[#6:1]-[C:2](=[O:3])-[O:4]-[CH2:5]-[c;$(c1ccccc1):6]\
         >>[#6:1]-[C:2](=[O:3])-[O:4].[CH3:5]-[c:6]",
        RateModel::Unscored,
    )
    .reference_rate(HYDROGENOLYSIS)
    .hydrogenation()
    .solvent("MeOH")
    .conditions("MeOH, rt"),
    NamedReaction::new(
        "benzyl ether hydrogenolysis",
        "[#6;!$(C=[O,N,S]):1]-[O:2]-[CH2:3]-[c;$(c1ccccc1):4]\
         >>[#6:1]-[O:2].[CH3:3]-[c:4]",
        RateModel::Unscored,
    )
    .listed(0.71)
    .reference_rate(HYDROGENOLYSIS)
    .hydrogenation()
    .solvent("MeOH")
    .conditions("MeOH, rt"),
    NamedReaction::new(
        "alkene hydrogenation",
        "[C:1]=[C:2]>>[C:1]-[C:2]",
        RateModel::Unscored,
    )
    .listed(0.75)
    .hydrogenation()
    .solvent("EtOH")
    .conditions("EtOH, rt"),
    NamedReaction::new(
        "alkene hydration",
        "[C:1]=[C:2].[OH2:3]>>[C:1]-[C:2]-[O:3]",
        RateModel::Addition { carbon: 1 },
    )
    .needs(&[Need::BronstedAcid(Strength::Strong)])
    .reagents(&[Reagent::drawn("H2SO4", "OS(=O)(=O)O")])
    .solvent("H2O")
    .conditions("H2O, heat"),
    NamedReaction::new(
        "dihydroxylation",
        "[C:1]=[C:2]>>[OH]-[C:1]-[C:2]-[OH]",
        RateModel::Unscored,
    )
    .needs(&[Need::Oxidant(OxidantKind::Dihydroxylation)])
    .reagents(&[Reagent::drawn("KMnO4", "[K+].[O-][Mn](=O)(=O)=O")])
    .conditions("cold, dilute, basic"),
    NamedReaction::new(
        "epoxidation",
        "[C:1]=[C:2]>>[C:1]1-[C:2]-O-1",
        RateModel::Unscored,
    )
    .needs(&[Need::Oxidant(OxidantKind::Epoxidation)])
    .reagents(&[Reagent::drawn("mCPBA", "OOC(=O)c1cccc(Cl)c1")])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, rt"),
    NamedReaction::new(
        "radical halogenation",
        "[CX4;!H0:1].[Cl,Br:2]-[Cl,Br:3]>>[C:1]-[*:2].[*:3]",
        RateModel::RadicalSubstitution {
            carbon: 1,
            halogen: 2,
        },
    )
    .needs_conditions(&[Condition::Light])
    .conditions("hν"),
    NamedReaction::new(
        "oxidation to an aldehyde",
        "[#6:3][CH2:1][OX2H1:2]>>[#6:3][C:1]=[O:2]",
        RateModel::Unscored,
    )
    .listed(0.91)
    .needs(&[Need::Oxidant(OxidantKind::Mild)])
    .reagents(&[Reagent::drawn("PCC", "[O-][Cr](=O)(=O)Cl.c1cc[nH+]cc1")])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, rt"),
    NamedReaction::new(
        "oxidation to a carboxylic acid",
        "[#6:3][CH2:1][OX2H1:2]>>[#6:3][C:1](=[O:2])-O",
        RateModel::Unscored,
    )
    .needs(&[Need::Oxidant(OxidantKind::Strong)])
    .reagents(&[
        Reagent::drawn("K2Cr2O7", "[K+].[K+].[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]"),
        Reagent::drawn("H2SO4", "OS(=O)(=O)O"),
    ])
    .solvent("H2O")
    .conditions("H2O, reflux"),
    NamedReaction::new(
        "oxidation to a ketone",
        "[#6:3][CH1:1]([#6:4])[OX2H1:2]>>[#6:3][C:1]([#6:4])=[O:2]",
        RateModel::Unscored,
    )
    .listed(0.87)
    .needs(&[Need::AlcoholOxidant])
    .reagents(&[
        Reagent::drawn("K2Cr2O7", "[K+].[K+].[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]"),
        Reagent::drawn("H2SO4", "OS(=O)(=O)O"),
    ])
    .solvent("H2O")
    .conditions("H2O, heat"),
    NamedReaction::new(
        "aldehyde oxidation",
        "[#6:3][CH1:1]=[O:2]>>[#6:3][C:1](=[O:2])-O",
        RateModel::Unscored,
    )
    .needs(&[Need::Oxidant(OxidantKind::Strong)])
    .reagents(&[
        Reagent::drawn("K2Cr2O7", "[K+].[K+].[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]"),
        Reagent::drawn("H2SO4", "OS(=O)(=O)O"),
    ])
    .solvent("H2O")
    .conditions("H2O, reflux"),
    NamedReaction::new(
        "alcohol dehydration",
        "[CX4;!H0:3][CX4:1][OX2H1:4]>>[C:3]=[C:1].[O:4]",
        RateModel::Dehydration { carbon: 1, beta: 3 },
    )
    .needs(&[Need::BronstedAcid(Strength::Strong)])
    .needs_conditions(&[Condition::Heat])
    .reagents(&[Reagent::drawn("H2SO4", "OS(=O)(=O)O")])
    .conditions("170 °C"),
    NamedReaction::new(
        "alkyl halide from an alcohol and HX",
        "[CX4:1][OX2H1:3].[Cl,Br,I;H1:2]>>[C:1]-[*:2].[O:3]",
        RateModel::Unscored,
    )
    .listed(0.32)
    .centres(&[(1, CentreChange::Removed)])
    .conditions("heat"),
    NamedReaction::new(
        "alkyl halide from an alcohol and SOCl2 or PX",
        "[CX4:1][OX2H1:3].[Cl,Br:2][$([SX3](=O)Cl),PX3,PX5:4]>>[C:1]-[*:2].[O:3][*:4]",
        RateModel::Unscored,
    )
    .listed(0.91)
    .centres(&[(1, CentreChange::Inverted)])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, rt"),
    // An NH2 group on an aromatic carbon next to a ring nitrogen, as in
    // 2-aminopyridine, is excluded. An alkyl halide reacts first at the
    // ring nitrogen or at another NH of the molecule.
    NamedReaction::new(
        "amine alkylation",
        concat!(
            "[CX4;!$(C([Cl,Br,I])[Cl,Br,I]):1]",
            leaving!(3),
            ".[NX3;!H0;+0;!a;!$(N[#6,#16,#15]=[#8,#16,#7]);!$([NH2]c:n):2]>>[C:1]-[N:2].[*:3]"
        ),
        RateModel::Substitution {
            nucleophile: 2,
            carbon: 1,
        },
    )
    .listed(0.72)
    .centres(&[(1, CentreChange::Inverted)])
    .solvent("EtOH")
    .conditions("EtOH, heat"),
    // A phosphine and an alkyl halide give the phosphonium salt of a Wittig
    // reaction. The rule failed the gate of a rare rule
    // (`docs/validation.md`), so it has no listed fraction and makes no
    // claim. The route search uses it.
    NamedReaction::new(
        "phosphonium salt formation",
        "[CX4;H1,H2,H3;!$(C([Cl,Br,I])[Cl,Br,I]):1][Cl,Br,I:3].[$([PX3]([#6])([#6])[#6]):2]\
         >>[C:1]-[P+:2].[-:3]",
        RateModel::Substitution {
            nucleophile: 2,
            carbon: 1,
        },
    )
    .centres(&[(1, CentreChange::Inverted)])
    // The triarylphosphonium salts, from a primary alkyl bromide and from
    // iodomethane. The counterion is not in the templates.
    .retro(&[
        "[CX4;H2;$(C[#6]):1]!@[P+;$([P+](c)(c)c):2]>>[C:1]Br.[P+0:2]",
        "[CH3:1][P+;$([P+](c)(c)c):2]>>[C:1]I.[P+0:2]",
    ])
    .solvent("toluene")
    .conditions("toluene, reflux"),
    NamedReaction::new(
        "N-acylation",
        "[CX3:1](=[O:2])[Cl,$([OX2]([CX3]=O)[CX3]=O):4]\
                  .[NX3;H1,H2,H3;+0;!a;!$(N[#6,#16,#15]=[#8,#16,#7]):3]>>[C:1](=[O:2])[N:3].[*:4]",
        RateModel::Nucleophile { nucleophile: 3 },
    )
    .listed(0.76)
    // An acyl chloride or an anhydride and an alkylamine: 10² to 10⁵ L/(mol·s).
    .reference_rate(6.0)
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, 0 °C"),
    NamedReaction::new(
        "O-acylation",
        concat!(
            "[CX3:1](=[O:2])[Cl,$([OX2]([CX3]=O)[CX3]=O):4].",
            hydroxy!(3),
            ">>[C:1](=[O:2])[O:3].[*:4]"
        ),
        RateModel::Nucleophile { nucleophile: 3 },
    )
    .listed(0.71)
    // The same electrophiles as the N-acylation. The nucleophile term has
    // the lower rate of an alcohol.
    .reference_rate(6.0)
    .conditions("pyridine, rt"),
    NamedReaction::new(
        "acid-catalysed ester hydrolysis",
        "[#6:4][C:1](=[O:2])[O:3][CX4:5].[OH2:6]>>[#6:4][C:1](=[O:2])[O:6].[C:5][O:3]",
        RateModel::Unscored,
    )
    .needs(&[Need::BronstedAcid(Strength::Strong)])
    // The reverse of the Fischer esterification: K is about 1/4.
    .log_k(-0.602)
    .reagents(&[Reagent::drawn("H2SO4", "OS(=O)(=O)O")])
    .solvent("H2O")
    .conditions("H2O, reflux"),
    NamedReaction::new(
        "cyanohydrin formation",
        "[#6:3][CX3;!$(C[!#6;!#1]):1]=[O:2].[CH1:4]#[N:5]\
                  >>[#6:3][C:1](-[O:2])-[C:4]#[N:5]",
        RateModel::Unscored,
    )
    .solvent("H2O")
    .conditions("H2O, pH 8"),
    NamedReaction::new(
        "Grignard addition",
        "[#6:3][CX3;!$(C[!#6;!#1]):1]=[O:2].[#6:4][Mg:5]>>[#6:3][C:1](-[O:2])-[#6:4].O[Mg:5]",
        RateModel::Unscored,
    )
    .listed(0.81)
    // A Grignard reagent and a ketone in ether: 10 to 10³ L/(mol·s).
    .reference_rate(5.0)
    .solvent("Et2O")
    .conditions("Et2O, then H3O+"),
    NamedReaction::new(
        "Friedel–Crafts alkylation",
        // A carbon with two or more halogens is not a substrate:
        // dichloromethane is the usual solvent of the reaction.
        "[cH:1].[CX4;!$(C([Cl,Br,I])[Cl,Br,I]):2][Cl,Br:3]>>[c:1]-[C:2].[*:3]",
        RateModel::AromaticSubstitution { carbon: 1 },
    )
    .needs(&[Need::LewisAcid])
    .centres(&[(2, CentreChange::Removed)])
    .reagents(&[Reagent::drawn("AlCl3", "Cl[Al](Cl)Cl")])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, rt"),
    NamedReaction::new(
        "Friedel–Crafts acylation",
        "[cH:1].[CX3:2](=[O:3])[Cl:4]>>[c:1]-[C:2]=[O:3].[Cl:4]",
        RateModel::AromaticSubstitution { carbon: 1 },
    )
    .needs(&[Need::LewisAcid])
    .reagents(&[Reagent::drawn("AlCl3", "Cl[Al](Cl)Cl")])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, rt"),
    // The carbonyl of a 1,2- or a 1,3-dicarbonyl, or of the enol of a
    // 1,3-dicarbonyl, is excluded. With an amine it gives an enaminone or a
    // ring, such as a pyrazole or a quinoxaline, and not the imine.
    // The carbonyl of an α-halo ketone or aldehyde is also excluded: an
    // amine substitutes the halogen, or closes a ring such as an
    // imidazo[1,2-a]pyridine.
    NamedReaction::new(
        IMINE_FORMATION,
        "[#6:4][CX3;!$(C[!#6;!#1]);!$(C(=O)C=O);!$(C(=O)[#6]C=O);!$(C(=O)C=C[OH])\
         ;!$(C(=O)[CX4][Cl,Br,I]):1]=[O:5].[NX3;H2;+0;!$(N[#6,#16]=[O,S,N]):3]\
         >>[#6:4][C:1]=[N:3].[O:5]",
        RateModel::Equilibrium,
    )
    .solvent("EtOH")
    .conditions("EtOH, H+"),
    NamedReaction::new(
        "nitrile hydrolysis",
        "[#6:3][C:1]#[N:4]>>[#6:3][C:1](=O)-O.[N:4]",
        RateModel::Slow,
    )
    .needs(&[Need::BronstedAcid(Strength::Strong)])
    .needs_conditions(&[Condition::Heat])
    .reagents(&[Reagent::drawn("HCl", "Cl")])
    .solvent("H2O")
    .conditions("H2O, reflux"),
    NamedReaction::new(
        "amide hydrolysis",
        "[#6:3][C:1](=[O:2])!@[NX3:4]>>[#6:3][C:1](=[O:2])-O.[N:4]",
        RateModel::Slow,
    )
    .needs(&[Need::BronstedAcid(Strength::Strong)])
    .needs_conditions(&[Condition::Heat])
    .reagents(&[Reagent::drawn("HCl", "Cl")])
    .solvent("H2O")
    .conditions("H2O, reflux"),
    NamedReaction::new(
        "nitrile reduction",
        "[#6:3][C:1]#[N:2]>>[#6:3][C:1]-[N:2]",
        RateModel::Reduction { carbon: 1 },
    )
    .listed(0.63)
    .needs(&[Need::HydrideDonor(HydrideStrength::Strong)])
    .reagents(&[Reagent::drawn("LiAlH4", "[Li+].[AlH4-]")])
    .solvent("Et2O")
    .conditions("Et2O, then H2O"),
    NamedReaction::new(
        "aromatic chlorination",
        "[cH:1].[Cl:2][Cl:3]>>[c:1]-[Cl:2].[Cl:3]",
        RateModel::AromaticSubstitution { carbon: 1 },
    )
    .needs(&[Need::LewisAcid])
    .reagents(&[Reagent::drawn("AlCl3", "Cl[Al](Cl)Cl")])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, rt"),
    NamedReaction::new(
        "alkyne hydrogenation",
        "[C:1]#[C:2]>>[C:1]-[C:2]",
        RateModel::Unscored,
    )
    .hydrogenation()
    .solvent("EtOH")
    .conditions("EtOH, rt"),
    NamedReaction::new(
        "Grignard carboxylation",
        "[O:1]=[C:2]=[O:3].[#6:4][Mg:5]>>[O:1]=[C:2](-[O:3])-[#6:4].O[Mg:5]",
        RateModel::Unscored,
    )
    // As the Grignard addition.
    .reference_rate(5.0)
    .solvent("Et2O")
    .conditions("Et2O, then H3O+"),
    NamedReaction::new(
        "SN1 substitution",
        concat!(
            "[CX4;H0,H1;!$(C([Cl,Br,I])[F,Cl,Br,I]):1]",
            leaving!(3),
            ".[OX2;H1,H2;$([OH2]),$([OH][CX4]):2]>>[C:1]-[O:2].[*:3]"
        ),
        RateModel::Ionisation { carbon: 1 },
    )
    .listed(0.66)
    // tert-Butyl bromide in 80% ethanol at 25 °C: 3.6 × 10⁻⁴ s⁻¹.
    .reference_rate(-0.5)
    .centres(&[(1, CentreChange::Removed)])
    .solvent("H2O")
    .conditions("H2O or ROH, rt"),
    NamedReaction::new(
        "Grignard addition to an ester",
        "[#6:3][CX3:1](=[O:2])[OX2:6][#6:7].[#6:4][Mg:5]\
                  >>[#6:3][C:1](=[O:2])[#6:4].[#6:7][O:6][Mg:5]",
        RateModel::Unscored,
    )
    // An ester reacts with a Grignard reagent about 100 times more slowly
    // than a ketone. The ketone that forms therefore reacts again.
    .reference_rate(3.0)
    .solvent("Et2O")
    .conditions("Et2O"),
    NamedReaction::new(
        "protonation of a Grignard reagent",
        "[#6:1][Mg:2].[O,S;X2;!H0:3]>>[#6:1].[*:3][Mg:2]",
        RateModel::Unscored,
    )
    // The transfer of a hydrogen ion from an O–H to the carbon of a
    // Grignard reagent is faster than each other reaction of the reagent.
    // The value is above the values of the other rules and below the
    // term of a reaction of ions in water. It is not a measured rate.
    .reference_rate(6.5)
    .solvent("Et2O")
    .conditions("Et2O"),
    // The loss of a borohydride ion to an alcohol: the first of four steps,
    // which is the slow step. The rates are those of sodium borohydride in
    // the pure alcohol at 25 °C, divided by the concentration of the
    // alcohol: 1.31 × 10⁻³ s⁻¹ in methanol (24.7 mol/L) and
    // 2.9 × 10⁻⁶ s⁻¹ in ethanol (17.1 mol/L) (Davis and Gottbrath, J. Am.
    // Chem. Soc. 1962, 84, 895). The rate in methanol is that of a
    // commercial sample with no added methoxide. Sodium methoxide makes
    // the reaction slower, and the model does not have this effect. The
    // source has no rate for another alcohol.
    NamedReaction::new(
        "methanolysis of a borohydride",
        "[BX4H4-:1].[CH3:3][OX2H1:2]>>[B-:1][O:2][C:3].[H][H]",
        RateModel::Unscored,
    )
    .reference_rate(-1.28),
    NamedReaction::new(
        "ethanolysis of a borohydride",
        "[BX4H4-:1].[CH3:4][CH2:3][OX2H1:2]>>[B-:1][O:2][C:3][C:4].[H][H]",
        RateModel::Unscored,
    )
    .reference_rate(-3.77),
    NamedReaction::new(
        "1,4-addition of HX to a diene",
        "[C:1]=[C:2]-[C:3]=[C:4].[Cl,Br,I;H1:5]>>[C:1]-[C:2]=[C:3]-[C:4]-[*:5]",
        RateModel::Addition { carbon: 1 },
    )
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, 40 °C"),
    // The phosphine takes the oxygen of the alcohol, and the azodicarboxylate
    // takes the hydrogens. The anion of the acid attacks the carbon of the
    // alcohol (SN2) and inverts it. A tertiary alcohol does not react.
    NamedReaction::new(
        "Mitsunobu reaction",
        "[CX4;H1,H2,H3:1][OX2H1:3].\
         [$([OX2H1]c),$([OX2H1]C=O),$([NX3H1](C=O)C=O),$([NX3H1]S(=O)=O),$([nH]):2]\
         >>[C:1]-[*:2].[O:3]",
        RateModel::Unscored,
    )
    .listed(0.92)
    // An aryl ether of a secondary alcohol, and an N-alkyl imide. The
    // Williamson synthesis makes the aryl ether of a primary alcohol with no
    // phosphine oxide to remove.
    .retro(&[
        "[CX4;H1;$(C([#6])[#6]):1]!@[OX2:2][c:3]>>[C:1]O.[O:2][c:3]",
        "[CX4;H1,H2;$(C[#6]);!$(C[#8,#16]):1]!@[NX3:2]([C:3]=[O:4])[C:5]=[O:6]\
         >>[C:1]O.[N:2]([C:3]=[O:4])[C:5]=[O:6]",
    ])
    .needs(&[
        Need::Reductant(ReductantKind::OxygenAcceptor),
        Need::Azodicarboxylate,
    ])
    .centres(&[(1, CentreChange::Inverted)])
    .reagents(&[
        Reagent::drawn("PPh3", pph3!()),
        Reagent::drawn("DIAD", "CC(C)OC(=O)N=NC(=O)OC(C)C"),
    ])
    .solvent("THF")
    .conditions("THF, 0 °C to rt"),
    NamedReaction::new(
        "acid chloride formation",
        concat!(
            acid!(),
            ".[Cl:4][$([SX3](=O)Cl),$(C(=O)C(=O)Cl),PX3,PX4,PX5:5]\
             >>[C:1](=[O:2])[Cl:4].[O:8][*:5]"
        ),
        RateModel::Unscored,
    )
    .listed(0.83)
    .solvent("CH2Cl2")
    .conditions("CH2Cl2 or neat, rt to reflux"),
    NamedReaction::new(
        "sulfonate ester formation",
        concat!(
            "[#6:5][S:1](=[O:2])(=[O:3])[Cl,$([OX2]S(=O)(=O)[#6]):6].",
            "[OX2H1;$(O[CX4;H1,H2,H3]):4]",
            ">>[#6:5][S:1](=[O:2])(=[O:3])[O:4].[*:6]"
        ),
        RateModel::Nucleophile { nucleophile: 4 },
    )
    .listed(0.86)
    // The value of the sulfonamide formation. The nucleophile term has the
    // lower rate of an alcohol. It is an assumption that the same value
    // applies, and it is not fitted.
    .reference_rate(3.0)
    .needs(&[Need::Base(Strength::Weak)])
    .reagents(&[Reagent::drawn("Et3N", "CCN(CC)CC")])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, 0 °C"),
    // An alcohol, a phenol or water replaces the chlorine of a
    // phosphoryl chloride, such as POCl3 or diethyl chlorophosphate. The
    // base takes the HCl. Water gives the P–OH group, so POCl3, an
    // alcohol and then water give a phosphate monoester.
    //
    // The rule has no listed fraction, so it makes no claim. The patent
    // samples have too few such reactions for the gate of a rare rule
    // (`docs/validation.md`, "Phosphate esters").
    NamedReaction::new(
        "phosphate ester formation",
        concat!(
            "[P:1](=[O:2])[Cl:4].",
            hydroxy!(3),
            ">>[P:1](=[O:2])[O:3].[Cl:4]"
        ),
        RateModel::Nucleophile { nucleophile: 3 },
    )
    // The value of the sulfonate ester formation. It is an assumption,
    // and it is not fitted.
    .reference_rate(3.0)
    .needs(&[Need::Base(Strength::Weak)])
    .reagents(&[Reagent::drawn("Et3N", "CCN(CC)CC")])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, 0 °C"),
    // A coupling agent activates the P–OH group of a phosphate, and an
    // alcohol attacks the phosphorus. This is the phosphodiester synthesis
    // of Khorana with DCC, for example a phosphatidic acid and choline to
    // a phosphatidylcholine.
    //
    // The rule has no listed fraction, so it makes no claim. The patent
    // samples have too few such reactions for the gate of a rare rule
    // (`docs/validation.md`, "Phosphate esters").
    NamedReaction::new(
        "phosphodiester coupling",
        concat!(
            "[P:1](=[O:2])[OX2H1:8].",
            "[OX2H1;$(O[#6;!$(C=[O,S,N])]):3]",
            ">>[P:1](=[O:2])[O:3].[O:8]"
        ),
        RateModel::Nucleophile { nucleophile: 3 },
    )
    // An assumption, and it is not fitted: the value of the sulfonate
    // ester formation. The activated phosphate reacts more slowly than an
    // active ester of a carboxylic acid.
    .reference_rate(3.0)
    .needs(&[Need::CouplingAgent])
    .reagents(&[
        Reagent::drawn("DCC", "C1CCC(CC1)N=C=NC1CCCCC1"),
        Reagent::drawn("pyridine", "c1ccncc1"),
    ])
    .conditions("pyridine, rt"),
    // A base removes a hydrogen of a carbon next to a nitro group, or of
    // the CH2 of a ring between the C=O of a lactam and an aromatic carbon or
    // a sulfur, as in oxindole and in rhodanine. The carbanion adds to the
    // aldehyde, and water leaves. A CH2 between two ester, ketone or cyano
    // groups is not in the pattern: the patents often record a product of a
    // later step, such as a ring.
    NamedReaction::new(
        "Knoevenagel condensation",
        "[#6:3][CX3H1:1]=[O:2].[CX4;H2,H3;$(C[N+](=O)[O-]),$([CH2;R](C(=O)[#7])[c,S]):4]\
         >>[#6:3][C:1]=[C:4].[O:2]",
        RateModel::Unscored,
    )
    .listed(0.83)
    .reagents(&[Reagent::drawn("piperidine", "C1CCNCC1")])
    .solvent("EtOH")
    .conditions("EtOH, reflux"),
    // A phosphonium salt and a base give the ylide in the flask.
    NamedReaction::new(
        "Wittig reaction",
        "[#6:3][CX3;!$(C[!#6;!#1]):1]=[O:2].[C;!$([CX4H0]):4]=,-[$([PX4](c)(c)c):5]\
         >>[#6:3][C:1]=[C:4].[O:2]=[P+0:5]",
        RateModel::Unscored,
    )
    .listed(0.77)
    // The phosphonium salts of a methyl and of an alkyl group. A salt with
    // a C=O, a C≡N or an aryl group on the ylide carbon is not here. The
    // Horner–Wadsworth–Emmons reaction and the Heck reaction make these
    // alkenes with a known geometry. The counterion is not in the templates,
    // because it does not react and can be each halide.
    .retro(&[
        "[#6:3][CX3;!$(C[!#6;!#1]);!$(C(=C)C=O);!$(C(=C)C#N):1]=;!@[CH2:4]\
         >>[#6:3][C:1]=O.[C:4][P+](c1ccccc1)(c1ccccc1)c1ccccc1",
        "[#6:3][CX3;!$(C[!#6;!#1]);!$(C(=C)C=O);!$(C(=C)C#N):1]=;!@[CX3;H1;$(C[CX4]):4]\
         >>[#6:3][C:1]=O.[C:4][P+](c1ccccc1)(c1ccccc1)c1ccccc1",
    ])
    .reagents(&[Reagent::drawn("KOtBu", "[K+].CC(C)(C)[O-]")])
    .solvent("THF")
    .conditions("THF, 0 °C to rt"),
    NamedReaction::new(
        "Horner–Wadsworth–Emmons reaction",
        "[#6:3][CX3;!$(C[!#6;!#1]):1]=[O:2].[CX4;!H0:4][$(P(=O)(O)O):5]\
         >>[#6:3][C:1]=[C:4].[O:2][P:5]",
        RateModel::Unscored,
    )
    .listed(0.84)
    // An aldehyde or a ketone and a diethyl phosphonate with an ester, a
    // ketone, an amide, a nitrile or an aryl group on its carbon.
    .trans(1, 4)
    .retro(&["[#6:3][CX3;!$(C[!#6;!#1]);!$(C(=C)C=O);!$(C(=C)C#N):1]\
         =;!@[CX3;H1;$(CC(=O)[#6,#7,$([OX2;H0])]),$(CC#N),$(Cc):4]\
         >>[#6:3][C:1]=O.[C:4]P(=O)(OCC)OCC"])
    .needs(&[Need::Base(Strength::Moderate)])
    .reagents(&[Reagent::drawn("NaH", "[H-].[Na+]")])
    .solvent("THF")
    .conditions("THF, 0 °C to rt"),
    // Hydrazine attacks the two C=O groups of the phthalimide (Ing–Manske
    // reaction) and releases the amine. The template writes the other product
    // as phthalic acid, and not as the phthalhydrazide that forms, because
    // hydrazine is a reagent and gives no atom to a product.
    NamedReaction::new(
        "phthalimide cleavage",
        "[NX3:1]1[C:2](=[O:3])[c:4][c:5][C:6]1=[O:7]\
         >>[N:1].O[C:2](=[O:3])[c:4][c:5][C:6](=[O:7])O",
        RateModel::Unscored,
    )
    .listed(0.75)
    // A primary amine on a CH2 or a CH carbon. An amine on a tertiary carbon
    // is not here, because no substitution makes its phthalimide. An α-amino
    // acid and its derivatives are also not here: they are starting
    // materials, and hydrazine can attack the C=O group.
    .retro(&["[NX3;H2;$(N[CX4;H1,H2;!$(CC=O)]):1]>>[N:1]1C(=O)c2ccccc2C1=O"])
    .needs(&[Need::Hydrazine])
    .reagents(&[Reagent::drawn("N2H4", "NN")])
    .solvent("EtOH")
    .conditions("EtOH, reflux"),
    // The amine that the phthalimide cleavage releases can attack an ester
    // of the same molecule and close a lactam. The score has no terms, so
    // the amine and the lactam have equal shares. In the patents the two are
    // about equally frequent (`docs/validation.md`).
    // The limit on the ring removes a pair of a nitrogen and the ester near
    // another phthalimide.
    NamedReaction::new(
        "phthalimide cleavage to a lactam",
        concat!(
            "([NX3;",
            near_an_ester!(),
            ":1]1[C:2](=[O:3])[c:4][c:5][C:6]1=[O:7].",
            ester_near!("N1C(=O)ccC1=O", 8, 9, 10, 11),
            ")",
            ">>[N:1][C:8]=[O:9].O[C:2](=[O:3])[c:4][c:5][C:6](=[O:7])O.[O:10][C:11]"
        ),
        RateModel::Unscored,
    )
    .ring(1, 8, &[5, 6])
    .needs(&[Need::Hydrazine])
    .reagents(&[Reagent::drawn("N2H4", "NN")])
    .solvent("EtOH")
    .conditions("EtOH, reflux"),
    // The alkene has a CH2 end and an aryl, a C=O or a C≡N group on the other
    // carbon. This group directs the new bond to the CH2 end. An alkene with
    // no such group is not in the pattern: the palladium can then leave at
    // another position, and the product is often another isomer.
    NamedReaction::new(
        "Heck reaction",
        "[c:1][Br,I:2].[CH2:3]=[CH1;$(C[$(C=O),$(C#N),c]):4]>>[c:1][C:3]=[C:4].[*:2]",
        RateModel::CrossCoupling { carbon: 1 },
    )
    .listed(0.83)
    .trans(3, 4)
    .retro(&[
        "[c:1]!@[CX3;H1:3]=[CX3;H1;$(CC(=O)[#6,#7,#8]),$(CC#N),$(Cc):4]\
         >>[c:1]Br.[C:3]=[C:4]",
    ])
    .needs(&[
        Need::MetalCatalyst(CatalystMetal::Palladium),
        Need::Base(Strength::Weak),
    ])
    // The insertion of the alkene is slower than the transfer of the group
    // of a boronic acid, an alkyne or an amine to palladium. The value gives
    // this order. It is an assumption, and it is not fitted.
    .reference_rate(-2.0)
    .reagents(&[
        Reagent::drawn("Pd(OAc)2", "CC(=O)[O-].CC(=O)[O-].[Pd+2]"),
        Reagent::drawn("Et3N", "CCN(CC)CC"),
    ])
    .solvent("DMF")
    .conditions("DMF, 100 °C"),
    NamedReaction::new(
        "aryl methyl ether cleavage",
        "[c:1][O:2][CH3:3]>>[c:1][O:2].[C:3]",
        RateModel::Unscored,
    )
    .listed(0.81)
    .needs(&[Need::EtherCleavage])
    // Aluminium chloride is also the Lewis acid of a Friedel–Crafts
    // reaction, which is faster. The value gives this order. It is an
    // assumption, and it is not fitted.
    .reference_rate(-3.0)
    .reagents(&[Reagent::drawn("BBr3", "BrB(Br)Br")])
    .solvent("CH2Cl2")
    .conditions("CH2Cl2, −78 °C to rt"),
    NamedReaction::new(
        "aromatic iodination by an N-iodo imide",
        concat!(
            "[cH;",
            "$(c1:a(-",
            strong_donor!(),
            "):a:a:a:a1),$(c1:a:a:a(-",
            strong_donor!(),
            "):a:a1),$(c1:a:a:a:a1):1].[I:2][$(N(C=O)C=O):3]>>[c:1]-[I:2].[*:3]"
        ),
        RateModel::AromaticSubstitution { carbon: 1 },
    )
    .listed(0.92)
    .solvent("DMF")
    .conditions("DMF or MeCN, rt"),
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
        let found = matched(
            pattern,
            &[
                "C[O-]",
                "CC(=O)[O-]",
                "[SH-]",
                "[N-]=[N+]=[N-]",
                "[C-]#N",
                "[Cl-]",
                "[Br-]",
                "[I-]",
            ],
        );
        assert_eq!(found.len(), 8);
        assert!(matched(pattern, &["[F-]", "CO", "CN", "[Na+]", "C[NH3+]"]).is_empty());
        // An organic azide has no charge.
        assert!(matched(pattern, &["[N-]=[N+]=NCc1ccccc1"]).is_empty());
    }

    #[test]
    fn the_oxygen_anion_of_a_nitro_group_or_an_acid_group_is_not_a_nucleophile() {
        let not_matched = [
            "C[N+](=O)[O-]",
            "[O-][n+]1ccccc1",
            "C[N+](C)(C)[O-]",
            "Cc1ccc(S(=O)(=O)[O-])cc1",
            "COP(=O)([O-])OC",
            "[NH3+]CC(=O)[O-]",
        ];
        assert_eq!(matched(anion!(1), &["Cc1ccc(S(=O)(=S)[O-])cc1"]).len(), 1);
        assert!(matched(anion!(1), &not_matched).is_empty());
    }
}
