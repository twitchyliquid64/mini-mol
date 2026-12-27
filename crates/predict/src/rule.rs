//! The [`Rule`] type: a template or a generator, with the reagents and
//! conditions that it needs.

use std::fmt;
use std::str::FromStr;

use mm_react::{
    CatalystMetal, Conditions, HydrideStrength, OxidantKind, ReagentRole, ReductantKind, Strength,
    Temperature,
};
use mm_rxn::{Reaction, Transform};
use thiserror::Error;

use crate::predict::Flask;
use crate::probability::Probability;
use crate::score::Term;

/// A reaction that [`predict`](crate::predict) can run. A rule has a name,
/// and the reagents and conditions that the reaction needs.
///
/// There are two kinds of rule. A [`Template`] edits the bonds of the atoms
/// that its patterns match. A [`Generator`] reads the whole flask and
/// states each reaction itself: the products of a combustion come from the
/// formula of the fuel, and the products of a precipitation come from a
/// table of solubilities, so no local pattern gives them.
// A rule set has about 70 rules, and each is made one time. The size of the
// larger variant therefore costs little, and a `Box` would add an
// indirection to each use of a template.
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone)]
pub enum Rule {
    /// A forward transform with a model of its rate.
    Template(Template),
    /// A function of the flask that returns reactions with their terms.
    Generator(Generator),
}

impl Rule {
    /// Returns the name of the reaction, for example `amide coupling`.
    pub fn name(&self) -> &'static str {
        match self {
            Rule::Template(template) => template.name,
            Rule::Generator(generator) => generator.name,
        }
    }

    /// Returns the reagents and the conditions that the reaction needs.
    pub fn requires(&self) -> &Requirements {
        match self {
            Rule::Template(template) => &template.requires,
            Rule::Generator(generator) => &generator.requires,
        }
    }

    /// Returns the probability that the recorded product of a patent
    /// reaction is one of the listed outcomes, if the first product of the
    /// flask is of this rule. Returns `None` for a generator rule, and for a
    /// template with no value ([`Template::with_listed`]).
    ///
    /// ```
    /// use mm_predict::RuleSet;
    ///
    /// let rules = RuleSet::standard();
    /// assert!(rules.by_name("amide coupling").unwrap().listed().is_some());
    /// assert!(rules.by_name("combustion").unwrap().listed().is_none());
    /// ```
    pub fn listed(&self) -> Option<Probability> {
        self.as_template().and_then(Template::listed)
    }

    /// Returns the template, or `None` if the rule is a generator.
    pub fn as_template(&self) -> Option<&Template> {
        match self {
            Rule::Template(template) => Some(template),
            Rule::Generator(_) => None,
        }
    }

    /// Returns the generator, or `None` if the rule is a template.
    pub fn as_generator(&self) -> Option<&Generator> {
        match self {
            Rule::Template(_) => None,
            Rule::Generator(generator) => Some(generator),
        }
    }
}

impl From<Template> for Rule {
    fn from(template: Template) -> Rule {
        Rule::Template(template)
    }
}

impl From<Generator> for Rule {
    fn from(generator: Generator) -> Rule {
        Rule::Generator(generator)
    }
}

/// A rule that is a forward transform, with the reagents and conditions
/// that the reaction needs, and the [`RateModel`] that gives the terms of
/// its score.
///
/// The transform states what is possible. It excludes only the sites that
/// the mechanism excludes. The score states what is likely.
#[derive(Debug, Clone)]
pub struct Template {
    name: &'static str,
    forward: Transform,
    requires: Requirements,
    rate: RateModel,
    kinetics: Kinetics,
    listed: Option<Probability>,
    conjugate_base: Option<u32>,
}

/// The rate and the equilibrium of the reaction of a rule on its reference
/// sites.
///
/// ```
/// use mm_predict::{Kinetics, RateModel};
///
/// // A new rule is as fast as the zero of the scale and goes to completion.
/// assert_eq!(Kinetics::NONE.reference_rate, 0.0);
/// assert_eq!(Kinetics::NONE.log_k, None);
/// assert!(Kinetics::activation_energy(RateModel::Slow) > 0.0);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Kinetics {
    /// The log₁₀ of the rate constant of the rule on its reference sites at
    /// 25 °C, relative to 10⁻³ L/(mol·s). The value 0 is the rate constant
    /// of a typical SN2 reaction of an amine with a primary alkyl bromide.
    /// Each outcome of a rule with a value that is not 0 has the term
    /// [`Factor::ReferenceRate`](crate::Factor::ReferenceRate) with this
    /// value.
    pub reference_rate: f64,
    /// A correction to the log₁₀ of the rate of the rule, in the same units
    /// as the reference rate. It is fitted to the recorded products of
    /// patent reactions, and it is 0 for a rule with too few reactions. It
    /// is not a measured rate. Each outcome of a rule with a value that is
    /// not 0 has the term
    /// [`Factor::FittedRate`](crate::Factor::FittedRate) with this value.
    pub fitted_rate: f64,
    /// The log₁₀ of the equilibrium constant K of the reaction, for amounts
    /// in moles in one litre, or `None` for a reaction that goes to
    /// completion. [`course`](crate::course) stops a reaction with a
    /// constant at its equilibrium. The score and the share do not use it.
    pub log_k: Option<f64>,
}

impl Kinetics {
    /// The reference rate 0, the fitted rate 0 and no equilibrium
    /// constant: the values of a rule that states none of them.
    pub const NONE: Kinetics = Kinetics {
        reference_rate: 0.0,
        fitted_rate: 0.0,
        log_k: None,
    };

    /// Returns a typical activation energy of a reaction with the rate
    /// model `model`, in kJ/mol.
    /// [`Factor::Temperature`](crate::Factor::Temperature) uses it.
    ///
    /// The value is 80 kJ/mol, and 90 kJ/mol for an elimination (E2, or
    /// the E1 dehydration of an alcohol). An elimination has a higher
    /// activation energy than the substitution that competes with it, so
    /// heat favours the elimination. The values are typical, and they are
    /// not fitted.
    pub fn activation_energy(model: RateModel) -> f64 {
        match model {
            RateModel::Elimination { .. } | RateModel::Dehydration { .. } => 90.0,
            _ => 80.0,
        }
    }
}

/// The reason that [`Template::new`] refuses a rule.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum RuleError {
    /// No atom of a reactant template has the class that [`RateModel`] names.
    #[error("no reactant template atom has the class {0}")]
    UnknownClass(u32),
}

impl Template {
    /// Creates a template rule.
    ///
    /// # Errors
    ///
    /// Returns [`RuleError::UnknownClass`] if a class that `rate` names is
    /// not the class of an atom of a reactant template of `forward`.
    pub fn new(
        name: &'static str,
        forward: Transform,
        requires: Requirements,
        rate: RateModel,
    ) -> Result<Template, RuleError> {
        let has_class = |class: u32| {
            forward.reactants().iter().any(|template| {
                template
                    .atoms()
                    .any(|atom| template.atom_class(atom) == Some(class))
            })
        };
        rate.classes()
            .into_iter()
            .find(|&class| !has_class(class))
            .map_or(Ok(()), |class| Err(RuleError::UnknownClass(class)))?;
        Ok(Template {
            name,
            forward,
            requires,
            rate,
            kinetics: Kinetics::NONE,
            listed: None,
            conjugate_base: None,
        })
    }

    /// Returns the rule with the atom of the class `class` as the atom
    /// that a base of the flask deprotonates before the reaction
    /// ([`conjugate_base`](Self::conjugate_base)).
    ///
    /// # Errors
    ///
    /// Returns [`RuleError::UnknownClass`] if `class` is not the class of
    /// an atom of a reactant template of the forward transform.
    pub fn with_conjugate_base(self, class: u32) -> Result<Template, RuleError> {
        let has_class = self.forward.reactants().iter().any(|template| {
            template
                .atoms()
                .any(|atom| template.atom_class(atom) == Some(class))
        });
        if has_class {
            Ok(Template {
                conjugate_base: Some(class),
                ..self
            })
        } else {
            Err(RuleError::UnknownClass(class))
        }
    }

    /// Returns the class of the atom that a base of the flask deprotonates
    /// before the reaction, or `None` if the reactants react as they are.
    ///
    /// The template of such a rule has the neutral reactant, and the
    /// conjugate base reacts. The score has the term
    /// [`Factor::Deprotonation`](crate::Factor::Deprotonation): the
    /// fraction of the reactant that the strongest base of the reagents
    /// deprotonates.
    ///
    /// ```
    /// use mm_predict::NamedReaction;
    ///
    /// let ether = NamedReaction::by_name("Williamson ether synthesis").unwrap();
    /// assert_eq!(ether.rule().conjugate_base(), Some(2));
    /// let amide = NamedReaction::by_name("amide coupling").unwrap();
    /// assert_eq!(amide.rule().conjugate_base(), None);
    /// ```
    pub fn conjugate_base(&self) -> Option<u32> {
        self.conjugate_base
    }

    /// Returns the rule with the reference rate, the fitted rate and the
    /// equilibrium constant of `kinetics`. A new rule has [`Kinetics::NONE`].
    #[must_use]
    pub fn with_kinetics(self, kinetics: Kinetics) -> Template {
        Template { kinetics, ..self }
    }

    /// Returns the rule with the listed probability `listed`
    /// ([`Rule::listed`]). A new rule has none.
    ///
    /// ```
    /// use mm_predict::{NamedReaction, Probability};
    ///
    /// let rule = NamedReaction::by_name("amide coupling").unwrap().rule();
    /// assert_eq!(rule.with_listed(None).listed(), None);
    /// ```
    #[must_use]
    pub fn with_listed(self, listed: Option<Probability>) -> Template {
        Template { listed, ..self }
    }

    /// Returns the listed probability of the rule ([`Rule::listed`]).
    ///
    /// ```
    /// use mm_predict::NamedReaction;
    ///
    /// let rule = NamedReaction::by_name("amide coupling").unwrap().rule();
    /// assert!(rule.listed().unwrap().value() > 0.5);
    /// ```
    pub fn listed(&self) -> Option<Probability> {
        self.listed
    }

    /// Returns the reference rate, the fitted rate and the equilibrium
    /// constant of the rule
    /// ([`with_kinetics`](Self::with_kinetics)).
    pub fn kinetics(&self) -> Kinetics {
        self.kinetics
    }

    /// Returns the name of the reaction, for example `amide coupling`.
    pub fn name(&self) -> &'static str {
        self.name
    }

    /// Returns the forward transform.
    pub fn forward(&self) -> &Transform {
        &self.forward
    }

    /// Returns the reagents and the conditions that the reaction needs.
    pub fn requires(&self) -> &Requirements {
        &self.requires
    }

    /// Returns the model of the rate: the terms of the score.
    pub fn rate_model(&self) -> RateModel {
        self.rate
    }
}

/// A rule that is a function of the whole flask.
///
/// The function returns each reaction that the molecules of the flask
/// give, with the terms of its score. It does not check the
/// [`Requirements`]: [`predict`](crate::predict) runs the function only if
/// the flask meets them. If the flask does not meet them and the function
/// returns a reaction, [`predict`](crate::predict) reports the rule in
/// [`Predicted::unmet`](crate::Predicted::unmet).
///
/// ```
/// use mm_predict::{Flask, Generated, Generator, PredictOptions, Requirements, RuleSet, predict};
/// use mm_rxn::{Reaction, Species};
///
/// // A generator that gives water from each flask.
/// fn water(_: &Flask<'_>) -> Vec<Generated> {
///     let water = mm_parse::smiles::molecule("O").unwrap();
///     let reaction = Reaction::new(Vec::new(), Vec::new(), vec![Species::unmapped(water)]);
///     vec![Generated {
///         reaction: reaction.unwrap(),
///         terms: Vec::new(),
///     }]
/// }
/// let rules: RuleSet = [Generator::new("water", Requirements::none(), water).into()]
///     .into_iter()
///     .collect();
/// let predicted = predict(&Flask::default(), &rules, PredictOptions::default());
/// assert_eq!(predicted.predictions[0].rule, "water");
/// ```
#[derive(Debug, Clone)]
pub struct Generator {
    name: &'static str,
    requires: Requirements,
    generate: fn(&Flask<'_>) -> Vec<Generated>,
}

impl Generator {
    /// Creates a generator rule with the function `generate`.
    pub fn new(
        name: &'static str,
        requires: Requirements,
        generate: fn(&Flask<'_>) -> Vec<Generated>,
    ) -> Generator {
        Generator {
            name,
            requires,
            generate,
        }
    }

    /// Returns the name of the reaction, for example `combustion`.
    pub fn name(&self) -> &'static str {
        self.name
    }

    /// Returns the reagents and the conditions that the reaction needs.
    pub fn requires(&self) -> &Requirements {
        &self.requires
    }

    /// Returns each reaction that the molecules of `flask` give. The
    /// [`Requirements`] are not checked.
    pub fn run(&self, flask: &Flask<'_>) -> Vec<Generated> {
        (self.generate)(flask)
    }
}

/// One reaction that a [`Generator`] returns.
#[derive(Debug, Clone, PartialEq)]
pub struct Generated {
    /// The reaction, with each product and each coefficient. A reactant is
    /// a molecule of the flask. The products include the ions that the
    /// reaction does not change: [`predict`](crate::predict) adds no
    /// spectator ion to the reaction of a generator.
    pub reaction: Reaction,
    /// The terms of the score.
    pub terms: Vec<Term>,
}

/// The model of the rate of a rule: the terms of its score.
///
/// Most variants are one kind of reaction, with the template atoms that
/// its terms use, as classes of the reactant templates. [`Self::Equilibrium`]
/// and [`Self::Slow`] have one fixed term, and [`Self::Unscored`] has no
/// model.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RateModel {
    /// A nucleophile atom forms the new bond, as in an amide coupling or a
    /// reductive amination. The terms are the strength of the nucleophile
    /// and the steric hindrance at it.
    Nucleophile {
        /// The class of the nucleophile atom.
        nucleophile: u32,
    },
    /// A nucleophile replaces the leaving group of a saturated carbon
    /// (SN2). The terms are the strength of the nucleophile, the steric
    /// hindrance at the carbon and the leaving group.
    Substitution {
        /// The class of the nucleophile atom.
        nucleophile: u32,
        /// The class of the carbon that has the leaving group.
        carbon: u32,
    },
    /// A base removes a hydrogen of a β carbon and the leaving group
    /// leaves (E2). The terms are the strength of the base, the
    /// substitution of the alkene, the geometry and the leaving group.
    Elimination {
        /// The class of the basic atom.
        base: u32,
        /// The class of the carbon that has the leaving group.
        carbon: u32,
        /// The class of the β carbon that loses the hydrogen.
        beta: u32,
    },
    /// An electrophile adds to a C=C, as a proton in the addition of HBr
    /// or the boron in a hydroboration. The terms are the strength of the π
    /// carbon that bonds to the electrophile, and the number of its
    /// substituents. Both put the electrophile on the less substituted
    /// carbon (Markovnikov's rule).
    Addition {
        /// The class of the carbon that bonds to the electrophile.
        carbon: u32,
    },
    /// An electrophile replaces the hydrogen of an aromatic carbon. The
    /// terms are the directing effects of the substituents of the ring,
    /// the steric hindrance of the ortho substituents and the π-site
    /// score of the carbon.
    AromaticSubstitution {
        /// The class of the aromatic carbon.
        carbon: u32,
    },
    /// A palladium catalyst couples the aromatic carbon of an aryl halide.
    /// The term is the halogen: the oxidative addition of an aryl iodide is
    /// faster than that of an aryl bromide.
    CrossCoupling {
        /// The class of the aromatic carbon that has the halogen.
        carbon: u32,
    },
    /// A hydride adds to the carbon of a C=O. The term is the strength of
    /// the carbon as an electrophile.
    Reduction {
        /// The class of the carbon of the C=O.
        carbon: u32,
    },
    /// An acid removes the OH of an alcohol and a hydrogen of a β carbon,
    /// and a C=C forms (E1). The terms are the substitution of the carbon
    /// that has the OH, which sets the stability of the carbocation, and
    /// the substitution of the alkene (Zaitsev's rule).
    Dehydration {
        /// The class of the carbon that has the OH.
        carbon: u32,
        /// The class of the β carbon that loses the hydrogen.
        beta: u32,
    },
    /// A substitution through a carbocation (SN1): the leaving group
    /// leaves from the carbon first, and the nucleophile bonds to the
    /// carbocation. The terms are the stability of the carbocation and the
    /// leaving group. The nucleophile has no term, because it is not in
    /// the slow step.
    Ionisation {
        /// The class of the carbon that the leaving group leaves from.
        carbon: u32,
    },
    /// A halogen atom replaces a hydrogen of a saturated carbon by a
    /// radical chain. The terms are the stability of the radical and the
    /// number of hydrogens on the carbon. The rule needs
    /// [`Condition::Light`] to start the chain.
    RadicalSubstitution {
        /// The class of the saturated carbon.
        carbon: u32,
        /// The class of the halogen atom that bonds to the carbon.
        halogen: u32,
    },
    /// A nucleophile replaces a halogen of an aromatic carbon whose ring
    /// is poor in electrons (SNAr). The terms are the strength of the
    /// nucleophile and the groups of the ring that activate the carbon.
    AromaticNucleophile {
        /// The class of the nucleophile atom.
        nucleophile: u32,
        /// The class of the aromatic carbon.
        carbon: u32,
    },
    /// A reaction that is a fast equilibrium, such as the formation of an
    /// imine. The term is the fixed term of a fast equilibrium.
    Equilibrium,
    /// A reaction that is slow even in a heated flask, such as the
    /// hydrolysis of a nitrile or an amide. The term is a fixed estimate of
    /// its rate. The rule also needs [`Condition::Heat`].
    Slow,
    /// An acid gives a hydrogen to a base of another molecule. The terms
    /// are the difference between the pKa values and a fixed term for a
    /// fast equilibrium. The score rejects an outcome in which an atom is
    /// not an acid or a base of [`mm_react::acidity`], or in which the
    /// hydrogen goes to the stronger acid.
    ProtonTransfer {
        /// The class of the atom that loses the hydrogen.
        acid: u32,
        /// The class of the atom that gains the hydrogen.
        base: u32,
    },
    /// The score has no terms, so each outcome of the rule has the score
    /// 0. A click reaction or a deprotection has no model of its rate
    /// yet.
    Unscored,
}

impl RateModel {
    /// Returns the classes that the variant names.
    pub fn classes(self) -> Vec<u32> {
        match self {
            RateModel::Nucleophile { nucleophile } => vec![nucleophile],
            RateModel::Substitution {
                nucleophile,
                carbon,
            }
            | RateModel::AromaticNucleophile {
                nucleophile,
                carbon,
            } => vec![nucleophile, carbon],
            RateModel::Elimination { base, carbon, beta } => vec![base, carbon, beta],
            RateModel::ProtonTransfer { acid, base } => vec![acid, base],
            RateModel::Dehydration { carbon, beta } => vec![carbon, beta],
            RateModel::RadicalSubstitution { carbon, halogen } => vec![carbon, halogen],
            RateModel::Addition { carbon }
            | RateModel::Ionisation { carbon }
            | RateModel::AromaticSubstitution { carbon }
            | RateModel::CrossCoupling { carbon }
            | RateModel::Reduction { carbon } => vec![carbon],
            RateModel::Equilibrium | RateModel::Slow | RateModel::Unscored => Vec::new(),
        }
    }

    /// Returns the classes of the atoms that are the site of the reaction
    /// in the molecules. Two outcomes with equal reactions and different
    /// atoms of these classes are reactions at equivalent sites, and
    /// [`Factor::EquivalentSites`](crate::Factor::EquivalentSites) counts
    /// them.
    ///
    /// The halogen of a radical halogenation is not a site: the two atoms
    /// of Br₂ do not make the reaction two times as fast as the reference
    /// reaction, which also has Br₂. A proton transfer has no sites,
    /// because its score is not a rate.
    pub fn site_classes(self) -> Vec<u32> {
        match self {
            RateModel::RadicalSubstitution { carbon, .. } => vec![carbon],
            RateModel::ProtonTransfer { .. } => Vec::new(),
            other => other.classes(),
        }
    }
}

/// The reagents and the conditions that a rule needs. A rule runs only if
/// each need is met by a role of a reagent of the flask, and the flask has
/// each condition.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Requirements {
    /// The needs, each met by a role of one reagent.
    pub reagents: Vec<Need>,
    /// The conditions that the flask must meet.
    pub conditions: Vec<Condition>,
}

impl Requirements {
    /// Returns the requirements of a rule that needs no reagent and no
    /// condition.
    pub fn none() -> Requirements {
        Requirements::default()
    }

    /// Returns `true` if each need is met by one of `roles`, and
    /// `conditions` meet each condition.
    pub fn met_by(&self, roles: &[ReagentRole], conditions: &Conditions) -> bool {
        self.unmet_needs(roles).next().is_none()
            && self.missing_conditions(conditions).next().is_none()
    }

    /// Returns the needs that no role of `roles` meets.
    pub fn unmet_needs<'a>(&'a self, roles: &'a [ReagentRole]) -> impl Iterator<Item = Need> + 'a {
        self.reagents
            .iter()
            .copied()
            .filter(|need| !roles.iter().any(|&role| need.met_by(role)))
    }

    /// Returns the conditions that `conditions` do not meet.
    pub fn missing_conditions<'a>(
        &'a self,
        conditions: &'a Conditions,
    ) -> impl Iterator<Item = Condition> + 'a {
        self.conditions
            .iter()
            .copied()
            .filter(|condition| !condition.met_by(conditions))
    }
}

/// A condition that a rule needs, and that the [`Conditions`] of a flask
/// meet or do not meet.
///
/// A condition is a gate, not a term of the score: a rule that needs a
/// condition does not run without it. Ignition is not heat: a heated flask
/// does not burn, and a rule that needs heat does not run in a flask that
/// is only ignited.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Condition {
    /// The flask is heated ([`Temperature::Heated`]), for example at
    /// reflux. The hydrolysis of a nitrile or an amide and the dehydration
    /// of an alcohol need it.
    Heat,
    /// Light irradiates the flask ([`Conditions::light`]). A radical
    /// halogenation needs it to start the chain.
    Light,
    /// A flame or a spark ignites the mixture ([`Conditions::ignition`]).
    /// A combustion needs it.
    Ignition,
}

impl Condition {
    /// All the conditions.
    pub const ALL: [Condition; 3] = [Condition::Heat, Condition::Light, Condition::Ignition];

    /// Returns the name of the condition: `heat`, `light` or `ignition`.
    pub const fn name(self) -> &'static str {
        match self {
            Condition::Heat => "heat",
            Condition::Light => "light",
            Condition::Ignition => "ignition",
        }
    }

    /// Returns `true` if `conditions` meet the condition.
    pub fn met_by(self, conditions: &Conditions) -> bool {
        match self {
            Condition::Heat => conditions.temperature >= Temperature::Heated,
            Condition::Light => conditions.light,
            Condition::Ignition => conditions.ignition,
        }
    }

    /// Returns `conditions` changed so that they meet the condition.
    pub fn added_to(self, conditions: Conditions) -> Conditions {
        match self {
            Condition::Heat => Conditions {
                temperature: conditions.temperature.max(Temperature::Heated),
                ..conditions
            },
            Condition::Light => Conditions {
                light: true,
                ..conditions
            },
            Condition::Ignition => Conditions {
                ignition: true,
                ..conditions
            },
        }
    }
}

impl fmt::Display for Condition {
    /// Writes the name of the condition.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// The error of [`Condition::from_str`]: the text is not the name of a
/// condition.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("{0:?} is not a condition: use heat, light or ignition")]
pub struct UnknownCondition(pub String);

impl FromStr for Condition {
    type Err = UnknownCondition;

    /// Reads the name of a condition: `heat`, `light` or `ignition`.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownCondition`] if `text` is not one of the names.
    fn from_str(text: &str) -> Result<Condition, UnknownCondition> {
        Condition::ALL
            .into_iter()
            .find(|condition| condition.name() == text)
            .ok_or_else(|| UnknownCondition(text.to_owned()))
    }
}

/// A reagent role that a rule needs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Need {
    /// A base of at least this strength.
    Base(Strength),
    /// A Brønsted acid of at least this strength.
    BronstedAcid(Strength),
    /// A nucleophile of at least this strength.
    Nucleophile(Strength),
    /// The hydroxide ion ([`ReagentRole::Hydroxide`]). An alkoxide and an
    /// organolithium do not meet this need.
    Hydroxide,
    /// A hydride donor of at least this strength.
    HydrideDonor(HydrideStrength),
    /// A reductant of this kind that is not a hydride donor.
    Reductant(ReductantKind),
    /// An oxidant of this kind.
    Oxidant(OxidantKind),
    /// An oxidant that oxidises a secondary alcohol to a ketone: a mild or
    /// a strong oxidant.
    AlcoholOxidant,
    /// A Lewis acid, such as AlCl₃ or FeBr₃.
    LewisAcid,
    /// A coupling agent that activates a carboxylic acid, such as HATU or
    /// EDC.
    CouplingAgent,
    /// A radical initiator, such as AIBN or benzoyl peroxide.
    RadicalInitiator,
    /// An ester or an amide of azodicarboxylic acid, such as DEAD or DIAD.
    Azodicarboxylate,
    /// Hydrazine or an alkylhydrazine.
    Hydrazine,
    /// A reagent that cleaves an alkyl aryl ether, such as BBr₃.
    EtherCleavage,
    /// A catalyst with this metal.
    MetalCatalyst(CatalystMetal),
}

impl fmt::Display for Need {
    /// Writes the need for a user, for example `a strong base`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // The words before the noun for each lowest strength. A weak
        // need accepts every strength.
        let least = |strength: Strength| match strength {
            Strength::Weak => "",
            Strength::Moderate => "moderate or strong ",
            Strength::Strong => "strong ",
        };
        let least_hydride = |strength: HydrideStrength| match strength {
            HydrideStrength::Weak => "",
            HydrideStrength::Moderate => "moderate or strong ",
            HydrideStrength::Strong => "strong ",
        };
        match self {
            Need::Base(strength) => write!(f, "a {}base", least(*strength)),
            Need::BronstedAcid(strength) => write!(f, "a {}Brønsted acid", least(*strength)),
            Need::Nucleophile(strength) => write!(f, "a {}nucleophile", least(*strength)),
            Need::Hydroxide => write!(f, "hydroxide"),
            Need::HydrideDonor(strength) => {
                write!(f, "a {}hydride donor", least_hydride(*strength))
            }
            Need::Reductant(kind) => write!(f, "a reductant of the kind {}", kind.name()),
            Need::Oxidant(kind) => write!(f, "an oxidant of the kind {}", kind.name()),
            Need::AlcoholOxidant => write!(f, "a mild or strong oxidant"),
            Need::LewisAcid => write!(f, "a Lewis acid"),
            Need::CouplingAgent => write!(f, "a coupling agent"),
            Need::RadicalInitiator => write!(f, "a radical initiator"),
            Need::Azodicarboxylate => write!(f, "an azodicarboxylate"),
            Need::Hydrazine => write!(f, "hydrazine"),
            Need::EtherCleavage => write!(f, "a reagent that cleaves an ether"),
            Need::MetalCatalyst(metal) => write!(f, "a {} catalyst", metal.name()),
        }
    }
}

impl Need {
    /// Returns `true` if `role` meets the need.
    pub fn met_by(self, role: ReagentRole) -> bool {
        match (self, role) {
            (Need::Base(least), ReagentRole::Base { strength, .. })
            | (Need::BronstedAcid(least), ReagentRole::BronstedAcid { strength }) => {
                strength >= least
            }
            (Need::Nucleophile(least), ReagentRole::Nucleophile { strength, .. }) => {
                strength >= least
            }
            (Need::HydrideDonor(least), ReagentRole::HydrideDonor(strength)) => strength >= least,
            (Need::Reductant(kind), ReagentRole::Reductant(given)) => kind == given,
            (Need::Oxidant(kind), ReagentRole::Oxidant(given)) => kind == given,
            (Need::AlcoholOxidant, ReagentRole::Oxidant(given)) => {
                matches!(given, OxidantKind::Mild | OxidantKind::Strong)
            }
            // A deoxyhalogenation reagent, such as thionyl chloride, makes
            // the acid chloride in the flask, and the acid chloride reacts
            // with the amine or the alcohol. So it activates the acid as a
            // coupling agent does.
            (Need::LewisAcid, ReagentRole::LewisAcid)
            | (Need::Hydroxide, ReagentRole::Hydroxide)
            | (Need::RadicalInitiator, ReagentRole::RadicalInitiator)
            | (Need::Azodicarboxylate, ReagentRole::Azodicarboxylate)
            | (Need::Hydrazine, ReagentRole::Hydrazine)
            | (Need::EtherCleavage, ReagentRole::EtherCleavage)
            | (Need::CouplingAgent, ReagentRole::CouplingAgent | ReagentRole::Deoxyhalogenation) => {
                true
            }
            (Need::MetalCatalyst(metal), ReagentRole::MetalCatalyst(given)) => metal == given,
            _ => false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mm_react::{Hardness, Strength};

    #[test]
    fn a_rule_must_name_classes_of_its_templates() {
        let forward = Transform::parse("[C:1](=O)[OH].[N:3]>>[C:1](=O)[N:3]").unwrap();
        let rate = RateModel::Nucleophile { nucleophile: 7 };
        assert_eq!(
            Template::new("test", forward, Requirements::none(), rate).unwrap_err(),
            RuleError::UnknownClass(7)
        );
    }

    #[test]
    fn a_stronger_hydride_donor_meets_a_need_for_a_weaker_one() {
        let need = Requirements {
            reagents: vec![Need::HydrideDonor(HydrideStrength::Moderate)],
            ..Requirements::none()
        };
        assert!(need.met_by(
            &[ReagentRole::HydrideDonor(HydrideStrength::Strong)],
            &Conditions::default()
        ));
        assert!(!need.met_by(
            &[ReagentRole::HydrideDonor(HydrideStrength::Weak)],
            &Conditions::default()
        ));
        assert!(!need.met_by(&[], &Conditions::default()));
    }

    #[test]
    fn no_requirements_are_always_met() {
        assert!(Requirements::none().met_by(&[], &Conditions::default()));
        let base = ReagentRole::Base {
            strength: Strength::Strong,
            bulky: false,
        };
        assert!(
            Requirements {
                reagents: vec![Need::Base(Strength::Moderate)],
                ..Requirements::none()
            }
            .met_by(&[base], &Conditions::default())
        );
    }

    #[test]
    fn a_base_need_is_met_by_a_base_of_at_least_its_strength() {
        let base = |strength| ReagentRole::Base {
            strength,
            bulky: false,
        };
        let need = Need::Base(Strength::Moderate);
        assert!(need.met_by(base(Strength::Moderate)));
        assert!(need.met_by(base(Strength::Strong)));
        assert!(!need.met_by(base(Strength::Weak)));
    }

    #[test]
    fn a_bronsted_acid_need_is_met_by_an_acid_of_at_least_its_strength() {
        let acid = |strength| ReagentRole::BronstedAcid { strength };
        let need = Need::BronstedAcid(Strength::Strong);
        assert!(need.met_by(acid(Strength::Strong)));
        assert!(!need.met_by(acid(Strength::Moderate)));
    }

    #[test]
    fn a_nucleophile_need_is_met_by_a_nucleophile_of_at_least_its_strength() {
        let nucleophile = |strength| ReagentRole::Nucleophile {
            strength,
            hardness: Hardness::Hard,
        };
        let need = Need::Nucleophile(Strength::Strong);
        assert!(need.met_by(nucleophile(Strength::Strong)));
        assert!(!need.met_by(nucleophile(Strength::Moderate)));
    }

    #[test]
    fn a_hydroxide_need_is_not_met_by_another_nucleophile() {
        let need = Need::Hydroxide;
        assert!(need.met_by(ReagentRole::Hydroxide));
        assert!(!need.met_by(ReagentRole::Nucleophile {
            strength: Strength::Strong,
            hardness: Hardness::Hard,
        }));
        assert_eq!(need.to_string(), "hydroxide");
    }

    #[test]
    fn a_reductant_need_is_met_only_by_the_same_kind() {
        let need = Need::Reductant(ReductantKind::Hydrogenation);
        assert!(need.met_by(ReagentRole::Reductant(ReductantKind::Hydrogenation)));
        assert!(!need.met_by(ReagentRole::Reductant(ReductantKind::DissolvingMetal)));
    }

    #[test]
    fn a_need_is_not_met_by_a_role_of_another_kind() {
        let strong_base = ReagentRole::Base {
            strength: Strength::Strong,
            bulky: false,
        };
        assert!(!Need::Nucleophile(Strength::Weak).met_by(strong_base));
        assert!(!Need::BronstedAcid(Strength::Weak).met_by(strong_base));
        assert!(
            !Need::HydrideDonor(HydrideStrength::Weak)
                .met_by(ReagentRole::Reductant(ReductantKind::Hydrogenation))
        );
        assert!(
            !Need::Reductant(ReductantKind::Hydrogenation)
                .met_by(ReagentRole::HydrideDonor(HydrideStrength::Strong))
        );
    }

    #[test]
    fn each_need_must_be_met_by_some_role() {
        let requires = Requirements {
            reagents: vec![
                Need::Base(Strength::Strong),
                Need::Nucleophile(Strength::Strong),
            ],
            ..Requirements::none()
        };
        let base = ReagentRole::Base {
            strength: Strength::Strong,
            bulky: false,
        };
        let nucleophile = ReagentRole::Nucleophile {
            strength: Strength::Strong,
            hardness: Hardness::Hard,
        };
        assert!(requires.met_by(&[base, nucleophile], &Conditions::default()));
        assert!(!requires.met_by(&[base], &Conditions::default()));
    }

    #[test]
    fn a_rule_that_needs_a_condition_runs_only_with_it() {
        let requires = Requirements {
            conditions: vec![Condition::Light],
            ..Requirements::none()
        };
        let heated = Condition::Heat.added_to(Conditions::default());
        assert!(!requires.met_by(&[], &Conditions::default()));
        assert!(!requires.met_by(&[], &heated));
        assert!(requires.met_by(&[], &Condition::Light.added_to(heated)));
    }

    #[test]
    fn heat_is_met_only_by_a_heated_flask() {
        let at = |temperature| Conditions {
            temperature,
            ..Conditions::default()
        };
        assert!(Condition::Heat.met_by(&at(Temperature::Heated)));
        assert!(!Condition::Heat.met_by(&at(Temperature::Ambient)));
        assert!(!Condition::Heat.met_by(&at(Temperature::Cold)));
    }

    #[test]
    fn ignition_and_heat_are_separate_conditions() {
        let ignited = Condition::Ignition.added_to(Conditions::default());
        assert!(Condition::Ignition.met_by(&ignited));
        assert!(!Condition::Heat.met_by(&ignited));
        let heated = Condition::Heat.added_to(Conditions::default());
        assert!(!Condition::Ignition.met_by(&heated));
    }

    #[test]
    fn a_condition_reads_its_own_name() {
        for condition in Condition::ALL {
            assert_eq!(condition.name().parse(), Ok(condition));
        }
        assert!("cold".parse::<Condition>().is_err());
    }
}
