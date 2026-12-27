//! Reaction prediction: the possible products of a flask, in order of
//! likelihood, each with the reasons for its position.
//!
//! A [`Rule`] is a [`Template`] or a [`Generator`]. A template is a forward
//! [`Transform`](mm_rxn::Transform), the reagents and conditions that the
//! reaction needs, and the [`RateModel`] that gives the terms of its
//! score. A generator is a function of the whole flask that returns
//! reactions with their terms. [`predict`] runs each rule whose reagents
//! and conditions are in the [`Flask`]. A template can use the molecules
//! of the flask in any order. [`predict`] scores each outcome with the
//! facts of [`mm_react`], and returns the outcomes in order of share. Its
//! result, [`Predicted`], also lists the rules that give a reaction of the
//! molecules but need a reagent or a condition that the flask does not
//! have, and the reagents with no role. A molecule given as a reagent, or
//! a reagent given as a molecule, therefore shows in the result.
//!
//! # The score
//!
//! The score of an outcome is an estimate of the log₁₀ of its relative
//! rate. It is a sum of [`Term`]s, so each prediction states its reasons.
//!
//! Two outcomes compete if they use a common molecule of the flask. A
//! [`Competition`] is a set of outcomes that this relation joins, directly
//! or through other outcomes. The share of an outcome is
//! `10^score / Σ 10^score` over the outcomes of its competition. Two
//! outcomes in different competitions both happen in full: zinc with
//! hydrochloric acid, and propane with oxygen, in one flask.
//!
//! The share is not a yield. It is a fraction among the outcomes of one
//! competition. A share of 1 means that no other outcome uses a molecule
//! of the outcome, not that the reaction is complete or that no side
//! reaction occurs.
//!
//! [`Predicted::claim`] returns the first product only if its share is at
//! least [`Share::AMBIGUOUS`] and its probability is at least
//! [`Probability::LEAST_CLAIM`]. A flask with two products of nearly equal
//! share gives no claim: no prediction is better than a wrong one. The
//! precision of the claims on a held-out sample of USPTO reactions is in
//! `docs/validation.md`.
//!
//! All rules have one scale. Each term is 0 at a reference site, for
//! example the nitrogen of propylamine for a nucleophile and the C=O of
//! acetone with sodium borohydride for a reduction. A rule on its
//! reference sites, with its usual reagents, therefore has the score 0,
//! plus the reference rate and the fitted rate of the rule.
//!
//! The reference rate ([`Factor::ReferenceRate`]) is the log₁₀ of the rate
//! constant of the reference reaction of the rule, relative to
//! 10⁻³ L/(mol·s). A rule has a reference rate only if a measured value
//! is known: the acylations, the amide coupling, the addition of a halogen
//! to an alkene, the reactions of a Grignard reagent and the SN1
//! substitution. Each other rule has the reference rate 0: the model
//! treats their reference reactions as equally fast. This is an
//! assumption, and it is the least certain part of a comparison between
//! two rules.
//!
//! The fitted rate ([`Factor::FittedRate`]) corrects this assumption. A
//! share is the probability of a multinomial logit model, so one constant
//! for each rule can be fitted by maximum likelihood to the recorded
//! products of patent reactions. A rule has a fitted rate only if 20 or more
//! reactions of the fit file compare it with another rule, and if the value
//! does not contradict a textbook result. `tests/fit.rs` makes the fit, and
//! `tests/data/uspto_fit.txt` has the values.
//!
//! Four terms apply to the outcomes of each template rule:
//!
//! - [`Factor::EquivalentSites`]: log₁₀ of the number of equivalent sites
//!   that give the same product. Benzene has six equivalent hydrogens, and
//!   the two ortho positions of toluene count twice against the one para
//!   position.
//! - [`Factor::ReferenceRate`]: the reference rate of the rule, if it is
//!   not 0.
//! - [`Factor::FittedRate`]: the fitted rate of the rule, if it is not 0.
//! - [`Factor::Temperature`]: in a cold or a heated flask, the change of
//!   the rate from 25 °C with a typical activation energy. An elimination
//!   has a higher activation energy than a substitution, so heat favours
//!   the elimination.
//!
//! - The nucleophile term is the estimate of Mayr's N that the site score
//!   of [`mm_react::reactive_sites`] gives, times a typical sensitivity
//!   (0.6), relative to the nitrogen of propylamine.
//! - The steric term uses the substitution of each saturated carbon bonded
//!   to the nucleophile. It separates the two nitrogens of
//!   1,2-diaminopropane, which have the same site score.
//!
//! The [`RateModel`] of a rule selects its terms. Each [`Factor`] states how
//! its term is calculated. The other terms are:
//!
//! - a π-site term and a substitution term for an addition to a C=C. Both
//!   put the electrophile on the less substituted carbon (Markovnikov's
//!   rule). The substitution term orders the two carbons when
//!   [`mm_react::reactive_sites`] gives them the same score. In a
//!   hydroboration the electrophile is the boron, so the same terms give
//!   the anti-Markovnikov product;
//! - for a palladium-catalysed cross-coupling, the halogen of the aryl
//!   halide: an aryl iodide reacts before an aryl bromide;
//! - for an electrophilic aromatic substitution, the directing effects of
//!   the substituents of [`mm_react::substituents`] and of a ring nitrogen,
//!   a steric term for each ortho substituent, and the π-site score. The
//!   values give the measured isomer ratios of the nitrations of
//!   `tests/data/selectivity.tsv`;
//! - for SN2, the nucleophile term, the steric hindrance at the carbon
//!   (with a term for branches on the next carbon), a term for an adjacent
//!   π system ([`Factor::AdjacentPi`]: an allylic or benzylic carbon, or a
//!   carbon next to a C=O) and the leaving group. A halide ion substitutes
//!   only a sulfonate or a lighter halide (the Finkelstein reaction). The
//!   substitution inverts the chirality of the carbon;
//! - for a nucleophilic aromatic substitution (SNAr), the nucleophile term
//!   and the ring activation ([`Factor::RingActivation`]): −6, and 2 more
//!   for each ring nitrogen or electron-poor group ortho or para to the
//!   carbon. With one activating group, an SNAr is therefore after an
//!   acylation or an SN2 reaction of the same amine. The fitted rate of
//!   the rule makes the difference smaller;
//! - for SN1, the stability of the carbocation and the leaving group. The
//!   substitution removes the chirality of the carbon;
//! - for E2, a base term (the nucleophile term minus 1), the leaving
//!   group, the substitution of the alkene (Zaitsev's rule, or Hofmann's
//!   rule for a bulky base) and whether a β hydrogen can be
//!   anti-periplanar;
//! - for a reduction, the electrophile score of the carbon of the C=O,
//!   and a term for a strong hydride donor such as LiAlH₄. The term gives
//!   the reduction of ethyl acetate with LiAlH₄ the score 0;
//! - for an alcohol dehydration (E1), the stability of the carbocation
//!   and the substitution of the alkene (Zaitsev's rule);
//! - for a radical halogenation, the stability of the radical for the
//!   halogen and the number of hydrogens on the carbon;
//! - for an imine formation, the fixed term of −10 for a fast equilibrium,
//!   as for a proton transfer;
//! - for the hydrolysis of a nitrile or an amide, a fixed term of −6: the
//!   reaction is slow even at reflux;
//! - for a proton transfer, the difference between the pKa values of
//!   [`mm_react::acidity`], and a fixed term of −10 for a fast
//!   equilibrium. By the Curtin–Hammett principle, a slower reaction that
//!   does not go back decides the product. A proton transfer is therefore
//!   first only when no other rule applies to the flask.
//!
//! The generator rules for inorganic reactions use the same scale. A
//! redox reaction in water has a term from the standard potentials
//! ([`Factor::CellPotential`]), and a precipitation has a term from the
//! solubility product ([`Factor::Solubility`]). The reaction of an acid
//! with a hydroxide, an oxide, a carbonate or a sulfite has the term
//! [`Factor::PkaDifference`]. Each is a driving force: 0.1 times a log₁₀
//! of an equilibrium constant or of a ratio. The weight 0.1 is an
//! assumption: the rate of a very favourable reaction depends little on
//! its driving force, but a more favourable reaction is still first. So
//! zinc reduces Ag⁺ before Cu²⁺. A reaction that is not favourable has no
//! outcome. Each also has a fixed term for a fast reaction in water:
//! [`Factor::IonicReaction`] of +8 if no reactant is a solid, and
//! [`Factor::SurfaceReaction`] of +4 if a reactant is a solid, such as a
//! metal or calcium carbonate. Ions in water combine about 10 orders of
//! magnitude faster than the reference reactions of the templates, and the
//! area of a solid limits the rate of its reaction. So a neutralisation
//! comes before an SN2 reaction, and an acid neutralises a dissolved base
//! before it dissolves a metal. The two values are assumptions, and they
//! are not fitted. A combustion and the reaction of a metal with oxygen
//! have [`Factor::NoRateModel`]. An incomplete combustion has the fixed
//! term [`Factor::IncompleteCombustion`] of −1.
//!
//! An acid for these rules has a pKa below 5. It can be a molecule, such
//! as `Cl`, or a hydrogen ion and an anion, such as `[H+].[Cl-]`. A strong
//! acid is in water as its ions, so it also gives a precipitate with a
//! salt: barium chloride and sulfuric acid give barium sulfate.
//!
//! A rule with [`RateModel::Unscored`] has no model of its rate. Its
//! outcomes have the term [`Factor::NoRateModel`] with the value 0: before
//! its reference rate and its fitted rate, the rule is as fast as the
//! reference reaction of a scored rule. The term shows this assumption in
//! the reasons of the prediction.
//!
//! The values of the terms give the textbook order of the cases in
//! `tests/data/cases.tsv`. The terms of the aromatic substitution, of the
//! SN2 substitution and of the radical halogenation are fitted to the
//! measured ratios of `tests/data/selectivity.tsv`. The fitted rates are
//! fitted to patent reactions. The other values are not fitted. `tests/uspto.rs` measures them on a sample of reactions
//! from patents, and `tests/nucleophiles.rs` compares the nucleophile term
//! with measured relative rates.
//!
//! # The probability
//!
//! [`Predicted::probability`] is the probability that a prediction has the
//! recorded product of a patent reaction with the same flask. It is the
//! share times [`Competition::listed`], the probability that the recorded
//! product is one of the listed outcomes. [`Competition::unlisted`] is the
//! rest: the probability of a side reaction or of a further reaction that no
//! rule gives. The listed probability is a fraction of the reactions of
//! `tests/data/uspto_fit.tsv` for the rule of the first product. A rule
//! with fewer than 20 reactions has no value, because no value is better
//! than an uncertain one.
//!
//! The probability has these limits:
//!
//! - A patent records one product, and only a reaction that worked. The
//!   probability is that of the recorded product of a patent. It is not a
//!   yield, and it is too high for a flask that a chemist would not run.
//! - A probability below 0.4 is about 0.1 too high. On the held-out
//!   reactions, the predictions from 0.2 to 0.4 have the mean probability
//!   0.35, and 0.24 of them are right. Above 0.6, the two values agree
//!   within 0.01.
//! - The fit changes only the weights of the listed outcomes. It adds no
//!   outcome.
//! - The generator rules (redox, precipitation, acid-base, combustion) and
//!   the equilibria have no probability. Nine rules with sufficient
//!   reactions have no fitted rate, because a fitted value contradicts a
//!   textbook result.
//!
//! # The course of a flask
//!
//! [`predict`] gives one step and has no amounts. [`course`] follows a
//! [`Mixture`], in which each molecule has an [`Amount`], through rounds of
//! [`predict`]. In each round, the outcomes of a competition share the
//! material by their shares until one reactant is used up. A gas that
//! forms leaves the flask, and a salt in water is in the mixture as its
//! ions. A reaction with an equilibrium constant ([`Prediction::log_k`]),
//! such as a Fischer esterification, stops at its equilibrium. The rounds
//! repeat until nothing more reacts. The result,
//! [`Course`], has each round and the contents at the end, with their
//! amounts. The documentation of [`course`] states the rules and the
//! limits.
//!
//! # Conditions
//!
//! A [`Flask`] has the [`Conditions`](mm_react::Conditions) of
//! [`mm_react`]: the solvent, the temperature, light and ignition. A rule
//! can need a [`Condition`]: heat, light or ignition. A condition is a
//! gate and not a term of the score: a rule that needs it does not run
//! without it. A radical halogenation needs light. An alcohol dehydration
//! and the hydrolysis of a nitrile or an amide need heat. A rule that
//! needs a condition that the flask does not meet is in
//! [`Predicted::unmet`].
//!
//! # The solvent
//!
//! The solvent of a flask ([`Flask::solvent`]) is the solvent of the
//! conditions, or the one reagent that is a solvent of the table of
//! [`mm_react::Solvent`]. A flask with no solvent has no solvent term, and
//! its predictions do not depend on this section. The model assumes no
//! solvent: only the inorganic rules assume water.
//!
//! A solvent is a molecule with measured properties, and not a class. The
//! term [`Factor::Solvent`] uses them:
//!
//! - An SN2 substitution, a nucleophilic aromatic substitution or an E2
//!   elimination by an anion: Mayr's N of the anion changes with the
//!   Kamlet–Taft α of the solvent, its strength as a donor of hydrogen
//!   bonds. Only the chloride ion, the oxygen of a hydroxide, an alkoxide
//!   or a phenoxide ion, and the azide ion have measured values of N in a
//!   protic and an aprotic solvent. Another anion has no term. The base of
//!   an elimination has the term of the nucleophile, so the solvent does
//!   not change the ratio of the two reactions of one anion.
//! - An SN1 substitution: the Grunwald–Winstein Y of the solvent. Only
//!   water, methanol, ethanol and acetic acid have a value.
//!
//! `tests/solvents.rs` compares the term with measured rates in two
//! solvents. The term does not include the polarity of the solvent, so the
//! rate of an azide ion in water is 1.5 orders of magnitude too low.
//!
//! A template rule can consume the solvent of the conditions, as it
//! consumes a molecule. An outcome that does has the term
//! [`Factor::SolventExcess`], and it competes with the other outcomes of
//! its molecules: the hydrolysis of an acyl chloride in water competes
//! with its reaction with an amine. No list states the reactions that fail
//! in a solvent. A reaction fails in a solvent if a reaction with the
//! solvent is faster. The limits are:
//!
//! - A solvent among the reagents is not consumed, because a reagent is
//!   not consumed. On the patent reactions, rules that consume such a
//!   solvent make more wrong claims than right claims: the solvent is
//!   often the water of the work-up.
//! - A reagent can be lost to the solvent of the conditions
//!   ([`Prediction::lost_reagent`]). The rules run on the reagent and the
//!   solvent, and such an outcome is a competition by itself, after the
//!   other predictions. Only the loss of a borohydride ion to methanol and
//!   to ethanol has a rule, with the measured rates of Davis and Gottbrath
//!   (J. Am. Chem. Soc. 1962, 84, 895): 1.31 × 10⁻³ s⁻¹ and
//!   2.9 × 10⁻⁶ s⁻¹ at 25 °C. No measured rate was found for LiAlH₄, so
//!   LiAlH₄ as a reagent has no loss in ethanol.
//! - The loss of a reagent does not lower the share of an outcome that
//!   needs the reagent. A reagent has no amount, so the model cannot tell
//!   whether enough of it remains. The scores of two rules also have
//!   errors of some log₁₀ units. A loss that took a share made the
//!   reduction of acetophenone in ethanol the minor outcome, and this
//!   reduction is a standard preparation. Compare the score of the loss
//!   with the score of the reaction.
//! - A course ([`course`]) does not run the loss of a reagent.
//! - A generator rule does not use the solvent.
//!
//! # The conjugate base of a reactant
//!
//! Some rules use the conjugate base of a reactant, and their templates
//! have the neutral reactant: the two Williamson ether syntheses, the
//! nucleophilic aromatic substitution by an alkoxide and the N-alkylation
//! of a pyrrole ([`Template::conjugate_base`]). Such a rule has the term
//! [`Factor::Deprotonation`]: the log₁₀ of the fraction of the reactant
//! that the strongest base of the reagents deprotonates, from the pKa of
//! the reactant and the pKa of the conjugate acid of the base. Sodium
//! hydride gives all of an alkoxide. Potassium carbonate gives about 60 %
//! of a phenoxide and 0.3 % of an alkoxide. An alcohol as the solvent with
//! a carbonate base is therefore a slow competitor, and with sodium
//! hydride it is a fast one. The limits are:
//!
//! - The pKa values are those in water.
//! - The fraction is for equal amounts of the reactant and the base. Two
//!   acids of one flask do not compete for the base.
//! - Each of these rules still needs a base of a least strength. A fit
//!   with no least strength gives 5 more right claims on the held-out
//!   patent reactions, but its fitted rates do not converge.
//! - The nucleophile term of such a rule is that of the neutral atom, and
//!   the fitted rate of the rule has the difference.
//!
//! # Reagents
//!
//! A rule needs the reagents that the reaction cannot run without: for
//! example a hydride donor for a reduction, a coupling agent for an amide
//! coupling, or a palladium catalyst and a base for a Suzuki coupling. The
//! roles of a reagent come from [`mm_react::reagent`].
//!
//! A reactant that the reaction consumes and that has no specific role in
//! [`mm_react::reagent`] is a molecule of the flask, not a reagent: HBr,
//! BH₃, Br₂, HNO₃, and the nucleophile or base of an SN2 or E2 reaction.
//!
//! # The named reactions
//!
//! [`NAMED_REACTIONS`] is the table of the reactions. Each has a forward
//! transform, written by hand, for prediction, the reagent roles and the
//! conditions that its forward rule needs, the usual reagents, and the
//! usual solvent and temperature. The table has the reactions of synthesis
//! and the simple reactions of school chemistry: additions to alkenes,
//! oxidations and dehydrations of alcohols, acylations, Friedel–Crafts
//! reactions and others. `tests/data/school.tsv` has a case for each school
//! reaction. [`RuleSet::standard`] has the forward rule of each, and the
//! proton-transfer rules.
//!
//! The reactions of synthesis also have a retrosynthetic transform.
//! [`NamedSteps`] gives these steps to the route search of `mm-rxn`, and
//! [`PredictedCost`] predicts each step with the forward rule of the same
//! reaction to give it a cost.
//!
//! # Proton transfer
//!
//! A proton transfer is not a named reaction. Its rules move a hydrogen
//! from an acid of one molecule to a base of another molecule, if the pKa
//! of the conjugate acid of the base is higher than the pKa of the acid.
//! A hydrogen carbonate ion that gains a hydrogen gives carbon dioxide and
//! water.
//!
//! The generator rules "neutralisation", "acid and carbonate" and "acid
//! and sulfite" give the reaction of an acid with a pKa below 5 and a
//! salt as a balanced equation, with a score near +8 or +4. The proton-transfer
//! rules give the same flask one hydrogen at a time, with the fixed term
//! of −10. So the reaction of the generator rule is first. The
//! proton-transfer rules still give the reactions that the generator
//! rules do not read: a weaker acid such as a phenol, an acid with a
//! charge such as an ammonium ion, and a base that is not a salt, such as
//! an amine.
//!
//! # Products and by-products
//!
//! The forward template of each rule states every product: the main
//! product first, then each by-product, such as the water of an amide
//! coupling, the hydrogen halide of an acylation by an acyl chloride, or
//! the carbon dioxide and isobutylene of a Boc deprotection. So each atom
//! of the molecules that react is in a product. `tests/named.rs` checks
//! this for each rule.
//!
//! Atoms that come from a reagent are not balanced: the oxygen that an
//! oxidant adds to an alcohol, the hydrogen of a reduction, or the water
//! of a work-up. The reaction of a template rule is therefore not a
//! balanced equation: each of its species has the coefficient 1
//! ([`Equation::Partial`]). A generator rule states each species and its
//! coefficient ([`Equation::Balanced`]): sodium and ethanol give
//! 2 Na + 2 C₂H₅OH → 2 Na⁺ + 2 C₂H₅O⁻ + H₂.
//!
//! A charged component of a reactant that the reaction does not change,
//! such as the sodium of sodium hydrogen carbonate, is also a product (a
//! spectator ion). So the products of a reaction of ions have the charge
//! of the reactants.

mod acid;
mod acid_base;
mod combustion;
mod cost;
mod course;
mod equilibrium;
mod generate;
mod named;
mod precipitate;
mod predict;
mod probability;
mod proton;
mod redox;
mod rule;
mod rules;
mod score;
mod share;
mod state;
mod steps;

pub use cost::{PredictedCost, Unpredicted};
pub use course::{
    Amount, Content, Course, CourseOptions, InvalidAmount, Mixture, NEGLIGIBLE, Place, Round,
    RoundPrediction, course, split_amount,
};
pub use named::{NAMED_REACTIONS, NamedReaction, Reagent, RingClosure, Written};
pub use predict::{
    Competition, EQUILIBRIUM_RULES, Equation, Flask, PredictOptions, Predicted, Prediction,
    ReactantReagent, UnmetRule, predict,
};
pub use probability::Probability;
pub use rule::{
    Condition, Generated, Generator, Kinetics, Need, RateModel, Requirements, Rule, RuleError,
    Template, UnknownCondition,
};
pub use rules::RuleSet;
pub use score::{Factor, Term};
pub use share::{InvalidShare, Share};
pub use state::State;
pub use steps::NamedSteps;
