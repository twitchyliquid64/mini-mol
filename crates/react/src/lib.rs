//! Reactivity perception: facts about the atoms and bonds of a molecule
//! that the rules of organic reactions use.
//!
//! Perception is a pure function from a molecule to facts about its atoms
//! and bonds. This crate does not contain the rules of reactions, their
//! mechanisms or their products.
//!
//! Each perception function takes a [`Reactant`], which is made from a
//! [`CheckedMolecule`](mm_core::CheckedMolecule): a molecule with known
//! hydrogen counts. No perception function returns a `Result`.
//!
//! - [`reactive_sites`] finds the atoms that are likely nucleophiles and
//!   electrophiles.
//! - Each [`ReactiveSite`] has a [`Hardness`] in the hard and soft
//!   acid–base model.
//! - [`acidity`] finds the acids and the bases, with a pKa for each.
//! - [`carbons`] gives the environment of each carbon: its class, and for a
//!   saturated carbon its substitution, adjacent groups and bridgeheads.
//! - [`leaving_groups`] finds the groups that can leave from a saturated
//!   carbon, with the pKa of their conjugate acids and their β carbons.
//! - [`alkenes`] and [`dienes`] give the substitution and the polarity of
//!   each C=C, and whether each conjugated diene can be s-cis.
//! - [`substituents`] gives the effect of each substituent of an aromatic
//!   ring on electrophilic aromatic substitution.
//! - [`ring_closures`] finds the rings that a nucleophile and an
//!   electrophile of one molecule can close, and classifies them by
//!   Baldwin's rules.
//! - [`distinct`] keeps one fact for each symmetry class of atoms.
//! - [`particles`] gives the ionic view of a molecule: its ions, its metal
//!   atoms and its other components, for each way to write a salt.
//! - [`Metal`] and [`halogen_potential`] give standard reduction
//!   potentials ([`Potential`]), and the facts about the reactions of a
//!   metal that a potential does not give.
//! - [`solubility`] states whether a salt dissolves in water, from a
//!   table of solubility products ([`SolubilityProduct`]) and the
//!   solubility guidelines.
//! - [`reagent`] finds the roles of a reagent. [`Solvent`] is a common
//!   solvent with its measured properties, and [`solvent_class`] gives the
//!   class of any solvent. [`Conditions`] states the solvent and the other
//!   conditions of a reaction.
//!
//! # How the facts reach the rules
//!
//! - Each fact names its atoms and bonds by id. A rule joins two facts on
//!   these ids.
//! - A class is an enum, and a strength is a number on a documented scale.
//!   No fact contains the answer of a rule.
//! - Perception uses the molecule as written. The conditions of a reaction
//!   change the molecule, or select among the facts. They are never an
//!   argument of a perception function.
//! - No fact merges equivalent atoms. Each fact names its own atoms.
//!
//! # Nucleophiles and electrophiles
//!
//! [`reactive_sites`] lists the atoms that are likely to donate an
//! electron pair to a new bond (nucleophiles) and the atoms that are
//! likely to accept one (electrophiles). Each site has a kind and a score
//! from 0 to 1. Nucleophiles and electrophiles are in two separate lists,
//! because their scores use different scales.
//!
//! Rules find the sites. Three methods give the scores:
//!
//! - **A lone pair.** The score depends on the element and the charge. A
//!   π system next to the atom lowers the score. The order is: amine,
//!   then aniline, then the oxygen of an amide, then the nitrogen of an
//!   amide. An atom that carries the charge of an anion in any resonance
//!   form gets the value of an anion.
//! - **A carbon in a π system.** The score comes from the localisation
//!   energy that [`mm_algo::pi_systems`] calculates. This is the energy
//!   that the system loses when the carbon leaves it to form the new bond.
//!   It measures the stability of the intermediate. The method puts an
//!   electrophile on the less substituted carbon of propene, on positions
//!   2 and 4 of anisole and on position 3 of indole. It puts a nucleophile
//!   on the carbon of a C=O (acyl chloride, then aldehyde, ketone, ester
//!   and amide), on the far carbon of an enone or an acrylamide, and on
//!   the carbon that carries the halogen in 4-fluoronitrobenzene.
//! - **A carbon with a leaving group.** The score depends on the leaving
//!   group and on the steric hindrance at the carbon. The same method
//!   scores the carbons of an epoxide and the sulfur of a sulfonyl halide
//!   or a disulfide.
//!
//! A charged π system gets the same sites, kinds and scores in each of its
//! resonance forms. A correction for the charge comes from the sum of the
//! formal charges of the system: +20 on the scale of E for a carbon of a
//! cation (+8 if the carbon is aromatic), and +20 on the scale of N for a
//! carbon of a non-aromatic anion.
//!
//! The parameters for molecules other than hydrocarbons, and the scores,
//! are fitted to the known order of reactivity and to 100 values of Mayr's
//! N and E. A second set of 66 values checks each change
//! (`tests/mayr.rs`). The parameters do not come from a publication.
//!
//! The score is not a reaction rate. The method does not include the
//! solvent, the other reactant or its size, or hard and soft acid–base
//! effects. Each site states its [`Hardness`] for the rules to use, but the
//! score does not use it. Known errors and gaps:
//!
//! - Benzofuran and benzothiophene get an electrophile at position 3. The
//!   real site is position 2.
//! - Halogens on a benzene ring are weakly activating in the model,
//!   because the model does not include their σ-inductive effect on the
//!   ring. They are weakly deactivating. [`substituents`] gives the
//!   textbook effect.
//! - Benzonitrile gets its lowest localisation energy at the ortho and
//!   para carbons. A nitrile directs to the meta carbons.
//! - The method does not handle acidic hydrogens, metals and the atoms
//!   bonded to them, radicals, or pericyclic reactions.
//! - The method cannot score the carbons of a π system with more than 256
//!   orbitals. Their atoms are in [`ReactiveSites::unscored`].
//! - The value of an amine, a pyridine or a phosphorus lone pair comes from
//!   a few rules: the number of carbons, a ring, withdrawing atoms three
//!   bonds away, ortho substituents and amino donors on a pyridine, and
//!   oxygens on a phosphorus. Other substituent effects are not included.
//!   The score of an aniline is about 4 units too low.
//! - The model has no inductive effect of a substituent on a π system.
//!   2-Chloropropene scores above propene, and fumaronitrile and
//!   ethenesulfonyl fluoride score far below their measured E.
//! - A phenyl group on the β carbon of an acceptor lowers the score of that
//!   carbon too much (chalcone, benzylidenemalononitrile,
//!   4-phenylbut-3-yn-2-one). A phenyl group
//!   on the carbon of a C=O lowers it to that of a ketone (benzaldehyde).
//! - The carbons of an aromatic cation get a smaller correction (+8) than
//!   other carbocations (+20). Tropylium scores 10 units of E below its
//!   measured value. The phenyl groups of tritylium are twisted, but the
//!   model assumes a planar ion.
//! - The Hückel parameters of sulfur make thiophene more reactive than
//!   furan. The measured order is the reverse.
//! - The β-silicon effect is modelled as an alkyl group. The electrophile
//!   of prenyltrimethylsilane goes to the wrong carbon.
//! - The score ignores the solvent. Hydroxide in water scores as an
//!   alkoxide. The scores of the anions are not for one solvent: the score
//!   of a halide ion is near its N in water, and the score of an oxygen
//!   anion is near its N in dimethyl sulfoxide. `mm-predict` adds a
//!   solvent term for the anions that have measured values in two
//!   solvents.
//! - SO₂ is an electrophile at the sulfur, but no rule finds that site.

mod acidity;
mod arene;
mod carbon;
mod closure;
mod conditions;
mod data;
mod ions;
mod leaving;
mod pi;
mod reactant;
mod reactivity;
mod reagent;
mod redox;
mod solubility;
mod symmetry;

pub use acidity::{Acid, AcidClass, Acidity, Base, BaseClass, acidity};
pub use arene::{Directs, RingEffect, RingPosition, Substituent, substituents};
pub use carbon::{Adjacent, Carbon, Saturated, Substitution, carbons};
pub use closure::{Baldwin, BreakingBond, ElectrophileGeometry, RingClosure, ring_closures};
pub use conditions::{Conditions, Solvent, SolventClass, Temperature, solvent_class};
pub use ions::{Ion, Particle, PolyatomicIon, particles};
pub use leaving::{
    Activation, AntiHydrogen, BetaCarbon, LeavingGroup, LeavingGroupKind, leaving_groups,
};
pub use pi::{
    Alkene, AlkeneSubstitution, Diene, Polarity, SCis, alkenes, dienes, single_bonded_substituents,
};
pub use reactant::Reactant;
pub use reactivity::{Hardness, ReactiveSite, ReactiveSites, Role, SiteKind, reactive_sites};
pub use reagent::{
    CatalystMetal, HydrideStrength, KnownReagent, OxidantKind, Reagent, ReagentRole, ReductantKind,
    Strength, is_palladium_ligand, reagent,
};
pub use redox::{Metal, Potential, WaterReaction, halogen_potential};
pub use solubility::{
    FormulaUnit, INSOLUBLE_BELOW, Solubility, SolubilityProduct, formula_unit, is_always_soluble,
    solubility,
};
pub use symmetry::distinct;
