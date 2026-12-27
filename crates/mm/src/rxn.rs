//! `mm rxn`: search in a reaction, run a transform on molecules, predict
//! the products of a flask, and find a synthesis route.

use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Args, Subcommand};
use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{
    Condition, Course, CourseOptions, Equation, Flask, Mixture, NAMED_REACTIONS, NamedReaction,
    NamedSteps, PredictOptions, Predicted, PredictedCost, Prediction, Probability, RoundPrediction,
    RuleSet, Share, course, predict, split_amount,
};
use mm_react::{Conditions, Solvent};
use mm_rxn::{
    ParseError, QueryParseError, Reaction, ReactionLibrary, ReactionQuery, ReactionTarget, Route,
    RouteOptions, Stock, Transform, TransformParseError, TransformSet, routes, routes_with_cost,
};

#[derive(Args)]
pub struct RxnArgs {
    #[command(subcommand)]
    command: RxnCommand,
}

/// The text of `mm rxn predict --help` after the list of the rules.
const PREDICT_ABOUT: &str = "A proton transfer from an acid to a base of another molecule is also a rule. It runs only if the base is stronger than the conjugate base of the acid. It is a fast equilibrium, so it comes after the other rules and is first only when no other rule applies.\n\nThe inorganic reactions are also rules: a metal with an acid, with water, with an alcohol, with the salt of a less reactive metal or with oxygen (--heat); a halogen with the halide of a less reactive halogen; the precipitation of an insoluble salt from two soluble salts, or from a soluble salt and a strong acid; a salt and water from an acid and a hydroxide or an oxide; carbon dioxide from an acid and a carbonate or a hydrogen carbonate; sulfur dioxide from an acid and a sulfite; and the combustion of a molecule of C, H, O, N and S in oxygen (--ignite). Write a salt as its ions, such as '[Ag+].[O-][N+](=O)[O-]', a metal as one atom, such as '[Zn]', and oxygen as 'O=O'. Write an acid as a molecule, such as 'Cl', or as its ions, such as '[H+].[Cl-]'. These rules use standard reduction potentials and solubility products. They give no prediction if the reaction is not favourable, so a flask such as copper and hydrochloric acid has no predictions. Each of their predictions has a third line, the balanced equation: each species with its coefficient and its state, (s), (l), (g) or (aq). An acid is dilute, and the flask has no amounts: mm rxn course follows a flask with amounts.\n\nThe molecules can be in any order, and each can react with any other. A rule runs only if the reagents have the roles that it needs: for example a hydride donor for a reduction, a strong acid for a Boc deprotection, a coupling agent such as EDC or HATU for an amide coupling, a palladium catalyst and a base for a cross-coupling, or a Lewis acid such as FeBr3 for the bromination of benzene. A ring with an OH, an alkoxy or an amino group reacts with bromine with no catalyst. Give a reactant that the reaction consumes, such as HBr, Br2 or an alkoxide, as a molecule and not with --reagent. A rule that needs heat, light or ignition runs only with --heat, --light or --ignite: the alcohol dehydration and the hydrolysis of a nitrile or an amide need heat, and the radical halogenation needs light. With --solvent, the flask has a solvent: a name such as ethanol, DMSO or THF, or a SMILES. A flask with no solvent has no solvent term. The term \"solvent\" changes the rate of an SN2 substitution, a nucleophilic aromatic substitution or an E2 elimination by a chloride ion, by the oxygen of a hydroxide, an alkoxide or a phenoxide ion, or by an azide ion: a solvent that donates hydrogen bonds, such as water or an alcohol, makes these anions weaker nucleophiles. It also changes the rate of an SN1 substitution in water, methanol, ethanol or acetic acid. Another anion and another solvent have no measured values, and get no term. A rule can also consume the solvent: an acyl chloride in water gives the acid, and a Grignard reagent in ethanol gives the alkane. Such a prediction has the term \"solvent in excess\" and competes with the other predictions of its molecules. A solvent that is given with --reagent is not consumed. A reagent can be lost to the solvent of --solvent: sodium borohydride reacts with methanol and, about 450 times more slowly, with ethanol. Such a prediction is in the competition \"the loss of a reagent to the solvent\", after the other predictions. Its score is a measured rate, but it does not lower the share of the reaction that needs the reagent, because a reagent has no amount: compare the two scores. mm rxn course does not run it. A rule that uses the conjugate base of a reactant, such as the Williamson ether synthesis, has the term \"deprotonation\": the log10 of the fraction of the reactant that the strongest base of the reagents deprotonates. Sodium hydride gives all of an alkoxide, and potassium carbonate gives little of it. A note follows the predictions if a reagent has no role, if a rule consumes a reagent, if a molecule is the reagent that a rule needs, or if there are no predictions and a rule needs a reagent or a condition.\n\nEach prediction gives its share, the rule and the products, and below them the terms of its score. The score estimates the log10 of the rate relative to the reaction of the same rule on reference sites (for example propylamine as the nucleophile). The scores of all rules are on one scale: the reference reactions of all rules count as equally fast. A rule with no model of its rate has the term \"no rate model\" of 0. Some rules have the term \"fitted to patent reactions\": a constant for the rule that makes the shares agree with the recorded products of patents. A reaction in water has the fixed term \"ionic reaction\" of +8 if no reactant is a solid, and \"surface reaction\" of +4 if a reactant is a solid, such as a metal: ions in water react much faster than the reference reactions, and the area of a solid limits its rate. These two values are assumptions. Two predictions compete if they use a common molecule of the flask, directly or through other predictions. The share is 10^score divided by the sum over the predictions of the same competition. It is not a yield: a share of 1 means that no other prediction uses a molecule of this one. If the flask has more than one competition, a line names the molecules of each, and the predictions are numbered inside it. Predictions with a share below --min-share are not printed.\n\nA line below a product gives its probability: the share times the probability that the flask gives one of the listed products. The line \"a product that no rule lists\" gives the probability of any other product. The two values come from counts on patent reactions. A patent records one product, and only a reaction that worked, so the probability is not a yield, and it is too high for a flask that a chemist would not run. A probability below 0.4 is about 0.1 too high. An equilibrium, an inorganic reaction and a rule with too few patent reactions have no probability. A \"no claim\" line follows the number of predictions if the first product has a share below 0.6, a probability below 0.7, or a rule with too few patent reactions.\n\n   \
                      mm rxn predict 'NCC(C)N' 'CC(=O)O' --reagent 'CCN=C=NCCCN(C)C'\n   \
                      mm rxn predict 'CCOC(=O)CCC(C)=O' --reagent '[BH4-].[Na+]'\n   \
                      mm rxn predict 'COc1ccccc1' 'BrBr' --reagent 'Br[Fe](Br)Br'\n   \
                      mm rxn predict '[Zn]' 'Cl'\n   \
                      mm rxn predict '[Pb+2].[O-][N+](=O)[O-].[O-][N+](=O)[O-]' '[K+].[I-]'\n   \
                      mm rxn predict 'CCC' 'O=O' --ignite";

/// Returns the text of `mm rxn predict --help`, with the name of each
/// rule of the table of reactions.
fn predict_about() -> String {
    let names: Vec<&str> = NAMED_REACTIONS.iter().map(|named| named.name).collect();
    format!(
        "Read the SMILES of the molecules in a flask, and of the reagents with --reagent, and print the possible products in order of likelihood. The rules are the forward rules of these reactions: {}. {PREDICT_ABOUT}",
        names.join(", ")
    )
}

#[derive(Subcommand)]
enum RxnCommand {
    /// Find a reaction SMARTS in a reaction SMILES
    #[command(
        name = "match",
        long_about = "Read a reaction SMARTS and a reaction SMILES, and print the number of places where the pattern occurs in the reaction, with the canonical reaction SMILES and the atoms that the reaction changes.\n\nEach template of the pattern must match in one molecule of its role: a reactant template in a reactant, a product template in a product. If a class such as :1 is on both sides of the pattern, the two atoms that it matches must have the same atom map in the reaction, so the pattern follows an atom through the reaction. A class on one side only is ignored.\n\n   \
                      mm rxn match '[C:1][OH]>>[C:1]Br' '[CH3:1][CH2:2]O.Br>>[CH3:1][CH2:2]Br.O'\n   \
                      mm rxn match '>>C(=O)N' 'CC(=O)O.NC>>CC(=O)NC.O'"
    )]
    Match(MatchArgs),
    /// Run a transform, written as a reaction SMARTS, on molecules
    #[command(
        long_about = "Read a reaction SMARTS and one SMILES for each of its reactant templates, and print the products of each way that the templates match the molecules. Each line is one outcome, with a dot between its products.\n\nThe rules are those of RDKit's RunReactants. An atom with a class such as :1 on both sides is kept, and gets what the product template states. A reactant template atom with no class on the product side is removed, and a product template atom with no class on the reactant side is added. The hydrogen counts of the changed atoms are calculated again. A chirality mark on both sides keeps or inverts a centre.\n\nWith --mapped, each outcome is printed as a reaction SMILES with an atom map on each atom that comes from a reactant.\n\n   \
                      mm rxn run '[C:1](=[O:2])[OH].[NX3;H2:3]>>[C:1](=[O:2])[N:3]' 'CC(=O)O' 'NCC'\n   \
                      mm rxn run --mapped '[C:1][OH]>>[C:1]Br' 'OCC(C)O'"
    )]
    Run(RunArgs),
    /// Predict the products of molecules and reagents, in order of likelihood
    #[command(
        long_about = predict_about()
    )]
    Predict(PredictArgs),
    /// Follow a flask with amounts through its reactions to the end
    #[command(long_about = COURSE_ABOUT)]
    Course(CourseArgs),
    /// Find the routes that make a molecule from the molecules of a stock
    #[command(
        long_about = "Read the SMILES of a target molecule and print the routes that make it from the molecules of a stock. A route is a tree: each line is a molecule, with the reaction that makes it, and the lines below it with a larger indent are the reactants of that reaction.\n\nThe steps come from one or more of three sources. With --reactions, a file of reaction SMILES, one on each line: a step is a reaction of the file that has the molecule as a product. With --transform, a reaction SMARTS: a step is the transform applied in reverse to the molecule. Give --retro if the transforms are written with the product on the left. With --named, a step is the retrosynthetic transform of a named reaction of mm-predict. The stock is a file of SMILES, one on each line.\n\nThe routes with the fewest steps between the target and the stock come first. With --named, the cheapest routes come first instead: a step costs 1 − ln(p), where p is the probability of its product that mm-predict predicts, and a step that no named reaction makes is not used. Each route then lists the name, the reagents and the conditions of each reaction.\n\n   \
                      mm rxn route 'CC(=O)NCC' --stock stock.smi --transform '[C:1](=[O:2])[OH].[N:3]>>[C:1](=[O:2])[N:3]'\n   \
                      mm rxn route 'CC(=O)Nc1ccc(O)cc1' --stock stock.smi --reactions known.rsmi\n   \
                      mm rxn route 'CC(=O)NCc1ccccc1' --stock stock.smi --named"
    )]
    Route(RouteArgs),
}

#[derive(Args)]
struct MatchArgs {
    /// The reaction SMARTS. Quote it
    smarts: String,
    /// The reaction SMILES, optionally followed by a title. Quote it
    #[arg(required = true, num_args = 1..)]
    reaction: Vec<String>,
}

#[derive(Args)]
struct RunArgs {
    /// The transform, as a reaction SMARTS. Quote it
    smarts: String,
    /// One SMILES for each reactant template, in the order of the templates
    #[arg(required = true, num_args = 1..)]
    reactants: Vec<String>,
    /// Print each outcome as a reaction SMILES with atom maps
    #[arg(long)]
    mapped: bool,
}

#[derive(Args)]
struct PredictArgs {
    /// The SMILES of the molecules that can react, in any order
    #[arg(required = true, num_args = 1..)]
    molecules: Vec<String>,
    /// The SMILES of a reagent. Can be given more than once
    #[arg(long = "reagent")]
    reagents: Vec<String>,
    /// Heat the flask, for example to reflux
    #[arg(long)]
    heat: bool,
    /// Irradiate the flask with light, for example ultraviolet light
    #[arg(long)]
    light: bool,
    /// Ignite the mixture with a flame or a spark, for a combustion
    #[arg(long)]
    ignite: bool,
    /// The solvent: a name such as ethanol, DMSO or THF, or a SMILES
    #[arg(long)]
    solvent: Option<String>,
    /// The smallest share of a prediction to print, from 0 to 1
    #[arg(long, default_value_t = PredictOptions::default().min_share)]
    min_share: Share,
}

#[derive(Args)]
struct CourseArgs {
    /// The SMILES of the molecules that can react, in any order, each with
    /// an optional amount in moles and a colon before it, such as 2:Cl
    #[arg(required = true, num_args = 1..)]
    molecules: Vec<String>,
    /// The SMILES of a reagent. Can be given more than once
    #[arg(long = "reagent")]
    reagents: Vec<String>,
    /// Heat the flask, for example to reflux
    #[arg(long)]
    heat: bool,
    /// Irradiate the flask with light, for example ultraviolet light
    #[arg(long)]
    light: bool,
    /// Ignite the mixture with a flame or a spark, for a combustion
    #[arg(long)]
    ignite: bool,
    /// The solvent: a name such as ethanol, DMSO or THF, or a SMILES
    #[arg(long)]
    solvent: Option<String>,
    /// The largest number of rounds
    #[arg(long, default_value_t = CourseOptions::default().max_rounds)]
    max_rounds: usize,
}

/// The text of `mm rxn course --help`.
const COURSE_ABOUT: &str = "Read the SMILES of the molecules in a flask, each with an amount in moles, and print the reactions that occur, round by round, and the contents of the flask at the end. Write an amount before the SMILES with a colon: 2:Cl is 2 mol of hydrogen chloride. A molecule with no amount has 1 mol. The rules, the reagents and the conditions are those of mm rxn predict.\n\nA round predicts the products of the flask. The predictions that use a common molecule compete: they divide the material by their shares, and they run until one of their reactants is used up. Each round prints the predictions that run, each with its share, its extent (the number of moles of the reaction that runs) and its equation. The rounds repeat until nothing more reacts, or until --max-rounds. A salt in water is in the flask as its ions. A gas that forms leaves the flask: it is in the list at the end, marked (left the flask). A reagent is not used up. A proton transfer is a fast equilibrium, so it does not run. The reaction of a template rule is not balanced, so a course with one does not conserve each element.\n\n   \
                      mm rxn course '[Zn]' '[Cu+2].[O-]S(=O)(=O)[O-]' '2:[Ag+].[O-][N+](=O)[O-]'\n   \
                      mm rxn course '[Na+].[OH-]' 2:Cl\n   \
                      mm rxn course CCC 5:O=O --ignite";

#[derive(Args)]
struct RouteArgs {
    /// The SMILES of the molecule to make. Quote it
    target: String,
    /// A file with the SMILES of one stock molecule on each line
    #[arg(long)]
    stock: PathBuf,
    /// A file with one reaction SMILES on each line
    #[arg(long)]
    reactions: Option<PathBuf>,
    /// A transform, as a reaction SMARTS. Can be given more than once
    #[arg(long = "transform")]
    transforms: Vec<String>,
    /// The transforms are written with the product on the left
    #[arg(long)]
    retro: bool,
    /// Use the named reactions of mm-predict, and rank the routes by the
    /// predicted share of each step
    #[arg(long)]
    named: bool,
    /// The largest number of steps between the target and the stock
    #[arg(long, default_value_t = RouteOptions::default().max_depth)]
    depth: usize,
    /// The largest number of routes to print
    #[arg(long, default_value_t = RouteOptions::default().max_routes)]
    routes: usize,
}

pub fn run(args: RxnArgs) -> ExitCode {
    let result = match args.command {
        RxnCommand::Match(args) => found(&args.smarts, &args.reaction.join(" ")),
        RxnCommand::Run(args) => outcomes(&args.smarts, &args.reactants, args.mapped),
        RxnCommand::Predict(args) => predicted(&args),
        RxnCommand::Course(args) => followed(&args),
        RxnCommand::Route(args) => route(&args),
    };
    match result {
        Ok(text) => {
            print!("{text}");
            ExitCode::SUCCESS
        }
        Err(message) => {
            eprintln!("error: {message}");
            ExitCode::FAILURE
        }
    }
}

fn molecule(input: &str) -> Result<CheckedMolecule, String> {
    smiles::molecule(input).map_err(|e| e.pointed(input))
}

fn reaction(input: &str) -> Result<Reaction, String> {
    Reaction::parse(input).map_err(|error| match error {
        ParseError::Smiles(e) => e.pointed(input),
        ParseError::Reaction(e) => e.to_string(),
    })
}

fn transform(input: &str) -> Result<Transform, String> {
    Transform::parse(input).map_err(|error| match error {
        TransformParseError::Smarts(e) => e.pointed(input),
        TransformParseError::Transform(e) => e.to_string(),
    })
}

/// Returns the number of matches of the reaction SMARTS `pattern` in the
/// reaction SMILES `input`, the canonical reaction SMILES, and the atom
/// maps of the reaction centre.
fn found(pattern: &str, input: &str) -> Result<String, String> {
    let query = ReactionQuery::parse(pattern).map_err(|error| match error {
        QueryParseError::Smarts(e) => e.pointed(pattern),
        QueryParseError::Query(e) => e.to_string(),
    })?;
    let reaction = reaction(input)?;
    let count = query.matches(&ReactionTarget::new(&reaction)).count();
    let header = match count {
        0 => "no matches".to_owned(),
        1 => "1 match".to_owned(),
        n => format!("{n} matches"),
    };
    let centre: Vec<String> = reaction
        .centre()
        .atoms()
        .iter()
        .map(|map| format!(":{map}"))
        .collect();
    let centre = if centre.is_empty() {
        "none".to_owned()
    } else {
        centre.join(" ")
    };
    Ok(format!(
        "{header}\nreaction: {}\nchanged atoms: {centre}\n",
        reaction.to_canonical_smiles()
    ))
}

/// Returns one line for each outcome of the transform `pattern` on
/// `reactants`.
fn outcomes(pattern: &str, reactants: &[String], mapped: bool) -> Result<String, String> {
    let transform = transform(pattern)?;
    let molecules = reactants
        .iter()
        .map(|input| molecule(input))
        .collect::<Result<Vec<CheckedMolecule>, String>>()?;
    let refs: Vec<&CheckedMolecule> = molecules.iter().collect();
    let lines: Vec<String> = transform
        .run(&refs)
        .map_err(|e| e.to_string())?
        .map(mm_rxn::Outcome::into_reaction)
        .map(|outcome| {
            if mapped {
                outcome.to_canonical_smiles()
            } else {
                let products: Vec<String> = outcome
                    .products()
                    .iter()
                    .map(|product| product.canonical_smiles())
                    .collect();
                products.join(".")
            }
        })
        .collect();
    Ok(match lines.len() {
        0 => "no outcomes\n".to_owned(),
        _ => lines.join("\n") + "\n",
    })
}

/// Returns the predictions for the flask of `args`, numbered, each with
/// its share, rule, products and terms.
fn predicted(args: &PredictArgs) -> Result<String, String> {
    let read = |list: &[String]| {
        list.iter()
            .map(|input| molecule(input))
            .collect::<Result<Vec<CheckedMolecule>, String>>()
    };
    let (molecules, reagent_molecules) = (read(&args.molecules)?, read(&args.reagents)?);
    let conditions = [
        (args.heat, Condition::Heat),
        (args.light, Condition::Light),
        (args.ignite, Condition::Ignition),
    ]
    .into_iter()
    .filter_map(|(given, condition)| given.then_some(condition));
    let stated = stated_solvent(args.solvent.as_deref())?;
    let flask = Flask::new(&molecules, &reagent_molecules)
        .with_conditions(Conditions {
            solvent: stated.solvent,
            ..Conditions::default()
        })
        .meeting(conditions);
    let options = PredictOptions {
        min_share: args.min_share,
    };
    let found = predict(&flask, RuleSet::standard(), options);
    Ok(describe_predictions(&found, &args.molecules)
        + &notes(&found, &args.molecules, &args.reagents)
        + &stated.note)
}

/// Returns the course of the flask of `args`: each round, and the contents
/// at the end.
fn followed(args: &CourseArgs) -> Result<String, String> {
    let contents = args
        .molecules
        .iter()
        .map(|input| {
            let (amount, text) = split_amount(input).map_err(|e| format!("{input}: {e}"))?;
            Ok((molecule(text)?, amount))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let reagents = args
        .reagents
        .iter()
        .map(|input| molecule(input))
        .collect::<Result<Vec<CheckedMolecule>, String>>()?;
    let conditions = [
        (args.heat, Condition::Heat),
        (args.light, Condition::Light),
        (args.ignite, Condition::Ignition),
    ]
    .into_iter()
    .filter_map(|(given, condition)| given.then_some(condition));
    let stated = stated_solvent(args.solvent.as_deref())?;
    let mixture = Mixture {
        contents,
        reagents,
        conditions: Flask::default()
            .with_conditions(Conditions {
                solvent: stated.solvent,
                ..Conditions::default()
            })
            .meeting(conditions)
            .conditions,
    };
    let options = CourseOptions {
        max_rounds: args.max_rounds,
    };
    Ok(describe_course(&course(&mixture, RuleSet::standard(), options)) + &stated.note)
}

/// The solvent of a flask, as `--solvent` states it.
#[derive(Default)]
struct StatedSolvent {
    /// The solvent, or `None` if no solvent is stated or if the stated
    /// molecule is not a solvent of the table.
    solvent: Option<Solvent>,
    /// A note for the user, or the empty string.
    note: String,
}

/// Returns the solvent that `input` states: the name of a solvent of the
/// table, or the SMILES of a molecule. A molecule that is not a solvent of
/// the table gives no solvent and a note.
///
/// # Errors
///
/// Returns a message if `input` is not the name of a solvent and is not
/// valid SMILES.
fn stated_solvent(input: Option<&str>) -> Result<StatedSolvent, String> {
    let Some(input) = input else {
        return Ok(StatedSolvent::default());
    };
    let solvent = match Solvent::named(input) {
        Some(solvent) => Some(solvent),
        None => molecule(input)
            .map(|molecule| Solvent::of(&molecule))
            .map_err(|error| {
                format!("{input} is not the name of a solvent, and it is not SMILES:\n{error}")
            })?,
    };
    let note = match solvent {
        Some(_) => String::new(),
        None => format!(
            "note: the solvent {input} is not in the table of solvents, so it does not \
             change the predictions\n"
        ),
    };
    Ok(StatedSolvent { solvent, note })
}

/// Returns the text of a course: one block for each round, with each
/// prediction that runs, and then one line for each content at the end.
fn describe_course(found: &Course) -> String {
    let header = match found.rounds.len() {
        0 => "no reaction".to_owned(),
        1 => "1 round".to_owned(),
        n => format!("{n} rounds"),
    };
    let rounds: String = found
        .rounds
        .iter()
        .enumerate()
        .map(|(index, round)| {
            let lines: String = round
                .predictions_that_run()
                .enumerate()
                .map(|(number, RoundPrediction { prediction, extent })| {
                    format!(
                        "{}  {:.3}  {}  extent {extent:.3}\n     equation: {}\n",
                        number + 1,
                        prediction.share,
                        prediction.rule,
                        prediction.equation_text()
                    )
                })
                .collect();
            format!("\nround {}\n{lines}", index + 1)
        })
        .collect();
    let contents: String = found
        .contents
        .iter()
        .map(|content| {
            let state = content
                .state()
                .map(|state| format!("  {}", state.name()))
                .unwrap_or_default();
            let left = if content.has_left() {
                "  (left the flask)"
            } else {
                ""
            };
            format!(
                "{:.3}  {}{state}{left}\n",
                content.amount,
                smiles::write_canonical(&content.molecule)
            )
        })
        .collect();
    let stopped = if found.complete {
        ""
    } else {
        "note: the course stopped at --max-rounds, and a further round still has a reaction\n"
    };
    format!("{header}\n{rounds}\nat the end:\n{contents}{stopped}")
}

/// Returns the flag of `mm predict` that gives the flask `condition`.
const fn flag(condition: Condition) -> &'static str {
    match condition {
        Condition::Heat => "--heat",
        Condition::Light => "--light",
        Condition::Ignition => "--ignite",
    }
}

/// Returns one line for each reagent with no role, for each reagent that
/// a rule consumes as a molecule, and for each rule that needs a reagent
/// or a condition that the flask does not have. A rule that needs a
/// reagent has a line only if a molecule is such a reagent or if there are
/// no predictions: otherwise most flasks get a line for a reduction. A
/// rule that needs a condition has a line only if there are no
/// predictions. `inputs` and
/// `reagents` are the SMILES of the molecules and the reagents of the
/// flask.
fn notes(found: &Predicted, inputs: &[String], reagents: &[String]) -> String {
    let inert = found.inert_reagents.iter().map(|&index| {
        format!(
            "note: the reagent {} has no role, so it selects no rule and does not react. \
             Give a reactant such as HBr or Br2 as a molecule, not with --reagent\n",
            reagents[index]
        )
    });
    let consumed = found.reactant_reagents.iter().map(|consumed| {
        format!(
            "note: the reagent {} is a reactant of {}. A reagent does not react: give it \
             as a molecule, not with --reagent\n",
            reagents[consumed.reagent],
            consumed.rules.join(" and ")
        )
    });
    let reagents_needed = found
        .unmet
        .iter()
        .filter(|unmet| !unmet.needs.is_empty())
        .filter(|unmet| found.is_empty() || !unmet.as_reagents.is_empty())
        .map(|unmet| {
            let needs: Vec<String> = unmet.needs.iter().map(ToString::to_string).collect();
            let hint = match unmet.as_reagents.as_slice() {
                [] => "Add such a reagent with --reagent".to_owned(),
                indices => {
                    let molecules: Vec<&str> =
                        indices.iter().map(|&i| inputs[i].as_str()).collect();
                    format!("Give {} with --reagent", molecules.join(" or "))
                }
            };
            format!(
                "note: {} needs {}, and no reagent is one. {hint}\n",
                unmet.rule,
                needs.join(" and ")
            )
        });
    let conditions_needed = found
        .unmet
        .iter()
        .filter(|unmet| !unmet.conditions.is_empty() && found.is_empty())
        .map(|unmet| {
            let names: Vec<&str> = unmet.conditions.iter().map(|c| c.name()).collect();
            let flags: Vec<&str> = unmet.conditions.iter().map(|&c| flag(c)).collect();
            format!(
                "note: {} needs {}. Add {}\n",
                unmet.rule,
                names.join(" and "),
                flags.join(" ")
            )
        });
    inert
        .chain(consumed)
        .chain(reagents_needed)
        .chain(conditions_needed)
        .collect()
}

/// Returns the number of predictions, and then one block for each.
///
/// The predictions that form a product come first. The equilibria of an
/// equilibrium ([`Prediction::is_equilibrium`]) follow under the line
/// `equilibria:`. If each prediction is an equilibrium, a line after the
/// number says that the flask has no product. If the flask has no
/// claim, a line after the number gives the reason. If the predictions are in
/// more than one competition, a line that names the molecules of each
/// competition comes before its predictions, and the predictions are
/// numbered inside each competition. `inputs` are the SMILES of the
/// molecules of the flask.
fn describe_predictions(found: &Predicted, inputs: &[String]) -> String {
    let header = match found.predictions.len() {
        0 => "no predictions".to_owned(),
        1 => "1 prediction".to_owned(),
        n => format!("{n} predictions"),
    };
    let header = if !found.is_empty() && found.first_product().is_none() {
        header + "\nno product: each prediction is an equilibrium"
    } else {
        header
    };
    let header = header + &no_claim(found);
    let blocks: String = match found.competitions.as_slice() {
        [] => String::new(),
        [_] => describe_competition(found, 0),
        competitions => competitions
            .iter()
            .enumerate()
            .map(|(number, competition)| {
                let molecules: Vec<&str> = competition
                    .molecules
                    .iter()
                    .map(|&index| inputs[index].as_str())
                    .collect();
                let blocks = describe_competition(found, number);
                // The loss of a reagent uses no molecule of the flask.
                let is_loss = found.predictions.iter().any(|prediction| {
                    prediction.competition == number && prediction.lost_reagent.is_some()
                });
                let molecules = if is_loss {
                    "the loss of a reagent to the solvent".to_owned()
                } else {
                    molecules.join(" ")
                };
                format!(
                    "competition {}: {molecules}
{blocks}",
                    number + 1,
                )
            })
            .collect(),
    };
    header + "\n" + &blocks
}

/// Returns a line with the reason that the flask has no claim
/// ([`Predicted::claim`]), or an empty string if it has one. If the first
/// product has a share below [`Share::AMBIGUOUS`], the line calls the flask
/// ambiguous and has its first two products. If the flask has no product,
/// the string is empty.
fn no_claim(found: &Predicted) -> String {
    let Some(first) = found.first_product() else {
        return String::new();
    };
    if !found.is_ambiguous(Share::AMBIGUOUS) {
        return match (found.claim(), found.probability(first)) {
            (Some(_), _) => String::new(),
            (None, Some(_)) => format!(
                "\nno claim: the first product has a probability below {}",
                Probability::LEAST_CLAIM
            ),
            (None, None) => {
                "\nno claim: too few patent reactions for the rule of the first product".to_owned()
            }
        };
    }
    let products: Vec<String> = found
        .products()
        .take(2)
        .map(|prediction| {
            let main = prediction
                .reaction
                .products()
                .first()
                .map_or_else(String::new, |product| product.canonical_smiles());
            format!("{main} ({}, {:.3})", prediction.rule, prediction.share)
        })
        .collect();
    format!(
        "\nambiguous, so no claim: the first product has a share below {}: {}",
        Share::AMBIGUOUS.value(),
        products.join(" or ")
    )
}

/// Returns the blocks of the predictions of the competition with the index
/// `number`, numbered from 1. The predictions that form a product come
/// first, in their order. A line with the probability of a product that no
/// rule lists follows them, if the competition has that value. The
/// equilibria follow under the line `equilibria:`.
fn describe_competition(found: &Predicted, number: usize) -> String {
    let (equilibria, products): (Vec<&Prediction>, Vec<&Prediction>) = found
        .predictions
        .iter()
        .filter(|prediction| prediction.competition == number)
        .partition(|prediction| prediction.is_equilibrium());
    let unlisted = found.competitions[number]
        .unlisted()
        .map(|unlisted| format!("a product that no rule lists: probability {unlisted:.2}\n"));
    let blocks = |predictions: &[&Prediction], first: usize| -> String {
        predictions
            .iter()
            .enumerate()
            .map(|(index, prediction)| {
                describe_prediction(first + index, prediction, found.probability(prediction))
            })
            .collect()
    };
    let heading = if equilibria.is_empty() {
        ""
    } else {
        "equilibria:\n"
    };
    blocks(&products, 1)
        + &unlisted.unwrap_or_default()
        + heading
        + &blocks(&equilibria, products.len() + 1)
}

/// Returns the block of one prediction with the number `number`: its share,
/// rule, products and terms, its probability if it has one, and its equation
/// if it is balanced.
fn describe_prediction(
    number: usize,
    prediction: &Prediction,
    probability: Option<Probability>,
) -> String {
    let products: Vec<String> = prediction
        .reaction
        .products()
        .iter()
        .map(|product| product.canonical_smiles())
        .collect();
    let terms: Vec<String> = prediction.terms.iter().map(ToString::to_string).collect();
    let terms = if terms.is_empty() {
        "no terms".to_owned()
    } else {
        terms.join(", ")
    };
    // The balanced equation of a generator rule has coefficients and
    // states, which the list of products does not show.
    let equation = match prediction.equation {
        Equation::Balanced => format!("     equation: {}\n", prediction.equation_text()),
        Equation::Partial => String::new(),
    };
    let probability = probability
        .map(|probability| format!("     probability {probability:.2}\n"))
        .unwrap_or_default();
    // The score is rounded first, and adding 0.0 then turns −0.0 into
    // 0.0, so that a score such as −0.004 is not written as -0.00.
    let score = (prediction.score * 100.0).round() / 100.0 + 0.0;
    format!(
        "{number}  {:.3}  {}  {}\n     score {score:+.2}: {terms}\n{probability}{equation}",
        prediction.share,
        prediction.rule,
        products.join("."),
    )
}

/// Reads the lines of the file at `path` that are not empty.
fn lines(path: &PathBuf) -> Result<Vec<String>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(str::to_owned)
        .collect())
}

/// Returns the routes to the target of `args`, each as a tree.
fn route(args: &RouteArgs) -> Result<String, String> {
    let target = molecule(&args.target)?;
    let stock_molecules = lines(&args.stock)?
        .iter()
        .map(|line| molecule(line))
        .collect::<Result<Vec<CheckedMolecule>, String>>()?;
    let stock = Stock::from_molecules(&stock_molecules);
    let library: ReactionLibrary = match &args.reactions {
        Some(path) => lines(path)?
            .iter()
            .map(|line| reaction(line))
            .collect::<Result<ReactionLibrary, String>>()?,
        None => ReactionLibrary::new(),
    };
    let transforms = args
        .transforms
        .iter()
        .map(|pattern| transform(pattern))
        .collect::<Result<Vec<Transform>, String>>()?;
    let transforms = if args.retro {
        TransformSet::retro(transforms)
    } else {
        TransformSet::forward(&transforms)
    }
    .map_err(|e| e.to_string())?;
    let options = RouteOptions {
        max_depth: args.depth,
        max_routes: args.routes,
    };
    if !args.named {
        let found = routes(&target, &(&library, &transforms), &stock, options);
        return Ok(describe_routes(&found));
    }
    let found = routes_with_cost(
        &target,
        &(NamedSteps::new(), (&library, &transforms)),
        &PredictedCost::standard(),
        &stock,
        options,
    );
    Ok(describe_routes(&found))
}

/// Returns the number of routes, and then each route as a tree.
///
/// If the label of any step of a route is the name of a named reaction,
/// the route also has its cost, and a list of its reactions in the order
/// in which they are done, each with its name, reagents and conditions.
fn describe_routes(found: &[Route]) -> String {
    let header = match found.len() {
        0 => "no routes".to_owned(),
        1 => "1 route".to_owned(),
        n => format!("{n} routes"),
    };
    let trees = found.iter().enumerate().map(|(index, route)| {
        let reactions = route.reactions();
        let named: Vec<Option<&NamedReaction>> = route
            .steps()
            .iter()
            .map(|step| step.label().and_then(NamedReaction::by_name))
            .collect();
        if named.iter().all(Option::is_none) {
            return format!(
                "\nroute {} ({} reactions)\n{route}",
                index + 1,
                reactions.len()
            );
        }
        let steps: String = named
            .iter()
            .enumerate()
            .map(|(step, named)| match named {
                Some(named) => {
                    let reagents: Vec<&str> =
                        named.reagents.iter().map(|reagent| reagent.name).collect();
                    format!(
                        "  {}. {}: {}; {}\n",
                        step + 1,
                        named.name,
                        reagents.join(", "),
                        named.conditions
                    )
                }
                None => format!("  {}. a reaction with no name\n", step + 1),
            })
            .collect();
        format!(
            "\nroute {} ({} reactions, cost {:.2})\n{route}{steps}",
            index + 1,
            reactions.len(),
            route.cost().value()
        )
    });
    std::iter::once(header + "\n").chain(trees).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// EDC, a carbodiimide coupling agent.
    const EDC: &str = "CCN=C=NCCCN(C)C";

    /// Returns the arguments of a flask at room temperature and in the
    /// dark.
    fn predict_args(molecules: &[String], reagents: &[String], min_share: Share) -> PredictArgs {
        PredictArgs {
            molecules: molecules.to_vec(),
            reagents: reagents.to_vec(),
            heat: false,
            light: false,
            ignite: false,
            solvent: None,
            min_share,
        }
    }

    #[test]
    fn a_match_gives_the_count_and_the_changed_atoms() {
        let text = found(
            "[C:1][OH]>>[C:1]Br",
            "[CH3:1][CH2:2]O.Br>>[CH3:1][CH2:2]Br.O",
        )
        .unwrap();
        assert_eq!(
            text,
            "1 match\nreaction: Br.[CH3:1][CH2:2]O>>[CH3:1][CH2:2]Br.O\nchanged atoms: :2\n"
        );
        let text = found("[C:1]N>>[C:1]Br", "CCO.Br>>CCBr.O").unwrap();
        assert!(text.starts_with("no matches\n"), "{text}");
        assert!(text.ends_with("changed atoms: none\n"), "{text}");
    }

    #[test]
    fn an_error_points_to_its_position() {
        let error = found("[C:1>>C", "C>>C").unwrap_err();
        assert!(error.contains('^'), "{error}");
        let error = found("C>>C", "C>C").unwrap_err();
        assert!(error.contains("exactly two '>'"), "{error}");
    }

    #[test]
    fn a_run_gives_one_line_for_each_outcome() {
        let reactants = ["OCC(C)O".to_owned()];
        let text = outcomes("[C:1][OH]>>[C:1]Br", &reactants, false).unwrap();
        assert_eq!(text.lines().count(), 2);
        let text = outcomes("[C:1][OH]>>[C:1]Br", &["CCO".to_owned()], true).unwrap();
        assert_eq!(text, "[CH3:1][CH2:2][OH:3]>>[CH3:1][CH2:2]Br\n");
        let text = outcomes("[C:1][OH]>>[C:1]Br", &["CCN".to_owned()], false).unwrap();
        assert_eq!(text, "no outcomes\n");
        assert!(outcomes("[C:1][OH]>>[C:1]Br", &[], false).is_err());
    }

    #[test]
    fn a_prediction_gives_the_share_the_rule_and_the_terms() {
        let inputs = ["NCC(C)N".to_owned(), "CC(=O)O".to_owned()];
        let text = predicted(&predict_args(
            &inputs,
            &[EDC.to_owned()],
            PredictOptions::default().min_share,
        ))
        .unwrap();
        let mut lines = text.lines();
        assert_eq!(lines.next(), Some("2 predictions"));
        let first = lines.next().unwrap();
        assert!(first.starts_with("1  0.8"), "{text}");
        assert!(first.ends_with("amide coupling  CC(=O)NCC(C)N.O"), "{text}");
        assert!(lines.next().unwrap().contains("steric hindrance"), "{text}");
        let text = predicted(&predict_args(
            &["CC".to_owned()],
            &[],
            PredictOptions::default().min_share,
        ))
        .unwrap();
        assert_eq!(text, "no predictions\n");
        assert!(
            predicted(&predict_args(
                &["C1".to_owned()],
                &[],
                PredictOptions::default().min_share
            ))
            .is_err()
        );
    }

    #[test]
    fn the_equilibria_follow_the_products_under_their_own_line() {
        let inputs = ["CC(=O)O".to_owned(), "NCC".to_owned()];
        let text = predicted(&predict_args(&inputs, &[EDC.to_owned()], Share::ZERO)).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert!(lines[1].contains("amide coupling"), "{text}");
        assert_eq!(lines[3], "     probability 0.88", "{text}");
        assert_eq!(
            lines[4], "a product that no rule lists: probability 0.12",
            "{text}"
        );
        assert_eq!(lines[5], "equilibria:", "{text}");
        assert!(
            lines[6].starts_with("2  ") && lines[6].contains("proton transfer"),
            "{text}"
        );
        let inputs = ["CC(=O)O".to_owned(), "CCN(CC)CC".to_owned()];
        let text = predicted(&predict_args(&inputs, &[], Share::ZERO)).unwrap();
        assert!(text.starts_with("1 prediction\nno product:"), "{text}");
        // An equilibrium has no probability.
        assert!(!text.contains("probability"), "{text}");
    }

    #[test]
    fn an_ambiguous_flask_names_its_first_two_products() {
        let inputs = ["COc1ccc(NC(C)=O)cc1".to_owned(), "O[N+](=O)[O-]".to_owned()];
        let text = predicted(&predict_args(
            &inputs,
            &["OS(=O)(=O)O".to_owned()],
            PredictOptions::default().min_share,
        ))
        .unwrap();
        let line = text.lines().nth(1).unwrap();
        assert!(line.starts_with("ambiguous, so no claim: "), "{text}");
        assert_eq!(line.matches("aromatic nitration").count(), 2, "{text}");
        let inputs = ["NCC(C)N".to_owned(), "CC(=O)O".to_owned()];
        let text = predicted(&predict_args(
            &inputs,
            &[EDC.to_owned()],
            PredictOptions::default().min_share,
        ))
        .unwrap();
        assert!(!text.contains("ambiguous"), "{text}");
    }

    #[test]
    fn a_flask_with_no_claim_gives_the_reason() {
        let text = |inputs: [&str; 2]| {
            let inputs = inputs.map(str::to_owned);
            predicted(&predict_args(&inputs, &[], Share::ZERO)).unwrap()
        };
        let low = text(["CC(C)=C", "Cl"]);
        assert!(
            low.contains("no claim: the first product has a probability below 0.7"),
            "{low}"
        );
        let unknown = text(["C=CC", "Br"]);
        assert!(
            unknown.contains("no claim: too few patent reactions"),
            "{unknown}"
        );
        let inorganic = text(["[Zn]", "Cl"]);
        assert!(!inorganic.contains("no claim"), "{inorganic}");
    }

    #[test]
    fn a_bad_reagent_is_an_error_that_points_to_its_position() {
        let error = predicted(&predict_args(
            &["CCO".to_owned()],
            &["[BH4-".to_owned()],
            PredictOptions::default().min_share,
        ))
        .unwrap_err();
        assert!(error.contains("[BH4-"), "{error}");
        assert!(error.contains('^'), "{error}");
    }

    #[test]
    fn a_reagent_selects_the_rule() {
        let ketone = ["CCOC(=O)CCC(C)=O".to_owned()];
        let text = predicted(&predict_args(
            &ketone,
            &["[BH4-].[Na+]".to_owned()],
            PredictOptions::default().min_share,
        ))
        .unwrap();
        assert!(text.starts_with("1 prediction\n"), "{text}");
        assert!(
            text.contains("carbonyl reduction  CCOC(=O)CCC(C)O"),
            "{text}"
        );
        let without = predicted(&predict_args(
            &ketone,
            &[],
            PredictOptions::default().min_share,
        ))
        .unwrap();
        assert!(without.starts_with("no predictions\n"), "{without}");
        assert!(
            without.contains("note: carbonyl reduction needs a moderate or strong hydride donor"),
            "{without}"
        );
        assert!(
            without.contains("Add such a reagent with --reagent"),
            "{without}"
        );
    }

    #[test]
    fn a_molecule_or_a_reagent_in_the_wrong_list_gets_a_note() {
        let min_share = PredictOptions::default().min_share;
        let borohydride = "[BH4-].[Na+]".to_owned();
        let flask = ["CC(C)=O".to_owned(), borohydride.clone()];
        let text = predicted(&predict_args(&flask, &[], min_share)).unwrap();
        assert!(text.contains("Give [BH4-].[Na+] with --reagent"), "{text}");
        let text = predicted(&predict_args(
            &["C=CC".to_owned()],
            &["Br".to_owned()],
            min_share,
        ))
        .unwrap();
        assert!(
            text.contains("note: the reagent Br is a reactant of addition of HBr."),
            "{text}"
        );
        let text = predicted(&predict_args(
            &["C=CC".to_owned()],
            &["[Ar]".to_owned()],
            min_share,
        ))
        .unwrap();
        assert!(
            text.contains("note: the reagent [Ar] has no role"),
            "{text}"
        );
    }

    #[test]
    fn a_rule_that_needs_a_condition_runs_only_with_its_flag() {
        let inputs = ["C".to_owned(), "ClCl".to_owned()];
        let dark = predict_args(&inputs, &[], PredictOptions::default().min_share);
        let text = predicted(&dark).unwrap();
        assert!(
            text.contains("note: radical halogenation needs light. Add --light"),
            "{text}"
        );
        let lit = PredictArgs {
            light: true,
            ..dark
        };
        let text = predicted(&lit).unwrap();
        assert!(text.starts_with("1 prediction\n"), "{text}");
    }

    #[test]
    fn an_inorganic_prediction_has_the_balanced_equation() {
        let min_share = PredictOptions::default().min_share;
        let flask = ["[Zn]".to_owned(), "Cl".to_owned()];
        let text = predicted(&predict_args(&flask, &[], min_share)).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "1 prediction");
        assert_eq!(lines[1], "1  1.000  metal and acid  [Zn+2].[Cl-].[H][H]");
        assert_eq!(
            lines[2],
            "     score +5.29: cell potential +1.29, surface reaction +4.00"
        );
        assert_eq!(
            lines[3],
            "     equation: [Zn](s) + 2 Cl -> [Zn+2](aq) + 2 [Cl-](aq) + [H][H](g)"
        );
    }

    #[test]
    fn each_competition_has_a_line_and_its_own_numbers() {
        let flask = ["[Zn]", "Cl", "CCC", "O=O"].map(str::to_owned);
        let text = predicted(&PredictArgs {
            ignite: true,
            solvent: None,
            ..predict_args(&flask, &[], PredictOptions::default().min_share)
        })
        .unwrap();
        let headings: Vec<&str> = text
            .lines()
            .filter(|line| line.starts_with("competition"))
            .collect();
        assert_eq!(
            headings,
            ["competition 1: [Zn] Cl", "competition 2: CCC O=O"]
        );
        assert!(text.contains("\n1  1.000  metal and acid"), "{text}");
    }

    #[test]
    fn a_solvent_is_stated_by_its_name_or_its_smiles() {
        let solvent = |input: &str| stated_solvent(Some(input));
        let ethanol = solvent("ethanol").unwrap();
        assert_eq!(ethanol.solvent, Solvent::named("ethanol"));
        assert_eq!(ethanol.note, "");
        assert_eq!(solvent("EtOH").unwrap().solvent, ethanol.solvent);
        assert_eq!(solvent("CCO").unwrap().solvent, ethanol.solvent);
        assert_eq!(stated_solvent(None).unwrap().solvent, None);
    }

    #[test]
    fn a_molecule_that_is_not_in_the_table_of_solvents_gives_a_note() {
        let butanol = stated_solvent(Some("CCCCO")).unwrap();
        assert_eq!(butanol.solvent, None);
        assert!(
            butanol
                .note
                .contains("CCCCO is not in the table of solvents"),
            "{}",
            butanol.note
        );
        let args = PredictArgs {
            solvent: Some("CCCCO".to_owned()),
            ..predict_args(&["CCBr".to_owned()], &[], Share::ZERO)
        };
        assert!(predicted(&args).unwrap().ends_with(&butanol.note));
    }

    #[test]
    fn a_solvent_that_is_not_a_name_and_not_smiles_is_an_error() {
        let error = stated_solvent(Some("brine")).err().unwrap();
        assert!(
            error.starts_with("brine is not the name of a solvent"),
            "{error}"
        );
    }

    /// Returns the arguments of a course at room temperature and in the
    /// dark.
    fn course_args(molecules: &[&str]) -> CourseArgs {
        CourseArgs {
            molecules: molecules.iter().map(|&input| input.to_owned()).collect(),
            reagents: Vec::new(),
            heat: false,
            light: false,
            ignite: false,
            solvent: None,
            max_rounds: CourseOptions::default().max_rounds,
        }
    }

    #[test]
    fn a_course_prints_each_round_and_the_contents_at_the_end() {
        let text = followed(&course_args(&["[Zn]", "3:Cl"])).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "1 round");
        assert_eq!(lines[2], "round 1");
        assert_eq!(lines[3], "1  1.000  metal and acid  extent 1.000");
        assert_eq!(
            lines[4],
            "     equation: [Zn](s) + 2 Cl -> [Zn+2](aq) + 2 [Cl-](aq) + [H][H](g)"
        );
        assert_eq!(
            &lines[6..],
            [
                "at the end:",
                "2.000  [Cl-]  aqueous",
                "1.000  Cl",
                "1.000  [H][H]  gas  (left the flask)",
                "1.000  [Zn+2]  aqueous",
            ]
        );
    }

    #[test]
    fn a_course_with_more_rounds_numbers_each() {
        let text = followed(&course_args(&[
            "[Zn]",
            "[Cu+2].[O-]S(=O)(=O)[O-]",
            "2:[Ag+].[O-][N+](=O)[O-]",
        ]))
        .unwrap();
        assert!(text.starts_with("2 rounds\n"), "{text}");
        assert!(
            text.contains("\nround 2\n1  1.000  metal displacement"),
            "{text}"
        );
        assert!(text.contains("\n2.000  [Ag]  solid\n"), "{text}");
    }

    #[test]
    fn a_course_with_no_reaction_lists_the_contents() {
        let text = followed(&course_args(&["0.5:CCC"])).unwrap();
        assert_eq!(text, "no reaction\n\nat the end:\n0.500  CCC  gas\n");
    }

    #[test]
    fn a_course_stopped_early_has_a_note() {
        let args = CourseArgs {
            max_rounds: 1,
            ..course_args(&[
                "[Zn]",
                "[Cu+2].[O-]S(=O)(=O)[O-]",
                "2:[Ag+].[O-][N+](=O)[O-]",
            ])
        };
        let text = followed(&args).unwrap();
        assert!(
            text.contains("note: the course stopped at --max-rounds"),
            "{text}"
        );
    }

    #[test]
    fn a_bad_amount_is_an_error() {
        let error = followed(&course_args(&["2x:Cl"])).err().unwrap();
        assert!(error.starts_with("2x:Cl: 2x is not a number"), "{error}");
        assert!(followed(&course_args(&["-1:Cl"])).is_err());
    }

    #[test]
    fn a_flask_with_no_favourable_reaction_has_no_predictions() {
        let min_share = PredictOptions::default().min_share;
        let flasks = [
            ["[Cu]", "Cl"],
            ["[Ag]", "[Zn+2].[O-]S(=O)(=O)[O-]"],
            ["II", "[K+].[Cl-]"],
            ["[Na+].[Cl-]", "[K+].[O-][N+](=O)[O-]"],
        ];
        for flask in flasks {
            let flask = flask.map(str::to_owned);
            let text = predicted(&predict_args(&flask, &[], min_share)).unwrap();
            assert_eq!(text, "no predictions\n", "{flask:?}");
        }
    }

    #[test]
    fn a_combustion_needs_the_ignition_flag() {
        let flask = ["CCC".to_owned(), "O=O".to_owned()];
        let min_share = PredictOptions::default().min_share;
        let cold = predicted(&predict_args(&flask, &[], min_share)).unwrap();
        assert!(cold.starts_with("no predictions\n"), "{cold}");
        assert!(
            cold.contains("combustion needs ignition. Add --ignite"),
            "{cold}"
        );
        let lit = predicted(&PredictArgs {
            ignite: true,
            solvent: None,
            ..predict_args(&flask, &[], min_share)
        })
        .unwrap();
        assert!(
            lit.contains("equation: CCC(g) + 5 O=O(g) -> 3 O=C=O(g) + 4 O(l)"),
            "{lit}"
        );
    }

    #[test]
    fn a_prediction_below_the_smallest_share_is_not_printed() {
        let inputs = ["NCC(C)N".to_owned(), "CC(=O)O".to_owned()];
        let edc = [EDC.to_owned()];
        let text = predicted(&predict_args(&inputs, &edc, Share::new(0.5).unwrap())).unwrap();
        assert!(text.starts_with("1 prediction\n"), "{text}");
        assert!(text.contains("CC(=O)NCC(C)N"), "{text}");
        assert!(!text.contains("CC(=O)NC(C)CN"), "{text}");
    }

    #[test]
    fn the_routes_are_numbered_trees() {
        let amide = transform("[C:1](=[O:2])[OH].[NX3:3]>>[C:1](=[O:2])[N:3]").unwrap();
        let transforms = TransformSet::forward(&[amide]).unwrap();
        let stock =
            Stock::from_molecules(&[molecule("CC(=O)O").unwrap(), molecule("NCC").unwrap()]);
        let target = molecule("CC(=O)NCC").unwrap();
        let found = routes(&target, &transforms, &stock, RouteOptions::default());
        assert_eq!(
            describe_routes(&found),
            "1 route\n\nroute 1 (1 reactions)\n\
             CCNC(C)=O  (made by CC(=O)O.CCN>>CCNC(C)=O)\n  CC(=O)O  (in stock)\n  CCN  (in stock)\n"
        );
        assert_eq!(describe_routes(&[]), "no routes\n");
    }

    #[test]
    fn a_route_of_named_reactions_has_its_cost_and_the_name_of_each_reaction() {
        let stock = [
            molecule("CC(=O)O").unwrap(),
            molecule("NCc1ccccc1").unwrap(),
        ];
        let target = molecule("CC(=O)NCc1ccccc1").unwrap();
        let found = routes_with_cost(
            &target,
            &NamedSteps::new(),
            &PredictedCost::standard(),
            &Stock::from_molecules(&stock),
            RouteOptions::default(),
        );
        let text = describe_routes(&found);
        assert!(
            text.contains("route 1 (1 reactions, cost 1.13)\n"),
            "{text}"
        );
        assert!(
            text.contains("  1. amide coupling: HATU, DIPEA; DMF"),
            "{text}"
        );
    }

    #[test]
    fn a_route_to_a_chiral_ether_names_the_reagents_of_the_mitsunobu_reaction() {
        let stock = [
            molecule("CC[C@@H](C)O").unwrap(),
            molecule("Oc1ccccc1").unwrap(),
        ];
        let found = routes_with_cost(
            &molecule("CC[C@H](C)Oc1ccccc1").unwrap(),
            &NamedSteps::new(),
            &PredictedCost::standard(),
            &Stock::from_molecules(&stock),
            RouteOptions::default(),
        );
        let text = describe_routes(&found);
        assert!(
            text.contains("  1. Mitsunobu reaction: PPh3, DIAD; THF, 0 °C to rt"),
            "{text}"
        );
    }
}
