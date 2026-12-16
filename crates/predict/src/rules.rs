//! The rules that `mm-predict` provides, and [`RuleSet`].

use mm_rxn::Transform;

use crate::rule::{Requirements, Rule, Sites};

/// A set of rules for [`predict`](crate::predict).
#[derive(Debug, Clone)]
pub struct RuleSet {
    rules: Vec<Rule>,
}

impl RuleSet {
    /// Returns the set of every rule of this crate.
    pub fn standard() -> RuleSet {
        RuleSet {
            rules: vec![amide_coupling()],
        }
    }

    /// Returns the rules, in order.
    pub fn iter(&self) -> impl Iterator<Item = &Rule> {
        self.rules.iter()
    }
}

impl FromIterator<Rule> for RuleSet {
    fn from_iter<I: IntoIterator<Item = Rule>>(rules: I) -> RuleSet {
        RuleSet {
            rules: rules.into_iter().collect(),
        }
    }
}

/// The class of the acyl carbon in the templates of the acyl
/// substitutions.
const ACYL: u32 = 1;
/// The class of the nucleophile atom in the templates of the acyl
/// substitutions.
const NUCLEOPHILE: u32 = 3;

/// Returns the amide coupling: a carboxylic acid and an amine give an
/// amide.
///
/// The nitrogen is any nitrogen with one or two hydrogens that is not
/// aromatic and is not bonded to the carbon or sulfur of a C=O, C=S, C=N,
/// S=O or P=O. The nitrogen of an amide, a sulfonamide or a pyrrole does
/// not give an amide under the conditions of a coupling. An aniline does,
/// and the score puts it below an amine.
///
/// The rule needs no reagent. The coupling reagent (a carbodiimide,
/// HATU) has no role in [`mm_react::reagent`].
pub fn amide_coupling() -> Rule {
    let forward = Transform::parse(&format!(
        "[CX3:{ACYL}](=[O:2])[OX2H1]\
         .[NX3;H1,H2;!a;!$(N[#6,#16,#15]=[#8,#16,#7]):{NUCLEOPHILE}]\
         >>[C:{ACYL}](=[O:2])[N:{NUCLEOPHILE}]"
    ))
    .expect("the template is valid reaction SMARTS");
    Rule::new(
        "amide coupling",
        forward,
        Requirements::none(),
        Sites::AcylSubstitution {
            nucleophile: NUCLEOPHILE,
        },
    )
    .expect("the template has the class of the nucleophile")
}
