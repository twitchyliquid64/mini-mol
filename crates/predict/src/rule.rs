//! The [`Rule`] type: a forward transform, the reagents that it needs and
//! the template atoms that its score uses.

use mm_react::{HydrideStrength, ReagentRole, ReductantKind, Strength};
use mm_rxn::Transform;
use thiserror::Error;

/// A reaction that [`predict`](crate::predict) can run: a forward
/// transform, the reagents that the reaction needs, and the template atoms
/// that the score uses.
///
/// The transform states what is possible. It excludes only the sites that
/// the mechanism excludes. The score states what is likely.
#[derive(Debug, Clone)]
pub struct Rule {
    name: &'static str,
    forward: Transform,
    requires: Requirements,
    sites: Sites,
}

/// The reason that [`Rule::new`] refuses a rule.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum RuleError {
    /// No atom of a reactant template has the class that [`Sites`] names.
    #[error("no reactant template atom has the class {0}")]
    UnknownClass(u32),
}

impl Rule {
    /// Creates a rule.
    ///
    /// # Errors
    ///
    /// Returns [`RuleError::UnknownClass`] if a class that `sites` names is
    /// not the class of an atom of a reactant template of `forward`.
    pub fn new(
        name: &'static str,
        forward: Transform,
        requires: Requirements,
        sites: Sites,
    ) -> Result<Rule, RuleError> {
        let has_class = |class: u32| {
            forward.reactants().iter().any(|template| {
                template
                    .atoms()
                    .any(|atom| template.atom_class(atom) == Some(class))
            })
        };
        sites
            .classes()
            .find(|&class| !has_class(class))
            .map_or(Ok(()), |class| Err(RuleError::UnknownClass(class)))?;
        Ok(Rule {
            name,
            forward,
            requires,
            sites,
        })
    }

    /// Returns the name of the reaction, for example `amide coupling`.
    pub fn name(&self) -> &'static str {
        self.name
    }

    /// Returns the forward transform.
    pub fn forward(&self) -> &Transform {
        &self.forward
    }

    /// Returns the reagents that the reaction needs.
    pub fn requires(&self) -> &Requirements {
        &self.requires
    }

    /// Returns the template atoms that the score uses.
    pub fn sites(&self) -> Sites {
        self.sites
    }
}

/// The template atoms that the score of a rule uses, as classes of the
/// reactant templates. Each variant is one kind of reaction and has its
/// own score.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sites {
    /// A nucleophile atom forms the new bond, as in an amide coupling or a
    /// reductive amination. The score uses the strength of the nucleophile
    /// and the steric hindrance at it.
    Nucleophile {
        /// The class of the nucleophile atom.
        nucleophile: u32,
    },
    /// The score has no terms, so each outcome of the rule has the score
    /// 0. A metal-catalysed coupling, a reduction or a deprotection has
    /// no model of its rate yet.
    Unscored,
}

impl Sites {
    /// Returns the classes that the variant names.
    pub fn classes(self) -> impl Iterator<Item = u32> {
        match self {
            Sites::Nucleophile { nucleophile } => Some(nucleophile).into_iter(),
            Sites::Unscored => None.into_iter(),
        }
    }
}

/// The reagents that a rule needs. A rule runs only if each need is met
/// by a role of a reagent of the flask.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Requirements {
    /// The needs, each met by a role of one reagent.
    pub reagents: Vec<Need>,
}

impl Requirements {
    /// Returns the requirements of a rule that needs no reagent.
    pub fn none() -> Requirements {
        Requirements::default()
    }

    /// Returns `true` if each need is met by one of `roles`.
    pub fn met_by(&self, roles: &[ReagentRole]) -> bool {
        self.reagents
            .iter()
            .all(|need| roles.iter().any(|&role| need.met_by(role)))
    }
}

/// A reagent role that a rule needs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Need {
    /// A base of at least this strength.
    Base(Strength),
    /// A Brønsted acid of at least this strength.
    BronstedAcid(Strength),
    /// A hydride donor of at least this strength.
    HydrideDonor(HydrideStrength),
    /// A reductant of this kind that is not a hydride donor.
    Reductant(ReductantKind),
}

impl Need {
    /// Returns `true` if `role` meets the need.
    pub fn met_by(self, role: ReagentRole) -> bool {
        match (self, role) {
            (Need::Base(least), ReagentRole::Base { strength, .. })
            | (Need::BronstedAcid(least), ReagentRole::BronstedAcid { strength }) => {
                strength >= least
            }
            (Need::HydrideDonor(least), ReagentRole::HydrideDonor(strength)) => strength >= least,
            (Need::Reductant(kind), ReagentRole::Reductant(given)) => kind == given,
            _ => false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mm_react::Strength;

    #[test]
    fn a_rule_must_name_classes_of_its_templates() {
        let forward = Transform::parse("[C:1](=O)[OH].[N:3]>>[C:1](=O)[N:3]").unwrap();
        let sites = Sites::Nucleophile { nucleophile: 7 };
        assert_eq!(
            Rule::new("test", forward, Requirements::none(), sites).unwrap_err(),
            RuleError::UnknownClass(7)
        );
    }

    #[test]
    fn a_stronger_hydride_donor_meets_a_need_for_a_weaker_one() {
        let need = Requirements {
            reagents: vec![Need::HydrideDonor(HydrideStrength::Moderate)],
        };
        assert!(need.met_by(&[ReagentRole::HydrideDonor(HydrideStrength::Strong)]));
        assert!(!need.met_by(&[ReagentRole::HydrideDonor(HydrideStrength::Weak)]));
        assert!(!need.met_by(&[]));
    }

    #[test]
    fn no_requirements_are_always_met() {
        assert!(Requirements::none().met_by(&[]));
        let base = ReagentRole::Base {
            strength: Strength::Strong,
            bulky: false,
        };
        assert!(
            Requirements {
                reagents: vec![Need::Base(Strength::Moderate)]
            }
            .met_by(&[base])
        );
    }
}
