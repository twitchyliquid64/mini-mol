//! [`RuleSet`]: the rules that [`predict`](crate::predict) runs.

use std::sync::LazyLock;

use crate::named::NAMED_REACTIONS;
use crate::rule::Rule;
use crate::{acid_base, combustion, precipitate, proton, redox};

/// A set of rules for [`predict`](crate::predict).
#[derive(Debug, Clone)]
pub struct RuleSet {
    rules: Vec<Rule>,
}

impl RuleSet {
    /// Returns the forward rule of each of the [`NAMED_REACTIONS`], in the
    /// order of the table, then the proton-transfer rules, and then the
    /// generator rules of the redox reactions, of precipitation, of the
    /// acid-base reactions and of combustion. The first call reads the
    /// templates. Later calls return the same set.
    pub fn standard() -> &'static RuleSet {
        static STANDARD: LazyLock<RuleSet> = LazyLock::new(|| {
            NAMED_REACTIONS
                .iter()
                .map(|named| Rule::from(named.rule()))
                .chain(proton::rules())
                .chain(redox::rules())
                .chain(precipitate::rules())
                .chain(acid_base::rules())
                .chain(combustion::rules())
                .collect()
        });
        &STANDARD
    }

    /// Returns the rules, in order.
    pub fn iter(&self) -> impl Iterator<Item = &Rule> {
        self.rules.iter()
    }

    /// Returns the first rule with the name `name`, or `None` if no rule
    /// has that name.
    pub fn by_name(&self, name: &str) -> Option<&Rule> {
        self.rules.iter().find(|rule| rule.name() == name)
    }
}

impl FromIterator<Rule> for RuleSet {
    fn from_iter<I: IntoIterator<Item = Rule>>(rules: I) -> RuleSet {
        RuleSet {
            rules: rules.into_iter().collect(),
        }
    }
}
