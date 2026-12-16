//! [`RuleSet`]: the rules that [`predict`](crate::predict) runs.

use crate::named::NAMED_REACTIONS;
use crate::rule::Rule;

/// A set of rules for [`predict`](crate::predict).
#[derive(Debug, Clone)]
pub struct RuleSet {
    rules: Vec<Rule>,
}

impl RuleSet {
    /// Returns the forward rule of each of the [`NAMED_REACTIONS`], in the
    /// order of the table.
    pub fn standard() -> RuleSet {
        NAMED_REACTIONS.iter().map(|named| named.rule()).collect()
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
