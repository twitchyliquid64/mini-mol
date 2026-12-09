//! The CIP sequence rules, and the sort of the substituents of a node by
//! them.
//!
//! The rules and the order in which they explore the digraph follow
//! `SequenceRule.cpp`, `Sort.cpp` and the files of `rules/` in the CIP
//! labeler of RDKit.
//!
//! A comparison of two edges returns a positive number if the first edge
//! has the higher priority, a negative number if the second edge has it,
//! and 0 for a tie. A result of ±2 shows that rule 5 or rule 6 decided the
//! comparison. Such a result makes a centre pseudo-asymmetric.

use std::cmp::Ordering;

use super::digraph::{Digraph, EdgeId, NodeId};
use super::{Descriptor, Fail};

/// The R or S reference of a list of like and unlike pairs (rules 4b and
/// 5).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Reference {
    R,
    S,
}

impl Reference {
    /// Returns the reference that a descriptor counts as: R for R and
    /// seqCis, S for S and seqTrans, and `None` for the other descriptors.
    fn of(descriptor: Descriptor) -> Option<Reference> {
        match descriptor {
            Descriptor::R | Descriptor::SeqCis => Some(Reference::R),
            Descriptor::S | Descriptor::SeqTrans => Some(Reference::S),
            _ => None,
        }
    }
}

/// A sequence rule.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Rule {
    /// Rule 1a: a higher atomic number precedes a lower one.
    R1a,
    /// Rule 1b: a duplicate atom of an atom nearer the root precedes one of
    /// an atom further from the root.
    R1b,
    /// Rule 2: a higher atomic mass precedes a lower one.
    R2,
    /// Rule 3: a Z double bond precedes an E double bond.
    R3,
    /// Rule 4a: a stereogenic unit precedes a unit that is not stereogenic.
    R4a,
    /// Rule 4b: like pairs of descriptors precede unlike pairs. A rule with
    /// a reference is a replacement rule that prefers its reference.
    R4b(Option<Reference>),
    /// Rule 4c: r precedes s.
    R4c,
    /// Rule 5: R precedes S. A rule with a reference is a replacement rule.
    R5(Option<Reference>),
    /// Rule 6: the reference atom precedes the other atoms. Rule 6 resolves
    /// centres of higher symmetry.
    R6,
}

/// All the rules, in order.
pub(super) const ALL: [Rule; 9] = [
    Rule::R1a,
    Rule::R1b,
    Rule::R2,
    Rule::R3,
    Rule::R4a,
    Rule::R4b(None),
    Rule::R4c,
    Rule::R5(None),
    Rule::R6,
];

/// The rules that use only the constitution of the molecule: rules 1a, 1b
/// and 2.
pub(super) const CONSTITUTIONAL: &[Rule] = &[Rule::R1a, Rule::R1b, Rule::R2];

impl Rule {
    /// Returns the rules that sort the children of a node when this rule
    /// compares two edges. For a rule of [`ALL`], these are the rules up to
    /// and with this rule. A replacement rule sorts with itself only, as in
    /// RDKit.
    fn sorter(self) -> Vec<Rule> {
        match self {
            Rule::R4b(Some(_)) | Rule::R5(Some(_)) => vec![self],
            _ => {
                let at = ALL
                    .iter()
                    .position(|&rule| rule == self)
                    .expect("a rule without a reference is in ALL");
                ALL[..=at].to_vec()
            }
        }
    }

    /// Returns the rules of [`sorter`](Self::sorter) with this rule replaced
    /// by `replacement`, as `getRefSorter` of RDKit does.
    fn replaced_by(self, replacement: Rule) -> Vec<Rule> {
        self.sorter()
            .into_iter()
            .filter(|&rule| rule != self)
            .chain([replacement])
            .collect()
    }
}

/// The result of a sort of substituents.
#[derive(Debug, Clone, Copy)]
pub(super) struct Priority {
    /// No two substituents tie.
    pub(super) unique: bool,
    /// Exactly one comparison was decided by rule 5 or rule 6.
    pub(super) pseudo_asymmetric: bool,
}

/// Returns -1, 0 or 1 for an ordering.
fn sign(ordering: Ordering) -> i32 {
    match ordering {
        Ordering::Less => -1,
        Ordering::Equal => 0,
        Ordering::Greater => 1,
    }
}

/// Compares two edges by `rule` at their end nodes only.
fn compare(g: &mut Digraph<'_>, rule: Rule, a: EdgeId, b: EdgeId) -> Result<i32, Fail> {
    let (x, y) = (g.end(a), g.end(b));
    Ok(match rule {
        Rule::R1a => sign(x.atomic_number.cmp(&y.atomic_number)),
        Rule::R1b => {
            use super::digraph::Kind::RingDuplicate;
            match (x.kind == RingDuplicate, y.kind == RingDuplicate) {
                (true, true) => -sign(x.distance.cmp(&y.distance)),
                (true, false) => 1,
                (false, true) => -1,
                (false, false) => 0,
            }
        }
        Rule::R2 => {
            if x.mass_number == 0 && y.mass_number == 0 {
                0
            } else {
                sign(x.mass.total_cmp(&y.mass))
            }
        }
        Rule::R3 => {
            let rank = |d: Descriptor| match d {
                Descriptor::E => 1,
                Descriptor::Z => 2,
                _ => 0,
            };
            sign(rank(x.aux).cmp(&rank(y.aux)))
        }
        Rule::R4a => {
            let rank = |d: Descriptor| match d {
                Descriptor::None | Descriptor::Unknown | Descriptor::Ns => 0,
                Descriptor::PseudoR | Descriptor::PseudoS | Descriptor::E | Descriptor::Z => 1,
                Descriptor::R | Descriptor::S | Descriptor::SeqCis | Descriptor::SeqTrans => 2,
            };
            sign(rank(x.aux).cmp(&rank(y.aux)))
        }
        Rule::R4c => {
            let rank = |d: Descriptor| match d {
                Descriptor::PseudoR => 2,
                Descriptor::PseudoS => 1,
                _ => 0,
            };
            sign(rank(x.aux).cmp(&rank(y.aux)))
        }
        Rule::R4b(reference) => return rule4b(g, reference, a, b),
        Rule::R5(reference) => return rule5(g, reference, a, b),
        Rule::R6 => match g.rule6_reference {
            None => 0,
            Some(reference) => match (x.atom == Some(reference), y.atom == Some(reference)) {
                (true, false) => 2,
                (false, true) => -2,
                _ => 0,
            },
        },
    })
}

/// Returns whether `edge` points into `node`. Such an edge leads back
/// towards the root, and a comparison steps over it.
fn is_up(g: &Digraph<'_>, node: NodeId, edge: EdgeId) -> bool {
    g.edge(edge).end == node
}

/// Compares two edges by `rule`, sphere by sphere through the digraph, as
/// `SequenceRule::recursiveCompare` of RDKit does.
fn recursive_compare(g: &mut Digraph<'_>, rule: Rule, a: EdgeId, b: EdgeId) -> Result<i32, Fail> {
    g.count_comparison()?;
    let first = compare(g, rule, a, b)?;
    if first != 0 {
        return Ok(first);
    }
    let sorter = rule.sorter();
    let mut a_queue = vec![a];
    let mut b_queue = vec![b];
    let mut at = 0;
    while let (Some(&a), Some(&b)) = (a_queue.get(at), b_queue.get(at)) {
        at += 1;
        let (a_node, b_node) = (g.edge(a).end, g.edge(b).end);
        let mut a_edges = g.edges_of(a_node)?;
        let mut b_edges = g.edges_of(b_node)?;
        // A shallow sort first: the rule compares the children only.
        prioritize(g, a_node, &mut a_edges, false, &sorter)?;
        prioritize(g, b_node, &mut b_edges, false, &sorter)?;
        let size = sign(a_edges.len().cmp(&b_edges.len()));
        for (&x, &y) in a_edges.iter().zip(&b_edges) {
            if step_over(g, a_node, b_node, x, y)? {
                continue;
            }
            let cmp = compare(g, rule, x, y)?;
            if cmp != 0 {
                return Ok(cmp);
            }
        }
        if size != 0 {
            return Ok(size);
        }
        // Then a deep sort, which sets the order of exploration.
        prioritize(g, a_node, &mut a_edges, true, &sorter)?;
        prioritize(g, b_node, &mut b_edges, true, &sorter)?;
        for (&x, &y) in a_edges.iter().zip(&b_edges) {
            if step_over(g, a_node, b_node, x, y)? {
                continue;
            }
            let cmp = compare(g, rule, x, y)?;
            if cmp != 0 {
                return Ok(cmp);
            }
            a_queue.push(x);
            b_queue.push(y);
        }
    }
    Ok(0)
}

/// Returns whether the comparison steps over the edges `x` and `y`: both
/// point back towards the root.
///
/// # Errors
///
/// Returns [`Fail::Inconsistent`] if only one of the two edges points back.
fn step_over(
    g: &Digraph<'_>,
    a_node: NodeId,
    b_node: NodeId,
    x: EdgeId,
    y: EdgeId,
) -> Result<bool, Fail> {
    match (is_up(g, a_node, x), is_up(g, b_node, y)) {
        (true, true) => Ok(true),
        (true, false) => Err(Fail::Inconsistent),
        _ => Ok(false),
    }
}

/// Compares two substituents of `node` by `rules`, as
/// `Sort::compareSubstituents` of RDKit does. A deep comparison explores
/// the digraph. A shallow comparison uses the end nodes only.
fn compare_substituents(
    g: &mut Digraph<'_>,
    node: NodeId,
    a: EdgeId,
    b: EdgeId,
    deep: bool,
    rules: &[Rule],
) -> Result<i32, Fail> {
    // An edge back towards the root sorts first, as in RDKit.
    match (g.edge(a).beg == node, g.edge(b).beg == node) {
        (false, true) => return Ok(1),
        (true, false) => return Ok(-1),
        _ => {}
    }
    for &rule in rules {
        let cmp = if deep {
            recursive_compare(g, rule, a, b)?
        } else {
            compare(g, rule, a, b)?
        };
        if cmp != 0 {
            return Ok(cmp);
        }
    }
    Ok(0)
}

/// Sorts the edges of `node`, the highest priority first, with an
/// insertion sort, as `Sort::prioritize` of RDKit does.
pub(super) fn prioritize(
    g: &mut Digraph<'_>,
    node: NodeId,
    edges: &mut [EdgeId],
    deep: bool,
    rules: &[Rule],
) -> Result<Priority, Fail> {
    let mut unique = true;
    let mut decided_by_rule5 = 0;
    for end in 1..edges.len() {
        let mut j = end;
        while j > 0 {
            let cmp = compare_substituents(g, node, edges[j - 1], edges[j], deep, rules)?;
            if cmp.abs() > 1 {
                decided_by_rule5 += 1;
            }
            if cmp < 0 {
                edges.swap(j, j - 1);
                j -= 1;
            } else {
                if cmp == 0 {
                    unique = false;
                }
                break;
            }
        }
    }
    Ok(Priority {
        unique,
        pseudo_asymmetric: decided_by_rule5 == 1,
    })
}

/// Divides sorted edges into groups of edges that tie.
pub(super) fn groups(
    g: &mut Digraph<'_>,
    sorted: &[EdgeId],
    rules: &[Rule],
) -> Result<Vec<Vec<EdgeId>>, Fail> {
    let mut groups: Vec<Vec<EdgeId>> = Vec::new();
    for &edge in sorted {
        let new_group = match groups.last().and_then(|group| group.last()) {
            None => true,
            Some(&previous) => {
                let beg = g.edge(previous).beg;
                compare_substituents(g, beg, previous, edge, true, rules)? != 0
            }
        };
        if new_group {
            groups.push(vec![edge]);
        } else {
            groups
                .last_mut()
                .expect("a group exists after the first edge")
                .push(edge);
        }
    }
    Ok(groups)
}

/// A list of descriptors, each reduced to R or S, that starts with a
/// reference. Two lists compare by the like (same as the reference) and
/// unlike pairs, in order.
#[derive(Debug, Clone)]
struct PairList(Vec<Reference>);

impl PairList {
    fn new(reference: Reference) -> PairList {
        PairList(vec![reference])
    }

    fn reference(&self) -> Reference {
        self.0[0]
    }

    /// Adds `descriptor` if it is R, S, seqCis or seqTrans.
    fn add(&mut self, descriptor: Descriptor) {
        if let Some(reference) = Reference::of(descriptor) {
            self.0.push(reference);
        }
    }

    /// Compares two lists of the same length: at the first position where
    /// one list has a like pair and the other an unlike pair, the like pair
    /// precedes.
    fn compare(&self, other: &PairList) -> Result<i32, Fail> {
        if self.0.len() != other.0.len() {
            return Err(Fail::Inconsistent);
        }
        let (mine, theirs) = (self.reference(), other.reference());
        Ok(self
            .0
            .iter()
            .zip(&other.0)
            .skip(1)
            .find_map(|(&a, &b)| match (a == mine, b == theirs) {
                (true, false) => Some(1),
                (false, true) => Some(-1),
                _ => None,
            })
            .unwrap_or(0))
    }
}

/// Compares two edges away from the root by a replacement rule: an end
/// whose descriptor is like the reference precedes one that is not.
fn compare_by_reference(
    g: &Digraph<'_>,
    reference: Option<Reference>,
    a: EdgeId,
    b: EdgeId,
) -> i32 {
    let Some(reference) = reference else {
        return 0;
    };
    let (x, y) = (g.end(a).aux, g.end(b).aux);
    let counts = |d: Descriptor| !matches!(d, Descriptor::None | Descriptor::Ns);
    if !counts(x) || !counts(y) {
        return 0;
    }
    match (
        Reference::of(x) == Some(reference),
        Reference::of(y) == Some(reference),
    ) {
        (true, false) => 1,
        (false, true) => -1,
        _ => 0,
    }
}

/// Returns whether both edges start at the current root.
fn at_root(g: &Digraph<'_>, a: EdgeId, b: EdgeId) -> bool {
    g.edge(a).beg == g.root() && g.edge(b).beg == g.root()
}

/// Rule 4b: like pairs of descriptors precede unlike pairs.
fn rule4b(
    g: &mut Digraph<'_>,
    reference: Option<Reference>,
    a: EdgeId,
    b: EdgeId,
) -> Result<i32, Fail> {
    let rule = Rule::R4b(reference);
    if !at_root(g, a, b) {
        return Ok(compare_by_reference(g, reference, a, b));
    }
    let (a_end, b_end) = (g.edge(a).end, g.edge(b).end);
    let mut list1: Vec<PairList> = reference_descriptors(g, rule, a_end)?
        .into_iter()
        .map(PairList::new)
        .collect();
    let mut list2: Vec<PairList> = reference_descriptors(g, rule, b_end)?
        .into_iter()
        .map(PairList::new)
        .collect();
    if list1.is_empty() != list2.is_empty() {
        return Err(Fail::Inconsistent);
    }
    match (list1.as_slice(), list2.as_slice()) {
        ([one], [two, ..]) => {
            compare_pairs(g, rule, a_end, b_end, one.reference(), two.reference())
        }
        ([_, _, ..], _) => {
            for list in &mut list1 {
                fill_pairs(g, rule, a_end, list)?;
            }
            for list in &mut list2 {
                fill_pairs(g, rule, b_end, list)?;
            }
            sort_descending(&mut list1)?;
            sort_descending(&mut list2)?;
            for (x, y) in list1.iter().zip(&list2) {
                let cmp = x.compare(y)?;
                if cmp != 0 {
                    return Ok(cmp);
                }
            }
            Ok(0)
        }
        _ => Ok(0),
    }
}

/// Sorts pair lists, the list that precedes first.
fn sort_descending(lists: &mut [PairList]) -> Result<(), Fail> {
    let length = lists.first().map(|list| list.0.len());
    if lists.iter().any(|list| Some(list.0.len()) != length) {
        return Err(Fail::Inconsistent);
    }
    lists.sort_by(|x, y| match y.compare(x) {
        Ok(cmp) => cmp.cmp(&0),
        Err(_) => Ordering::Equal,
    });
    Ok(())
}

/// Returns the reference descriptors of the substituent at `node`: the
/// descriptor that is most frequent at the first sphere of equivalent
/// nodes that has a descriptor, or both R and S for a tie.
fn reference_descriptors(
    g: &mut Digraph<'_>,
    rule: Rule,
    node: NodeId,
) -> Result<Vec<Reference>, Fail> {
    let mut level = vec![vec![node]];
    while !level.is_empty() {
        if let Some(found) = level.iter().find_map(|nodes| level_reference(g, nodes)) {
            return Ok(found);
        }
        level = next_level(g, rule, &level)?;
    }
    Ok(Vec::new())
}

/// Returns the reference of a set of equivalent nodes, or `None` if no node
/// of the set has an R or S descriptor.
fn level_reference(g: &Digraph<'_>, nodes: &[NodeId]) -> Option<Vec<Reference>> {
    let (right, left) = nodes.iter().map(|&n| Reference::of(g.node(n).aux)).fold(
        (0, 0),
        |(r, l), found| match found {
            Some(Reference::R) => (r + 1, l),
            Some(Reference::S) => (r, l + 1),
            None => (r, l),
        },
    );
    match right.cmp(&left) {
        _ if right + left == 0 => None,
        Ordering::Greater => Some(vec![Reference::R]),
        Ordering::Less => Some(vec![Reference::S]),
        Ordering::Equal => Some(vec![Reference::R, Reference::S]),
    }
}

/// Returns the next sphere of sets of equivalent nodes.
fn next_level(
    g: &mut Digraph<'_>,
    rule: Rule,
    level: &[Vec<NodeId>],
) -> Result<Vec<Vec<NodeId>>, Fail> {
    let sorter = rule.sorter();
    let mut next = Vec::new();
    for nodes in level {
        let mut grouped = Vec::new();
        for &node in nodes {
            let mut edges = g.non_terminal_out_edges(node)?;
            prioritize(g, node, &mut edges, true, &sorter)?;
            grouped.push(groups(g, &edges, &sorter)?);
        }
        let size = grouped.first().map_or(0, Vec::len);
        if grouped.iter().any(|groups| groups.len() != size) {
            return Err(Fail::Inconsistent);
        }
        for at in 0..size {
            let equivalent: Vec<NodeId> = grouped
                .iter()
                .flat_map(|groups| groups[at].iter().map(|&e| g.edge(e).end))
                .collect();
            if !equivalent.is_empty() {
                next.push(equivalent);
            }
        }
    }
    Ok(next)
}

/// Returns the children of `node` that the breadth-first walks of rules 4b
/// and 5 visit, in the order of `sorter`.
fn walk_children(g: &mut Digraph<'_>, node: NodeId, sorter: &[Rule]) -> Result<Vec<NodeId>, Fail> {
    let mut edges = g.edges_of(node)?;
    prioritize(g, node, &mut edges, true, sorter)?;
    Ok(edges
        .into_iter()
        .filter(|&e| g.edge(e).beg == node && !g.is_terminal(g.edge(e).end))
        .map(|e| g.edge(e).end)
        .collect())
}

/// Adds the descriptors of the substituent at `beg` to `list`, breadth
/// first, in the order of the rules with `rule` replaced by its replacement
/// for the reference of `list`.
fn fill_pairs(
    g: &mut Digraph<'_>,
    rule: Rule,
    beg: NodeId,
    list: &mut PairList,
) -> Result<(), Fail> {
    let replacement = match rule {
        Rule::R5(_) => Rule::R5(Some(list.reference())),
        _ => Rule::R4b(Some(list.reference())),
    };
    let sorter = rule.replaced_by(replacement);
    let mut queue = vec![beg];
    let mut at = 0;
    while let Some(&node) = queue.get(at) {
        at += 1;
        list.add(g.node(node).aux);
        queue.extend(walk_children(g, node, &sorter)?);
    }
    Ok(())
}

/// Compares two substituents breadth first: at the first pair of nodes
/// where one has a descriptor like its reference and the other does not,
/// the like descriptor precedes.
fn compare_pairs(
    g: &mut Digraph<'_>,
    rule: Rule,
    a: NodeId,
    b: NodeId,
    a_reference: Reference,
    b_reference: Reference,
) -> Result<i32, Fail> {
    let a_sorter = rule.replaced_by(Rule::R4b(Some(a_reference)));
    let b_sorter = rule.replaced_by(Rule::R4b(Some(b_reference)));
    let mut a_queue = vec![a];
    let mut b_queue = vec![b];
    let mut at = 0;
    while let (Some(&x), Some(&y)) = (a_queue.get(at), b_queue.get(at)) {
        at += 1;
        let x_like = Reference::of(g.node(x).aux) == Some(a_reference);
        let y_like = Reference::of(g.node(y).aux) == Some(b_reference);
        match (x_like, y_like) {
            (true, false) => return Ok(1),
            (false, true) => return Ok(-1),
            _ => {}
        }
        a_queue.extend(walk_children(g, x, &a_sorter)?);
        b_queue.extend(walk_children(g, y, &b_sorter)?);
    }
    Ok(0)
}

/// Rule 5: R precedes S. Returns ±2 where the result makes a centre
/// pseudo-asymmetric.
fn rule5(
    g: &mut Digraph<'_>,
    reference: Option<Reference>,
    a: EdgeId,
    b: EdgeId,
) -> Result<i32, Fail> {
    let rule = Rule::R5(reference);
    if !at_root(g, a, b) {
        return Ok(compare_by_reference(g, reference, a, b));
    }
    let (a_end, b_end) = (g.edge(a).end, g.edge(b).end);
    let mut lists = [Reference::R, Reference::S, Reference::R, Reference::S].map(PairList::new);
    let [ra, sa, rb, sb] = &mut lists;
    fill_pairs(g, rule, a_end, ra)?;
    fill_pairs(g, rule, a_end, sa)?;
    fill_pairs(g, rule, b_end, rb)?;
    fill_pairs(g, rule, b_end, sb)?;
    let by_r = ra.compare(rb)?;
    let by_s = sa.compare(sb)?;
    Ok(match by_r.cmp(&0) {
        Ordering::Less => {
            if by_s < 0 {
                -1
            } else {
                -2
            }
        }
        Ordering::Greater => {
            if by_s > 0 {
                1
            } else {
                2
            }
        }
        Ordering::Equal => 0,
    })
}
