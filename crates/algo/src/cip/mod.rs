//! CIP labels: the R/S labels of stereocentres and the E/Z labels of double
//! bonds, by the Cahn–Ingold–Prelog rules: [`cip_labels`].
//!
//! The implementation follows the CIP labeler of RDKit
//! (`Code/GraphMol/CIPLabeler`), which follows the Centres library of John
//! Mayfield and the rules of Hanson et al. (2018), "Algorithmic analysis of
//! Cahn–Ingold–Prelog rules of stereochemistry", J. Chem. Inf. Model. 58,
//! 1755–1765. It uses rules 1a, 1b, 2, 3, 4a, 4b, 4c, 5 and 6, so it also
//! labels pseudo-asymmetric centres (r/s) and centres whose substituents
//! differ only in their stereo. RDKit: Copyright (C) 2020 Schrödinger, LLC,
//! and the Centres authors. BSD 3-Clause licence.

mod digraph;
mod mancude;
mod rules;

use std::fmt;

use mm_core::{
    AtomId, AtomMap, BondId, BondMap, Geometry, Molecule, Neighbour, Tetrahedral, UnknownHydrogens,
    Winding,
};

use digraph::{Digraph, Kind, NodeId, ORIGIN, Prepared};
use rules::{ALL, CONSTITUTIONAL, Rule, groups, prioritize};

/// The CIP label of a tetrahedral stereocentre.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CentreLabel {
    /// Rectus: the substituents in order of priority run clockwise, viewed
    /// with the lowest priority away from the viewer.
    R,
    /// Sinister: the substituents in order of priority run anticlockwise.
    S,
    /// Pseudo-asymmetric r: rule 5 (R before S) decides the priority.
    PseudoR,
    /// Pseudo-asymmetric s.
    PseudoS,
}

impl fmt::Display for CentreLabel {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            CentreLabel::R => "R",
            CentreLabel::S => "S",
            CentreLabel::PseudoR => "r",
            CentreLabel::PseudoS => "s",
        })
    }
}

/// The CIP label of a double bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DoubleBondLabel {
    /// Entgegen: the substituents of highest priority at the two ends are on
    /// opposite sides.
    E,
    /// Zusammen: the substituents of highest priority are on the same side.
    Z,
    /// The substituents of highest priority are on opposite sides, and rule
    /// 5 decides the priority at one end only.
    SeqTrans,
    /// The substituents of highest priority are on the same side, and rule
    /// 5 decides the priority at one end only.
    SeqCis,
}

impl fmt::Display for DoubleBondLabel {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            DoubleBondLabel::E => "E",
            DoubleBondLabel::Z => "Z",
            DoubleBondLabel::SeqTrans => "seqTrans",
            DoubleBondLabel::SeqCis => "seqCis",
        })
    }
}

/// The CIP labels of a molecule: one for each stated configuration that
/// the rules can label.
#[derive(Debug, Clone)]
pub struct CipLabels {
    centres: AtomMap<Option<CentreLabel>>,
    bonds: BondMap<Option<DoubleBondLabel>>,
}

impl CipLabels {
    /// Returns the label of the stereocentre `atom`, or `None` if the atom
    /// has no stated configuration or the configuration has no label.
    pub fn centre(&self, atom: AtomId) -> Option<CentreLabel> {
        self.centres.get(atom).copied().flatten()
    }

    /// Returns the label of the double bond `bond`, or `None` if the bond
    /// has no stated configuration or the configuration has no label.
    pub fn bond(&self, bond: BondId) -> Option<DoubleBondLabel> {
        self.bonds.get(bond).copied().flatten()
    }

    /// Returns each labelled stereocentre with its label, in the order of
    /// the atoms.
    pub fn centres(&self) -> impl Iterator<Item = (AtomId, CentreLabel)> + '_ {
        self.centres
            .iter()
            .filter_map(|(id, label)| label.map(|label| (id, label)))
    }

    /// Returns each labelled double bond with its label, in the order of
    /// the bonds.
    pub fn bonds(&self) -> impl Iterator<Item = (BondId, DoubleBondLabel)> + '_ {
        self.bonds
            .iter()
            .filter_map(|(id, label)| label.map(|label| (id, label)))
    }
}

/// A descriptor of a configuration, or of a node of a digraph during the
/// labelling.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Descriptor {
    /// No configuration.
    None,
    /// The rules cannot rank the substituents.
    Unknown,
    /// The configuration is not stereogenic.
    Ns,
    R,
    S,
    PseudoR,
    PseudoS,
    E,
    Z,
    SeqCis,
    SeqTrans,
}

/// The reason that a configuration gets no label.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fail {
    /// The digraph needs more nodes than the limit.
    TooManyNodes,
    /// The rules need more comparisons than the limit.
    TooManyComparisons,
    /// The digraph is not in the state that the rules expect. RDKit raises
    /// an error in the same places.
    Inconsistent,
}

/// A stated configuration of the molecule.
#[derive(Debug, Clone, Copy)]
enum Configuration {
    Centre(Tetrahedral),
    DoubleBond {
        bond: BondId,
        /// The two atoms of the bond, in the order of the bond.
        foci: [AtomId; 2],
        /// The reference neighbour at each end, in the same order.
        references: (AtomId, AtomId),
        geometry: Geometry,
    },
}

impl Configuration {
    /// Returns the atoms that carry the configuration.
    fn foci(&self) -> Vec<AtomId> {
        match self {
            Configuration::Centre(centre) => vec![centre.centre()],
            Configuration::DoubleBond { foci, .. } => foci.to_vec(),
        }
    }

    /// Returns the label of the configuration by `rules`, with the root at
    /// the first focus.
    fn label(&self, g: &mut Digraph<'_>, rules: &[Rule]) -> Result<Descriptor, Fail> {
        if g.root() != ORIGIN {
            g.change_root(ORIGIN)?;
        }
        self.label_at(g, ORIGIN, rules)
    }

    /// Returns the label of the configuration by `rules`, with the root at
    /// `node`, a node of a focus.
    fn label_at(
        &self,
        g: &mut Digraph<'_>,
        node: NodeId,
        rules: &[Rule],
    ) -> Result<Descriptor, Fail> {
        match *self {
            Configuration::Centre(centre) => {
                g.change_root(node)?;
                label_centre(g, &centre, node, rules)
            }
            Configuration::DoubleBond {
                foci,
                references,
                geometry,
                ..
            } => label_double_bond(g, foci, references, geometry, node, rules),
        }
    }
}

/// Returns the parity of `order` as a permutation of `reference`: `Some(true)`
/// for an odd permutation, `Some(false)` for an even one, and `None` if the
/// two are not permutations of each other.
fn is_odd_permutation(order: &[usize], reference: &[usize]) -> Option<bool> {
    let positions: Option<Vec<usize>> = order
        .iter()
        .map(|x| reference.iter().position(|y| y == x))
        .collect();
    let positions = positions?;
    let inversions = positions
        .iter()
        .enumerate()
        .flat_map(|(i, a)| positions[i + 1..].iter().map(move |b| a > b))
        .filter(|&inverted| inverted)
        .count();
    Some(inversions % 2 == 1)
}

/// Labels a tetrahedral centre with the root at `node`, as
/// `Tetrahedral::label` of RDKit does.
fn label_centre(
    g: &mut Digraph<'_>,
    centre: &Tetrahedral,
    node: NodeId,
    rules: &[Rule],
) -> Result<Descriptor, Fail> {
    let mut edges = g.edges_of(node)?;
    if edges.len() < 3 {
        return Ok(Descriptor::Ns);
    }
    let mut priority = prioritize(g, node, &mut edges, true, rules)?;
    if !priority.unique {
        if edges.len() != 4 || rules.len() == CONSTITUTIONAL.len() {
            return Ok(Descriptor::Unknown);
        }
        // Rule 6: take one of the tied substituents as the reference.
        let partition = groups(g, &edges, rules)?;
        match partition.len() {
            2 => {
                g.rule6_reference = g.end(edges[1]).atom;
                priority = prioritize(g, node, &mut edges, true, rules)?;
                g.rule6_reference = None;
            }
            1 => {
                // A centre with S4 symmetry. It is stereogenic only if the
                // two references give the same order.
                g.rule6_reference = g.end(edges[0]).atom;
                prioritize(g, node, &mut edges, true, rules)?;
                let first = edges.clone();
                g.rule6_reference = g.end(edges[1]).atom;
                priority = prioritize(g, node, &mut edges, true, rules)?;
                g.rule6_reference = None;
                if is_odd_permutation(&first, &edges).ok_or(Fail::Inconsistent)? {
                    return Ok(Descriptor::Unknown);
                }
            }
            _ => {}
        }
        if !priority.unique {
            return Ok(Descriptor::Unknown);
        }
    }

    // The neighbours in order of priority. The implicit hydrogen or the lone
    // pair has the lowest priority, as in RDKit.
    let atoms = edges
        .iter()
        .map(|&e| g.end(e))
        .filter(|end| !matches!(end.kind, Kind::BondDuplicate | Kind::ImplicitHydrogen))
        .filter_map(|end| end.atom)
        .map(Neighbour::Atom);
    let mut rest: Vec<Neighbour> = centre
        .neighbours()
        .into_iter()
        .filter(|n| !matches!(n, Neighbour::Atom(_)))
        .collect();
    rest.sort();
    let order: Vec<Neighbour> = atoms.chain(rest).collect();
    let order: [Neighbour; 4] = order.try_into().map_err(|_| Fail::Inconsistent)?;
    let winding = centre.winding_of(order).ok_or(Fail::Inconsistent)?;
    // Viewed from the substituent of highest priority, the other three run
    // in `winding`. Clockwise from there is R.
    Ok(match (winding, priority.pseudo_asymmetric) {
        (Winding::Clockwise, false) => Descriptor::R,
        (Winding::Anticlockwise, false) => Descriptor::S,
        (Winding::Clockwise, true) => Descriptor::PseudoR,
        (Winding::Anticlockwise, true) => Descriptor::PseudoS,
    })
}

/// Labels a double bond with the root at `root1`, a node of one end of the
/// bond, as `Sp2Bond::label` of RDKit does.
fn label_double_bond(
    g: &mut Digraph<'_>,
    foci: [AtomId; 2],
    references: (AtomId, AtomId),
    geometry: Geometry,
    root1: NodeId,
    rules: &[Rule],
) -> Result<Descriptor, Fail> {
    let constitutional = rules.len() == CONSTITUTIONAL.len();
    let is_internal = |g: &Digraph<'_>, e: usize| {
        let edge = g.edge(e);
        let (x, y) = (g.node(edge.beg).atom, g.node(edge.end).atom);
        (x == Some(foci[0]) && y == Some(foci[1])) || (x == Some(foci[1]) && y == Some(foci[0]))
    };
    let first_edges = g.edges_of(root1)?;
    let Some(internal) = first_edges.iter().copied().find(|&e| {
        let edge = g.edge(e);
        !g.node(edge.beg).is_duplicate() && !g.node(edge.end).is_duplicate() && is_internal(g, e)
    }) else {
        return Ok(Descriptor::Unknown);
    };
    let root2 = g.edge(internal).other(root1);
    let mut edges1: Vec<usize> = first_edges
        .into_iter()
        .filter(|&e| !is_internal(g, e))
        .collect();
    let mut edges2: Vec<usize> = g
        .edges_of(root2)?
        .into_iter()
        .filter(|&e| !is_internal(g, e))
        .collect();
    if edges1.is_empty() || edges2.is_empty() {
        return Ok(Descriptor::Ns);
    }
    let (mut carrier1, mut carrier2) = references;
    if g.node(root1).atom == Some(foci[1]) {
        std::mem::swap(&mut carrier1, &mut carrier2);
    }
    let mut geometry = geometry;

    g.change_root(root1)?;
    let priority1 = prioritize(g, root1, &mut edges1, true, rules)?;
    if !priority1.unique && !constitutional {
        return Ok(Descriptor::Unknown);
    }
    if edges1.len() > 1 && g.end(edges1[0]).atom != Some(carrier1) {
        geometry = geometry.reversed();
    }
    g.change_root(root2)?;
    let priority2 = prioritize(g, root2, &mut edges2, true, rules)?;
    if !priority2.unique || !priority1.unique {
        return Ok(Descriptor::Unknown);
    }
    if edges2.len() > 1 && g.end(edges2[0]).atom != Some(carrier2) {
        geometry = geometry.reversed();
    }
    let seq = priority1.pseudo_asymmetric != priority2.pseudo_asymmetric;
    Ok(match (geometry, seq) {
        (Geometry::Cis, false) => Descriptor::Z,
        (Geometry::Cis, true) => Descriptor::SeqCis,
        (Geometry::Trans, false) => Descriptor::E,
        (Geometry::Trans, true) => Descriptor::SeqTrans,
    })
}

/// Sets the auxiliary descriptors of the digraph of `centre`: the labels of
/// the other configurations of the molecule at their nodes, as `labelAux`
/// of RDKit does. Nodes further from the root are labelled first, because
/// their labels can decide the labels of nearer nodes.
fn label_aux(
    g: &mut Digraph<'_>,
    configurations: &[Configuration],
    centre: usize,
) -> Result<(), Fail> {
    let mut aux: Vec<(NodeId, Configuration)> = Vec::new();
    for (at, configuration) in configurations.iter().enumerate() {
        if at == centre {
            continue;
        }
        let foci = configuration.foci();
        if !foci.iter().any(|&focus| g.has_seen(focus)) {
            continue;
        }
        for node in g.nodes_of(foci[0])? {
            if g.node(node).is_duplicate() {
                continue;
            }
            let mut low = node;
            if let Some(&second) = foci.get(1) {
                for e in g.edges_to(node, second)? {
                    let other = g.edge(e).other(node);
                    if g.node(other).distance < g.node(node).distance {
                        low = other;
                    }
                }
            }
            if !g.node(low).is_duplicate() {
                aux.push((low, *configuration));
            }
        }
    }
    // The furthest nodes first. The sort is stable, as in RDKit.
    aux.sort_by_key(|&(node, _)| std::cmp::Reverse(g.node(node).distance));

    let mut pending: Vec<(NodeId, Descriptor)> = Vec::new();
    let mut previous = i32::MAX;
    for (node, configuration) in aux {
        let distance = g.node(node).distance;
        if distance < previous {
            for (n, label) in pending.drain(..) {
                g.set_aux(n, label);
            }
            previous = distance;
        }
        let label = configuration.label_at(g, node, &ALL)?;
        // A later configuration at the same node replaces an earlier one,
        // as in RDKit.
        pending.retain(|&(n, _)| n != node);
        pending.push((node, label));
    }
    for (n, label) in pending {
        g.set_aux(n, label);
    }
    Ok(())
}

/// Returns the label of configuration `at`, or `None` if the rules cannot
/// label it.
fn label_one(
    prepared: &Prepared<'_>,
    configurations: &[Configuration],
    at: usize,
) -> Result<Descriptor, Fail> {
    let configuration = configurations[at];
    let mut g = Digraph::new(prepared, configuration.foci()[0]);
    let found = configuration.label(&mut g, CONSTITUTIONAL)?;
    if found != Descriptor::Unknown {
        return Ok(found);
    }
    label_aux(&mut g, configurations, at)?;
    configuration.label(&mut g, &ALL)
}

/// Returns the CIP labels of the stated configurations of `molecule`.
///
/// A stereocentre gets R or S, or r or s if it is pseudo-asymmetric. A
/// double bond gets E or Z, or seqTrans or seqCis if rule 5 decides the
/// priority at one end only. A configuration gets no label if the rules
/// cannot rank its substituents, as at `C[C@H](C)O`, where two
/// substituents are the same. Only stated configurations get labels: the
/// function does not find stereocentres.
///
/// The labels are those of the CIP labeler of RDKit
/// (`rdCIPLabeler.AssignCIPLabels`), which implements the rules of the 2013
/// IUPAC recommendations with the corrections of Hanson et al. (2018).
/// A configuration that needs a very large search, as can happen in large
/// cage molecules, gets no label.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn cip_labels(molecule: &Molecule) -> Result<CipLabels, UnknownHydrogens> {
    molecule.check_hydrogens()?;
    let prepared = Prepared::new(molecule);
    let centres = molecule
        .stereocentres()
        .iter()
        .map(|&centre| Configuration::Centre(centre));
    let bonds = molecule.bonds().filter_map(|bond| {
        let stereo = bond.stereo()?;
        let (a, b) = bond.atoms();
        Some(Configuration::DoubleBond {
            bond: bond.id(),
            foci: [a, b],
            references: stereo.references(),
            geometry: stereo.geometry(),
        })
    });
    let configurations: Vec<Configuration> = centres.chain(bonds).collect();

    let mut labels = CipLabels {
        centres: AtomMap::new(molecule, None),
        bonds: BondMap::new(molecule, None),
    };
    for (at, configuration) in configurations.iter().enumerate() {
        // A configuration that the rules cannot label (`Fail`) gets no
        // label. The reason is not given to the caller, because "no label"
        // is the answer in each case.
        let found = label_one(&prepared, &configurations, at).unwrap_or(Descriptor::Unknown);
        match *configuration {
            Configuration::Centre(centre) => {
                labels.centres[centre.centre()] = match found {
                    Descriptor::R => Some(CentreLabel::R),
                    Descriptor::S => Some(CentreLabel::S),
                    Descriptor::PseudoR => Some(CentreLabel::PseudoR),
                    Descriptor::PseudoS => Some(CentreLabel::PseudoS),
                    _ => None,
                };
            }
            Configuration::DoubleBond { bond, .. } => {
                labels.bonds[bond] = match found {
                    Descriptor::E => Some(DoubleBondLabel::E),
                    Descriptor::Z => Some(DoubleBondLabel::Z),
                    Descriptor::SeqTrans => Some(DoubleBondLabel::SeqTrans),
                    Descriptor::SeqCis => Some(DoubleBondLabel::SeqCis),
                    _ => None,
                };
            }
        }
    }
    Ok(labels)
}
