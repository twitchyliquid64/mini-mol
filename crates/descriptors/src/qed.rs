//! QED, the quantitative estimate of drug-likeness of Bickerton, Paolini,
//! Besnard, Muresan and Hopkins (Nat. Chem. 2012, 4, 90–98), as RDKit
//! calculates it.
//!
//! QED maps eight properties to a desirability between 0 and 1 each, with
//! an asymmetric double sigmoid (ADS) function, and returns their weighted
//! geometric mean.

use std::sync::LazyLock;

use mm_core::AtomId;
use mm_query::{MatchOptions, Query, Target};

use crate::Descriptors;
use crate::data::qed::{self, Ads};
use crate::lipinski::pattern;
use crate::tpsa::PolarAtoms;

static ACCEPTORS: LazyLock<Vec<Query>> =
    LazyLock::new(|| qed::ACCEPTORS.iter().map(|s| pattern(s)).collect());
static ALERTS: LazyLock<Vec<Query>> =
    LazyLock::new(|| qed::ALERTS.iter().map(|s| pattern(s)).collect());
static ALIPHATIC_RING_ATOM: LazyLock<Query> = LazyLock::new(|| pattern(qed::ALIPHATIC_RING_ATOM));

/// The weights of the eight properties of QED.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum QedWeights {
    /// The mean weights of Bickerton et al. This is the default, as in
    /// RDKit's `QED.qed`.
    #[default]
    Mean,
    /// The maximal weights (RDKit's `QED.weights_max`).
    Max,
    /// The same weight for each property (RDKit's `QED.weights_none`).
    Unweighted,
}

/// The eight properties of a molecule that QED uses, as RDKit's
/// `QED.properties` calculates them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QedProperties {
    /// The molecular weight ([`Descriptors::molecular_weight`]).
    pub molecular_weight: f64,
    /// The Crippen log P ([`Descriptors::crippen_log_p`]).
    pub log_p: f64,
    /// The number of acceptors by the patterns of QED. These differ from
    /// [`Descriptors::hbond_acceptors`].
    pub acceptors: usize,
    /// The number of donors ([`Descriptors::hbond_donors`]).
    pub donors: usize,
    /// The polar surface area of nitrogen and oxygen ([`Descriptors::tpsa`]).
    pub polar_surface_area: f64,
    /// The number of rotatable bonds ([`Descriptors::rotatable_bonds`]).
    pub rotatable_bonds: usize,
    /// The number of rings that remain when every aliphatic ring atom
    /// with a neighbour that is not aromatic is removed.
    pub aromatic_rings: usize,
    /// The number of structural alerts that match.
    pub alerts: usize,
}

impl QedProperties {
    /// Returns the properties in the order of the ADS parameters.
    fn values(&self) -> [f64; 8] {
        [
            self.molecular_weight,
            self.log_p,
            self.acceptors as f64,
            self.donors as f64,
            self.polar_surface_area,
            self.rotatable_bonds as f64,
            self.aromatic_rings as f64,
            self.alerts as f64,
        ]
    }
}

impl Descriptors {
    /// Returns QED, the quantitative estimate of drug-likeness, as RDKit's
    /// `QED.qed`, `QED.weights_max` or `QED.weights_none`. The value is
    /// between 0 and 1. A larger value is more drug-like.
    ///
    /// Returns `None` if the molecular weight is not known
    /// ([`molecular_weight`](Self::molecular_weight)).
    pub fn qed(&self, weights: QedWeights) -> Option<f64> {
        let weights = match weights {
            QedWeights::Mean => qed::WEIGHTS_MEAN,
            QedWeights::Max => qed::WEIGHTS_MAX,
            QedWeights::Unweighted => qed::WEIGHTS_NONE,
        };
        let properties = self.qed_properties()?.values();
        let (sum, total) = properties.iter().zip(&qed::ADS).zip(weights).fold(
            (0.0, 0.0),
            |(sum, total), ((&x, ads), weight)| {
                (sum + weight * desirability(x, ads).ln(), total + weight)
            },
        );
        Some((sum / total).exp())
    }

    /// Returns the eight properties of a molecule that QED uses, as RDKit's
    /// `QED.properties`. Returns `None` if the molecular weight is not
    /// known.
    pub fn qed_properties(&self) -> Option<QedProperties> {
        *self.qed.get_or_init(|| {
            let target = self.target();
            let count = |query: &Query| query.matches(&target, MatchOptions::default()).count();
            Some(QedProperties {
                molecular_weight: self.molecular_weight()?,
                log_p: self.crippen_log_p(),
                acceptors: ACCEPTORS.iter().map(count).sum(),
                donors: self.hbond_donors(),
                polar_surface_area: self.tpsa(PolarAtoms::NitrogenOxygen),
                rotatable_bonds: self.rotatable_bonds(),
                aromatic_rings: self.qed_aromatic_rings(&target),
                alerts: ALERTS.iter().filter(|q| q.has_match(&target)).count(),
            })
        })
    }

    /// Returns the number of rings that remain when the atoms that match
    /// [`qed::ALIPHATIC_RING_ATOM`] are removed. The number is the cycle
    /// rank of the remaining graph, which is the size of its smallest set
    /// of smallest rings, as RDKit's `findSSSR` counts it.
    fn qed_aromatic_rings(&self, target: &Target<'_>) -> usize {
        let molecule = &self.molecule;
        let removed: Vec<AtomId> = ALIPHATIC_RING_ATOM
            .matches(target, MatchOptions::default())
            .map(|found| found.atoms()[0])
            .collect();
        let kept = |id: AtomId| !removed.contains(&id);
        let atoms: Vec<AtomId> = molecule
            .atoms()
            .map(|a| a.id())
            .filter(|&a| kept(a))
            .collect();
        let bonds: Vec<(AtomId, AtomId)> = molecule
            .bonds()
            .map(|bond| bond.atoms())
            .filter(|&(a, b)| kept(a) && kept(b))
            .collect();
        // The cycle rank is the number of bonds, minus the number of atoms,
        // plus the number of connected components. A union-find counts the
        // components: each bond that joins two components reduces the
        // count by one.
        let mut parent: Vec<usize> = (0..molecule.len()).collect();
        let joins = bonds.iter().fold(0, |joins, &(a, b)| {
            let (ra, rb) = (root(&mut parent, a.index()), root(&mut parent, b.index()));
            parent[ra] = rb;
            joins + usize::from(ra != rb)
        });
        let components = atoms.len() - joins;
        bonds.len() + components - atoms.len()
    }
}

/// Returns the representative of the set of `i` in a union-find.
fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// Returns the desirability of the value `x` of a property: the ADS
/// function, divided by its maximum.
fn desirability(x: f64, p: &Ads) -> f64 {
    let rise = 1.0 + (-(x - p.c + p.d / 2.0) / p.e).exp();
    let fall = 1.0 + (-(x - p.c - p.d / 2.0) / p.f).exp();
    (p.a + p.b / rise * (1.0 - 1.0 / fall)) / p.d_max
}
