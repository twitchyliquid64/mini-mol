//! Protonation states in water at a given pH: [`ionisable_sites`] and
//! [`protonate`]. The documentation of [`protonate`] describes the model.

use std::fmt;
use std::sync::LazyLock;

use mm_core::{AtomId, AtomMap, Molecule, UnknownHydrogens};
use mm_query::{MatchOptions, Query, Target, Uniqueness};

use crate::charges::{moved, pattern};
use crate::data::pka::{IONISABLE_GROUPS, SHIFTS};

/// The pH of an aqueous solution, from 0 to 14.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Ph(f64);

impl Ph {
    /// The pH of blood, 7.4.
    pub const PHYSIOLOGICAL: Ph = Ph(7.4);

    /// Returns the pH with the value `value`.
    ///
    /// # Errors
    ///
    /// Returns [`PhOutOfRange`] if `value` is not a finite number from 0 to
    /// 14.
    pub fn new(value: f64) -> Result<Ph, PhOutOfRange> {
        (0.0..=14.0)
            .contains(&value)
            .then_some(Ph(value))
            .ok_or(PhOutOfRange(value))
    }

    /// Returns the value of the pH.
    pub fn value(self) -> f64 {
        self.0
    }
}

impl fmt::Display for Ph {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "pH {}", self.0)
    }
}

/// The error of [`Ph::new`]: the value is not a finite number from 0 to 14.
#[derive(Debug, Clone, Copy, PartialEq, thiserror::Error)]
#[error("the pH {0} is not a number from 0 to 14")]
pub struct PhOutOfRange(pub f64);

/// The pKa of a site: the pH at which half of the site is charged.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Pka(pub(crate) f64);

impl Pka {
    /// Returns the value of the pKa.
    pub fn value(self) -> f64 {
        self.0
    }
}

impl fmt::Display for Pka {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:.1}", self.0)
    }
}

/// The kind of an ionisable site.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum IonisableKind {
    /// The site has a hydrogen in the neutral form. Above its pKa, the site
    /// loses the hydrogen and becomes negative.
    Acid,
    /// The site has no charge in the neutral form. Below its pKa, the site
    /// gains a hydrogen and becomes positive.
    Base,
}

impl IonisableKind {
    /// Returns the name of the kind: "acid" or "base".
    pub fn name(self) -> &'static str {
        match self {
            IonisableKind::Acid => "acid",
            IonisableKind::Base => "base",
        }
    }

    /// Returns the direction in which a charge of the same kind shifts the
    /// pKa: up for an acid, down for a base.
    fn shift_sign(self) -> f64 {
        match self {
            IonisableKind::Acid => 1.0,
            IonisableKind::Base => -1.0,
        }
    }

    /// Returns how far `ph` is on the charged side of `pka`, in pKa units.
    /// The value is negative if `ph` is on the neutral side.
    fn drive(self, pka: f64, ph: Ph) -> f64 {
        match self {
            IonisableKind::Acid => ph.0 - pka,
            IonisableKind::Base => pka - ph.0,
        }
    }
}

/// An atom that gains or loses a hydrogen in water, with the pKa of its
/// group.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IonisableSite {
    pub(crate) atom: AtomId,
    pub(crate) kind: IonisableKind,
    pub(crate) group: &'static str,
    pub(crate) pka: Pka,
}

impl IonisableSite {
    /// Returns the atom that gains or loses the hydrogen.
    pub fn atom(&self) -> AtomId {
        self.atom
    }

    /// Returns whether the site is an acid or a base.
    pub fn kind(&self) -> IonisableKind {
        self.kind
    }

    /// Returns the name of the group of the site, such as "carboxylic acid"
    /// or "pyridine".
    pub fn group(&self) -> &'static str {
        self.group
    }

    /// Returns the pKa of the group, with no shift from other charges.
    pub fn pka(&self) -> Pka {
        self.pka
    }
}

/// An ionisable site in the result of [`protonate`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SiteState {
    pub(crate) site: IonisableSite,
    pub(crate) pka: Pka,
    pub(crate) ph: Ph,
    pub(crate) charged: bool,
}

impl SiteState {
    /// Returns the site.
    pub fn site(&self) -> &IonisableSite {
        &self.site
    }

    /// Returns the pKa of the site with the shifts from the charges of the
    /// other sites of the result.
    pub fn pka(&self) -> Pka {
        self.pka
    }

    /// Returns whether the site is charged in the result.
    pub fn is_charged(&self) -> bool {
        self.charged
    }

    /// Returns the fraction of the site that is charged at the pH of the
    /// result, from the Henderson–Hasselbalch equation with the shifted
    /// pKa. A value near 0.5 shows a site that has both states in similar
    /// amounts.
    pub fn charged_fraction(&self) -> f64 {
        let drive = self.site.kind.drive(self.pka.0, self.ph);
        1.0 / (1.0 + 10f64.powf(-drive))
    }
}

/// The result of [`protonate`]: the molecule in its main protonation state,
/// and the state of each ionisable site.
#[derive(Debug, Clone)]
pub struct Protonation {
    molecule: Molecule,
    sites: Vec<SiteState>,
}

impl Protonation {
    /// Returns the molecule in its main protonation state.
    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    /// Returns the molecule in its main protonation state.
    pub fn into_molecule(self) -> Molecule {
        self.molecule
    }

    /// Returns the ionisable sites, in the order of their atoms.
    pub fn sites(&self) -> &[SiteState] {
        &self.sites
    }
}

/// A group of [`IONISABLE_GROUPS`] with its pattern.
struct Group {
    name: &'static str,
    kind: IonisableKind,
    pattern: Query,
    pka: Pka,
}

/// The groups of [`IONISABLE_GROUPS`], in the same order.
static GROUPS: LazyLock<Vec<Group>> = LazyLock::new(|| {
    IONISABLE_GROUPS
        .iter()
        .map(|&(name, kind, smarts, pka)| Group {
            name,
            kind,
            pattern: pattern(name, smarts),
            pka: Pka(pka),
        })
        .collect()
});

/// Returns the ionisable sites of `molecule`, with the pKa of each group.
///
/// The sites are those of the neutral form of the molecule
/// ([`mm_algo::neutralise`]), so a carboxylate is an acid site in the same
/// way as a carboxylic acid. Each atom is the site of one group at most.
/// The sites are in the order of their atoms. Each [`AtomId`] refers to the
/// molecule after its plain hydrogen atoms become hydrogen counts, which is
/// the input molecule if it has no plain hydrogen atoms.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn ionisable_sites(molecule: &Molecule) -> Result<Vec<IonisableSite>, UnknownHydrogens> {
    let neutral = mm_algo::neutralise(&molecule.fold_hydrogens()?.into_molecule());
    Ok(sites_of(&neutral))
}

/// Returns the ionisable sites of `neutral`, a molecule in its neutral form
/// with known hydrogen counts.
fn sites_of(neutral: &Molecule) -> Vec<IonisableSite> {
    let target = Target::new(neutral).expect("the hydrogen counts are known");
    let mut found: Vec<(AtomId, usize)> = GROUPS
        .iter()
        .enumerate()
        .flat_map(|(at, group)| {
            let last = group.pattern.atoms().last().expect("a pattern has atoms");
            // Every map, not one map for each set of atoms. In a
            // symmetric group, such as piperazine, two maps cover the same
            // atoms with a different site.
            let options = MatchOptions {
                uniqueness: Uniqueness::Mapping,
                ..MatchOptions::default()
            };
            group
                .pattern
                .matches(&target, options)
                .map(move |found| (found[last], at))
        })
        // A charge that the neutral form keeps is not a site.
        .filter(|&(atom, _)| neutral.atom(atom).charge == 0)
        .collect();
    // For each atom, keep the first group in the list.
    found.sort_unstable();
    found.dedup_by_key(|(atom, _)| *atom);
    found
        .into_iter()
        .map(|(atom, at)| {
            let group = &GROUPS[at];
            IonisableSite {
                atom,
                kind: group.kind,
                group: group.name,
                pka: group.pka,
            }
        })
        .collect()
}

/// Returns `molecule` in its main protonation state in water at `ph`, with
/// the state of each ionisable site.
///
/// Each acid site with a pKa below the pH loses a hydrogen, and each base
/// site with a pKa above the pH gains one. A charge shifts the pKa of the
/// sites of the same kind near it.
///
/// The model is a set of rules with a table of pKa values. It has three
/// steps:
///
/// 1. **Neutral form.** [`mm_algo::neutralise`] removes each charge that a
///    change of a hydrogen count can remove. The result therefore does not
///    depend on the charges of the input: acetic acid and acetate give the
///    same result.
/// 2. **Sites.** A table of ionisable groups, each with a SMARTS pattern of
///    its neutral form and a pKa, gives the acid and base sites of the
///    neutral form.
/// 3. **Titration.** The sites change their charge one at a time. At each
///    step, the site that is furthest on the charged side of its pKa
///    changes. Each charge then shifts the pKa of the sites with the same
///    kind that are near it: a second proton is harder to remove from a
///    phosphate, and a second nitrogen of piperazine is harder to protonate.
///    The titration stops when no remaining site has a pKa on the charged
///    side of the pH.
///
/// The model does not include these effects:
///
/// - the effect of a charge on a site of the other kind, as in a
///   zwitterion;
/// - the effect of a charge that the neutral form keeps, such as that of a
///   quaternary ammonium;
/// - the effect of substituents on the pKa of a group, except where the
///   table has a separate group;
/// - tautomers. The sites are those of the tautomer of the input.
///
/// The result depends only on the compound, not on its charges in the
/// input. At pH 7.4, acetic acid and acetate both give acetate, and the
/// neutral and the zwitterionic forms of glycine both give the
/// zwitterion. A charge that a change of a hydrogen count cannot remove,
/// such as that of a quaternary ammonium or a nitro group, does not change.
///
/// The atoms stay in the same order. Plain hydrogen atoms become hydrogen
/// counts.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn protonate(molecule: &Molecule, ph: Ph) -> Result<Protonation, UnknownHydrogens> {
    let neutral = mm_algo::neutralise(&molecule.fold_hydrogens()?.into_molecule());
    let sites = sites_of(&neutral);
    let titration = Titration::new(&neutral, &sites);
    let charged = titration.run(ph);
    let molecule = moved(
        &neutral,
        sites
            .iter()
            .zip(&charged)
            .filter(|&(_, &on)| on)
            .map(|(site, _)| match site.kind {
                IonisableKind::Acid => (site.atom, -1),
                IonisableKind::Base => (site.atom, 1),
            }),
    );
    let states = sites
        .iter()
        .zip(&titration.shifted(&charged))
        .zip(&charged)
        .map(|((&site, &pka), &charged)| SiteState {
            site,
            pka: Pka(pka),
            ph,
            charged,
        })
        .collect();
    Ok(Protonation {
        molecule,
        sites: states,
    })
}

/// The sites of a molecule, and the number of bonds between each pair of
/// sites.
struct Titration<'s> {
    sites: &'s [IonisableSite],
    /// For each site, the number of bonds to each other site, or `None` if
    /// the other site is more than [`SHIFTS`]`.len()` bonds away.
    bonds: Vec<Vec<Option<usize>>>,
    /// The canonical rank of each site. Of two sites with the same drive,
    /// the site with the lower rank changes first, so that the result does
    /// not depend on the order of the atoms.
    ranks: Vec<u32>,
}

impl<'s> Titration<'s> {
    fn new(molecule: &Molecule, sites: &'s [IonisableSite]) -> Titration<'s> {
        let bonds = sites
            .iter()
            .map(|site| {
                let from = bonds_from(molecule, site.atom, SHIFTS.len());
                sites.iter().map(|other| from[other.atom]).collect()
            })
            .collect();
        let ranks = if sites.len() > 1 {
            let ranking = molecule
                .canonical_ranking()
                .expect("the hydrogen counts are known");
            sites.iter().map(|site| ranking.rank(site.atom)).collect()
        } else {
            vec![0; sites.len()]
        };
        Titration {
            sites,
            bonds,
            ranks,
        }
    }

    /// Returns the pKa of each site with the shifts from the charged sites
    /// of `charged`. A site does not shift its own pKa.
    fn shifted(&self, charged: &[bool]) -> Vec<f64> {
        self.sites
            .iter()
            .zip(&self.bonds)
            .map(|(site, bonds)| {
                let shift: f64 = self
                    .sites
                    .iter()
                    .zip(charged)
                    .zip(bonds)
                    .filter(|&((other, &on), _)| on && other.kind == site.kind)
                    .filter_map(|(_, &bonds)| bonds.filter(|&n| n > 0))
                    .map(|n| SHIFTS[n - 1])
                    .sum();
                site.pka.0 + site.kind.shift_sign() * shift
            })
            .collect()
    }

    /// Returns which sites are charged at `ph`.
    fn run(&self, ph: Ph) -> Vec<bool> {
        let mut charged = vec![false; self.sites.len()];
        // Each step charges one site, so the loop ends.
        while let Some(next) = self.next(&charged, ph) {
            charged[next] = true;
        }
        charged
    }

    /// Returns the position of the uncharged site that is furthest on the
    /// charged side of its shifted pKa at `ph`, or `None` if no uncharged
    /// site is on the charged side.
    fn next(&self, charged: &[bool], ph: Ph) -> Option<usize> {
        self.sites
            .iter()
            .zip(self.shifted(charged))
            .zip(charged)
            .zip(&self.ranks)
            .enumerate()
            .filter_map(|(at, (((site, pka), &on), &rank))| {
                let drive = site.kind.drive(pka, ph);
                (!on && drive > 0.0).then_some((at, drive, rank))
            })
            // The highest drive, then the lowest rank.
            .max_by(|a, b| a.1.total_cmp(&b.1).then(b.2.cmp(&a.2)))
            .map(|(at, _, _)| at)
    }
}

/// Returns the number of bonds on the shortest path from `from` to each
/// atom of `molecule`, or `None` for an atom that is more than `limit`
/// bonds away.
fn bonds_from(molecule: &Molecule, from: AtomId, limit: usize) -> AtomMap<Option<usize>> {
    let mut found = AtomMap::new(molecule, None);
    found[from] = Some(0);
    let mut shell = vec![from];
    for distance in 1..=limit {
        let mut next = Vec::new();
        for id in shell {
            for neighbour in molecule.atom(id).neighbours() {
                if found[neighbour.id()].is_none() {
                    found[neighbour.id()] = Some(distance);
                    next.push(neighbour.id());
                }
            }
        }
        shell = next;
    }
    found
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_pattern_is_valid() {
        assert_eq!(GROUPS.len(), IONISABLE_GROUPS.len());
    }

    #[test]
    fn a_ph_outside_the_range_is_an_error() {
        assert_eq!(Ph::new(-0.5), Err(PhOutOfRange(-0.5)));
        assert!(Ph::new(f64::NAN).is_err());
        assert_eq!(Ph::new(7.4).map(Ph::value), Ok(7.4));
    }
}
