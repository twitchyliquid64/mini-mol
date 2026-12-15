//! A generator of any kind: [`Kind`] and [`Generator`].

use mm_similarity::{BitFingerprint, CountFingerprint};

use crate::{
    AtomPairOptions, AtomPairs, BitInfo, MACCS_SIZE, Morgan, MorganOptions, PathOptions, Paths,
    Prepared, TorsionOptions, Torsions, maccs,
};

/// A kind of fingerprint.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Kind {
    /// The Morgan fingerprint (ECFP).
    Morgan,
    /// The Morgan fingerprint with the feature invariants (FCFP).
    FeatureMorgan,
    /// Atom pairs.
    AtomPairs,
    /// Topological torsions.
    Torsions,
    /// The MACCS keys.
    Maccs,
    /// The RDKit path fingerprint.
    Paths,
}

impl Kind {
    /// Every kind, in the order of this list.
    pub const ALL: [Kind; 6] = [
        Kind::Morgan,
        Kind::FeatureMorgan,
        Kind::AtomPairs,
        Kind::Torsions,
        Kind::Maccs,
        Kind::Paths,
    ];

    /// Returns the name of the kind, as the command line writes it:
    /// `morgan`, `feature-morgan`, `atom-pairs`, `torsions`, `maccs` or
    /// `paths`.
    pub fn name(self) -> &'static str {
        match self {
            Kind::Morgan => "morgan",
            Kind::FeatureMorgan => "feature-morgan",
            Kind::AtomPairs => "atom-pairs",
            Kind::Torsions => "torsions",
            Kind::Maccs => "maccs",
            Kind::Paths => "paths",
        }
    }
}

/// A fingerprint generator of any kind.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Generator {
    /// A Morgan generator, with atom or feature invariants.
    Morgan(Morgan),
    /// An atom pair generator.
    AtomPairs(AtomPairs),
    /// A topological torsion generator.
    Torsions(Torsions),
    /// The MACCS keys.
    Maccs,
    /// An RDKit path generator.
    Paths(Paths),
}

impl Generator {
    /// Returns the generator of `kind` with the default options of RDKit.
    /// The feature Morgan generator has the radius of the Morgan default.
    pub fn new(kind: Kind) -> Generator {
        let valid = "the default options are valid";
        match kind {
            Kind::Morgan => Generator::Morgan(Morgan::new(MorganOptions::default()).expect(valid)),
            Kind::FeatureMorgan => Generator::Morgan(
                Morgan::new(MorganOptions {
                    radius: MorganOptions::default().radius,
                    ..MorganOptions::fcfp4()
                })
                .expect(valid),
            ),
            Kind::AtomPairs => {
                Generator::AtomPairs(AtomPairs::new(AtomPairOptions::default()).expect(valid))
            }
            Kind::Torsions => {
                Generator::Torsions(Torsions::new(TorsionOptions::default()).expect(valid))
            }
            Kind::Maccs => Generator::Maccs,
            Kind::Paths => Generator::Paths(Paths::new(PathOptions::default()).expect(valid)),
        }
    }

    /// Returns the number of bits of the bit fingerprints.
    pub fn size(&self) -> u32 {
        match self {
            Generator::Morgan(g) => g.options().size,
            Generator::AtomPairs(g) => g.options().size,
            Generator::Torsions(g) => g.options().size,
            Generator::Maccs => MACCS_SIZE,
            Generator::Paths(g) => g.options().size,
        }
    }

    /// Returns the bit fingerprint of a molecule.
    pub fn bits(&self, prepared: &Prepared) -> BitFingerprint {
        match self {
            Generator::Morgan(g) => g.bits(prepared),
            Generator::AtomPairs(g) => g.bits(prepared),
            Generator::Torsions(g) => g.bits(prepared),
            Generator::Maccs => maccs(prepared),
            Generator::Paths(g) => g.bits(prepared),
        }
    }

    /// Returns the counts of the codes, not folded, or `None` for the MACCS
    /// keys, which have no codes.
    pub fn sparse_counts(&self, prepared: &Prepared) -> Option<CountFingerprint> {
        match self {
            Generator::Morgan(g) => Some(g.sparse_counts(prepared)),
            Generator::AtomPairs(g) => Some(g.sparse_counts(prepared)),
            Generator::Torsions(g) => Some(g.sparse_counts(prepared)),
            Generator::Maccs => None,
            Generator::Paths(g) => Some(g.sparse_counts(prepared)),
        }
    }

    /// Returns the bits and the environments of each bit, or `None` for the
    /// MACCS keys, which have no environments.
    pub fn explain(&self, prepared: &Prepared) -> Option<(BitFingerprint, BitInfo)> {
        match self {
            Generator::Morgan(g) => Some(g.explain(prepared)),
            Generator::AtomPairs(g) => Some(g.explain(prepared)),
            Generator::Torsions(g) => Some(g.explain(prepared)),
            Generator::Maccs => None,
            Generator::Paths(g) => Some(g.explain(prepared)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_kind_has_a_generator_with_its_size() {
        let sizes: Vec<u32> = Kind::ALL
            .iter()
            .map(|&kind| Generator::new(kind).size())
            .collect();
        assert_eq!(sizes, [2048, 2048, 2048, 2048, 167, 2048]);
        assert_eq!(Kind::FeatureMorgan.name(), "feature-morgan");
    }
}
