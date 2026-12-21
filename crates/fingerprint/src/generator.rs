//! The methods that every fingerprint generator has.

/// Implements the result methods of a generator type that has a field
/// `folding: Folding` and a method `features(&self, &Prepared, hashed:
/// bool) -> Vec<Feature>`.
///
/// `hashed` is `true` for a result that is folded to the size: `bits`,
/// `counts` and `explain`. It is `false` for `sparse_counts`. A generator
/// whose sparse codes differ from its folded codes (the atom pairs and the
/// torsions) uses it. The other generators ignore it.
macro_rules! impl_generator {
    ($generator:ty) => {
        impl $generator {
            /// Returns the bit fingerprint, with the count simulation if
            /// the options have it, as RDKit's `GetFingerprint`.
            pub fn bits(&self, prepared: &$crate::Prepared) -> mm_similarity::BitFingerprint {
                self.folding.bits(&self.features(prepared, true)).0
            }

            /// Returns the counts folded to the size, as RDKit's
            /// `GetCountFingerprint`. The count simulation does not apply.
            pub fn counts(&self, prepared: &$crate::Prepared) -> mm_similarity::CountFingerprint {
                self.folding.counts(&self.features(prepared, true))
            }

            /// Returns the counts of the codes, not folded, as RDKit's
            /// `GetSparseCountFingerprint`.
            pub fn sparse_counts(
                &self,
                prepared: &$crate::Prepared,
            ) -> mm_similarity::CountFingerprint {
                self.folding.sparse_counts(&self.features(prepared, false))
            }

            /// Returns the bit fingerprint and, for each bit, the
            /// environments that set it, as the `bitInfoMap` of RDKit's
            /// `AdditionalOutput`.
            pub fn explain(
                &self,
                prepared: &$crate::Prepared,
            ) -> (mm_similarity::BitFingerprint, $crate::BitInfo) {
                self.folding
                    .explain(&self.features(prepared, true), prepared)
            }
        }
    };
}

pub(crate) use impl_generator;
