//! Helpers that the RDKit comparison tests share.

use mm_fingerprint::CountFingerprint;

/// Returns the counts of a fingerprint as "code:count" items, in the order
/// of the codes.
pub fn counts_text(fp: &CountFingerprint) -> String {
    fp.iter()
        .map(|(code, count)| format!("{code}:{count}"))
        .collect::<Vec<_>>()
        .join(" ")
}
