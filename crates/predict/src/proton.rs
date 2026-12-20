//! The proton-transfer rules: an acid of one molecule gives a hydrogen to a
//! base of another molecule.
//!
//! The transforms only change the charges. The transform infers the
//! hydrogen counts again from the new charges, so the acid loses one
//! hydrogen and the base gains one. There is one transform for each pair
//! of charges: a neutral acid or a cation gives the hydrogen, to an anion
//! or to a neutral base. A hydrogen carbonate ion that gains a hydrogen
//! gives carbonic acid, which breaks down to carbon dioxide and water. A
//! separate transform gives these products in one step.
//!
//! The patterns only limit the matches to atoms that can be acids or
//! bases. The score ([`RateModel::ProtonTransfer`]) uses the classes of
//! [`mm_react::acidity`]. It rejects a match in which the acid atom or the
//! base atom has no class, or in which the hydrogen goes to the stronger
//! acid.

use mm_rxn::Transform;

use crate::rule::{RateModel, Requirements, Rule, Template};

/// The name of each proton-transfer rule.
pub(crate) const PROTON_TRANSFER: &str = "proton transfer";

/// The atoms that can be an acid: a heteroatom with a hydrogen, or a
/// carbon with a hydrogen next to a C=O, a C≡N or a nitro group, or on a
/// C≡C. Other C–H acids have a pKa above 35, and only a carbanion or a
/// hydride removes their hydrogen.
const ACID: &str = "[O,N,S,P,F,Cl,Br,I,\
                    $([#6][CX3]=O),$([#6]C#N),$([#6][N+](=O)[O-]),$([#6]#[#6]);!H0";

/// An anion that can be a base. The hydrogen carbonate ion has its own
/// transform, so it is not one of these atoms.
const ANION: &str = "[-;!$([OX1-][CX3](=O)[OX2H1])";

/// A neutral atom that can be a base. The doubly bonded oxygen of a
/// carboxylate, a sulfonate, a carbonate or a nitro group is not one of
/// these atoms. The oxygen with the charge is the base of such a group.
const NEUTRAL_BASE: &str = "[N,O,S,P;+0;!$([OX1]=[*][OX1-])";

/// The hydrogen carbonate ion, with the classes that the transform of its
/// decomposition uses: 2 is the oxygen that gains the hydrogen, 3 the
/// oxygen of the O–H, 4 the carbon and 5 the oxygen of the C=O.
const HYDROGEN_CARBONATE: &str = "[OX2H1:3][CX3:4](=[OX1:5])[OX1-:2]";

/// Returns the proton-transfer rules.
pub(crate) fn rules() -> impl Iterator<Item = Rule> {
    // The charge of the acid before and after the transfer.
    let acids = [("+0", "-"), ("+", "+0")];
    acids.into_iter().flat_map(|(before, after)| {
        let acid = format!("{ACID};{before}:1]");
        [
            format!("{acid}.{ANION}:2]>>[{after}:1].[+0:2]"),
            format!("{acid}.{NEUTRAL_BASE}:2]>>[{after}:1].[+:2]"),
            format!("{acid}.{HYDROGEN_CARBONATE}>>[{after}:1].[O+0:2]=[C:4]=[O:5].[O:3]"),
        ]
        .map(|forward| {
            let forward = Transform::parse(&forward)
                .expect("each proton-transfer template is valid reaction SMARTS");
            Template::new(
                PROTON_TRANSFER,
                forward,
                Requirements::none(),
                RateModel::ProtonTransfer { acid: 1, base: 2 },
            )
            .expect("each proton-transfer template has the classes 1 and 2")
            .into()
        })
    })
}
