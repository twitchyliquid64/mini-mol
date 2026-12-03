//! `reactive_sites`, on molecules read from SMILES. Atoms are given by
//! their place in the SMILES, from 0.

use mm_algo::{ReactiveSite, ReactiveSites, Role, SiteKind, reactive_sites};
use mm_parse::smiles;

use Role::{Electrophile, Nucleophile};

fn sites(input: &str) -> ReactiveSites {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    reactive_sites(&mol).unwrap()
}

fn site(input: &str, atom: usize, role: Role) -> Option<ReactiveSite> {
    let found = sites(input);
    found
        .of(role)
        .iter()
        .find(|site| site.atom.index() == atom)
        .copied()
}

/// The score of `atom` in `role`, or zero if it is not listed.
fn score(input: &str, atom: usize, role: Role) -> f64 {
    site(input, atom, role).map_or(0.0, |site| site.score)
}

/// The atom with the best score in `role`, and why.
fn best(input: &str, role: Role) -> (usize, SiteKind) {
    sites(input)
        .strongest(role)
        .map(|site| (site.atom.index(), site.kind))
        .unwrap_or_else(|| panic!("{input}: no {}", role.name()))
}

/// Each of `(input, atom)` scores more in `role` than the one after it.
fn falling(role: Role, order: &[(&str, usize)]) {
    for pair in order.windows(2) {
        let ((more, a), (less, b)) = (pair[0], pair[1]);
        let (high, low) = (score(more, a, role), score(less, b, role));
        assert!(
            high > low,
            "{more} {high:.2} should be over {less} {low:.2}"
        );
    }
}

#[test]
fn nothing_in_an_alkane_or_benzene() {
    assert!(sites("CCCC").is_empty());
    assert!(sites("C1CCCCC1").is_empty());
    assert!(sites("c1ccccc1").is_empty());
}

#[test]
fn scores_are_between_nought_and_one_and_in_order_of_atom() {
    for input in [
        "CC(=O)Nc1ccc(O)cc1",
        "C[C+](C)C",
        "CC[S-]",
        "[CH3-]",
        "C=CC(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1OCCCN1CCOCC1",
    ] {
        let found = sites(input);
        assert!(!found.is_empty(), "{input}");
        assert!(found.unscored.is_empty(), "{input}");
        for role in [Nucleophile, Electrophile] {
            let of_role = found.of(role);
            for site in of_role {
                assert_eq!(site.role(), role, "{input}: {site:?}");
                assert!((0.05..=1.0).contains(&site.score), "{input}: {site:?}");
            }
            // In order of atom, each once.
            assert!(of_role.windows(2).all(|pair| pair[0].atom < pair[1].atom));
            let strongest = found.strongest(role).map(|site| site.score);
            let highest = of_role.iter().map(|site| site.score).reduce(f64::max);
            assert_eq!(strongest, highest, "{input}");
        }
    }
}

#[test]
fn lone_pairs_in_order() {
    falling(
        Nucleophile,
        &[
            ("CC[S-]", 2),      // a thiolate
            ("CC[O-]", 2),      // an alkoxide
            ("CCN", 2),         // an amine
            ("n1ccccc1", 0),    // pyridine
            ("CCS", 2),         // a thiol
            ("Nc1ccccc1", 0),   // aniline
            ("CCO", 2),         // an alcohol
            ("COC", 1),         // an ether
            ("CC(=O)N(C)C", 3), // an amide's nitrogen
            ("c1cc[nH]c1", 3),  // pyrrole's, which is not listed
        ],
    );
    assert_eq!(
        site("CCN", 2, Nucleophile).unwrap().kind,
        SiteKind::LonePair
    );
    assert_eq!(
        site("Nc1ccccc1", 0, Nucleophile).unwrap().kind,
        SiteKind::ConjugatedLonePair
    );
    assert!(site("c1cc[nH]c1", 3, Nucleophile).is_none());
    // Halide ions, and not a halogen on carbon.
    falling(
        Nucleophile,
        &[
            ("[I-]", 0),
            ("[Br-]", 0),
            ("[Cl-]", 0),
            ("[F-]", 0),
            ("CCl", 1),
        ],
    );
}

#[test]
fn an_amide_reacts_at_oxygen() {
    let amide = "CC(=O)N(C)C";
    assert!(score(amide, 2, Nucleophile) > score(amide, 3, Nucleophile));
    assert_eq!(best(amide, Nucleophile).0, 2);
    // And its oxygen more readily than a ketone's.
    assert!(score(amide, 2, Nucleophile) > score("CC(C)=O", 3, Nucleophile));
}

#[test]
fn a_charge_makes_and_unmakes_a_nucleophile() {
    // An ammonium ion has no pair to give.
    assert!(site("CC[NH3+]", 2, Nucleophile).is_none());
    assert!(sites("C[N+](C)(C)C").nucleophiles.is_empty());
    // A carboxylate over its acid, a phenoxide over its phenol.
    assert!(score("CC(=O)[O-]", 3, Nucleophile) > score("CC(=O)O", 3, Nucleophile));
    assert!(score("[O-]c1ccccc1", 0, Nucleophile) > score("Oc1ccccc1", 0, Nucleophile));
    // The oxygens of a carboxylate are alike, whichever has the charge.
    assert_eq!(
        score("CC(=O)[O-]", 2, Nucleophile),
        score("CC(=O)[O-]", 3, Nucleophile)
    );
}

#[test]
fn groups_that_hold_a_pair_back() {
    // A sulfonamide's nitrogen under an amine's.
    assert!(score("CS(=O)(=O)NC", 4, Nucleophile) < score("CNC", 1, Nucleophile) - 0.3);
    // The oxygens of a nitro group and of a sulfone are no nucleophiles.
    for input in ["C[N+](=O)[O-]", "CN(=O)=O", "CS(C)(=O)=O"] {
        let found = sites(input);
        let pairs = found.nucleophiles.iter();
        let oxygens = pairs.filter(|site| site.kind == SiteKind::LonePair).count();
        assert_eq!(oxygens, 0, "{input}");
    }
}

#[test]
fn pi_bonds_in_order() {
    falling(
        Nucleophile,
        &[
            ("C=C(C)[O-]", 0), // an enolate
            ("C=CN(C)C", 0),   // an enamine
            ("C=COC", 0),      // an enol ether
            ("CC(C)=C", 3),    // isobutene
            ("CC=C", 2),       // propene
            ("C=C", 0),        // ethene
            ("C=CC=O", 0),     // the far carbon of an enone, not listed
        ],
    );
    assert_eq!(site("CC=C", 2, Nucleophile).unwrap().kind, SiteKind::PiBond);
    assert_eq!(
        site("C=CN(C)C", 0, Nucleophile).unwrap().kind,
        SiteKind::ActivatedPiBond
    );
    // Markovnikov.
    assert!(score("CC=C", 2, Nucleophile) > score("CC=C", 1, Nucleophile));
    // An enamine and an enolate react at carbon.
    assert_eq!(best("C=CN(C)C", Nucleophile).0, 0);
    assert_eq!(best("C=C(C)[O-]", Nucleophile).0, 0);
}

#[test]
fn aromatic_rings() {
    falling(
        Nucleophile,
        &[
            ("c1ccc2[nH]ccc2c1", 6), // indole at 3
            ("c1cc[nH]c1", 2),       // pyrrole at 2
            ("CN(C)c1ccccc1", 6),    // dimethylaniline at 4
            ("COc1ccccc1", 5),       // anisole at 4
            ("Cc1ccccc1", 4),        // toluene at 4
            ("c1ccccc1", 0),         // benzene, not listed
        ],
    );
    assert_eq!(
        best("c1ccc2[nH]ccc2c1", Nucleophile),
        (6, SiteKind::AromaticCarbon)
    );
    // Anisole at 2 and 4 and not 3; nitrobenzene not at all.
    let anisole = "COc1ccccc1";
    assert!(score(anisole, 3, Nucleophile) > score(anisole, 4, Nucleophile));
    assert!(score(anisole, 5, Nucleophile) > score(anisole, 4, Nucleophile));
    assert!(sites("O=[N+]([O-])c1ccccc1").nucleophiles.is_empty());
}

#[test]
fn carbonyls_in_order() {
    falling(
        Electrophile,
        &[
            ("CC(=O)Cl", 1),    // an acyl chloride
            ("CC=O", 1),        // an aldehyde
            ("CC(C)=O", 1),     // a ketone
            ("CC(=O)OC", 1),    // an ester
            ("CC(=O)N(C)C", 1), // an amide, not listed
        ],
    );
    assert_eq!(
        site("CC=O", 1, Electrophile).unwrap().kind,
        SiteKind::Carbonyl
    );
    assert!(site("CC(=O)[O-]", 1, Electrophile).is_none());
    // An anhydride over an ester, a trifluoromethyl ketone over a ketone.
    assert!(score("CC(=O)OC(C)=O", 1, Electrophile) > score("CC(=O)OC", 1, Electrophile));
    assert!(score("CC(=O)C(F)(F)F", 1, Electrophile) > score("CC(C)=O", 1, Electrophile));
    // An iminium ion far over an imine, and a nitrile under both.
    assert_eq!(
        site("CC=NC", 1, Electrophile).unwrap().kind,
        SiteKind::Imine
    );
    assert!(score("C=[N+](C)C", 0, Electrophile) > score("CC=NC", 1, Electrophile) + 0.4);
    assert!(score("CC#N", 1, Electrophile) < score("CC=NC", 1, Electrophile));
}

#[test]
fn empty_orbitals() {
    assert_eq!(best("C[C+](C)C", Electrophile), (1, SiteKind::EmptyOrbital));
    assert_eq!(best("CB(C)C", Electrophile), (1, SiteKind::EmptyOrbital));
    // The more a cation is steadied, the less it wants a pair; a boronic
    // acid's oxygens fill its orbital part way.
    let trityl = "c1ccccc1[C+](c1ccccc1)c1ccccc1";
    assert_eq!(best(trityl, Electrophile).0, 6);
    assert!(score("C[C+](C)C", 1, Electrophile) > score(trityl, 6, Electrophile));
    assert!(score("CB(C)C", 1, Electrophile) > score("CB(O)O", 1, Electrophile));
}

#[test]
fn conjugate_acceptors() {
    for input in [
        "C=CC(C)=O",
        "C=CC(=O)OC",
        "C=CC(=O)N",
        "C=CC#N",
        "C=C[N+](=O)[O-]",
        "C=CS(C)(=O)=O",
    ] {
        assert_eq!(
            best(input, Electrophile),
            (0, SiteKind::ConjugateAcceptor),
            "{input}"
        );
        assert!(site(input, 1, Electrophile).is_none(), "{input}");
    }
    falling(
        Electrophile,
        &[
            ("C=C[N+](=O)[O-]", 0), // a nitroalkene
            ("C=CC(C)=O", 0),       // an enone
            ("C=CC(=O)OC", 0),      // an acrylate
            ("C=CC(=O)N", 0),       // an acrylamide
            ("C=CC=C", 0),          // a diene, not listed
        ],
    );
    // A maleimide at least as readily as an acrylamide.
    assert!(score("O=C1C=CC(=O)N1C", 2, Electrophile) > score("C=CC(=O)N", 0, Electrophile));
}

#[test]
fn leaving_groups() {
    falling(
        Electrophile,
        &[
            ("CI", 0),         // iodomethane
            ("CBr", 0),        // bromomethane
            ("CCBr", 1),       // a primary bromide
            ("CCCl", 1),       // a primary chloride
            ("CC(C)Cl", 1),    // a secondary one
            ("CC(C)(C)Cl", 1), // a tertiary one
            ("CCF", 1),        // a fluoride, not listed
        ],
    );
    assert_eq!(
        site("CCBr", 1, Electrophile).unwrap().kind,
        SiteKind::LeavingGroup
    );
    // A benzyl chloride over a plain one, and a tosylate as good as a
    // bromide.
    assert!(score("ClCc1ccccc1", 1, Electrophile) > score("CCCl", 1, Electrophile));
    let tosylate = "CCOS(=O)(=O)c1ccc(C)cc1";
    assert!(score(tosylate, 1, Electrophile) >= score("CCBr", 1, Electrophile));
    // A methyl of S-adenosylmethionine's sulfonium, cut down.
    assert_eq!(best("C[S+](C)CC", Electrophile).1, SiteKind::LeavingGroup);
    // An alcohol and an ether do not leave; an oxonium ion does.
    assert!(site("CCO", 1, Electrophile).is_none());
    assert!(site("CCOC", 1, Electrophile).is_none());
    assert!(score("CC[OH2+]", 1, Electrophile) > score("CCBr", 1, Electrophile));
}

#[test]
fn strained_rings() {
    assert_eq!(best("C1CO1", Electrophile).1, SiteKind::StrainedRing);
    // The less crowded carbon of propylene oxide.
    let epoxide = "CC1CO1";
    assert!(score(epoxide, 2, Electrophile) > score(epoxide, 1, Electrophile));
    assert!(score("C1CO1", 0, Electrophile) > score("C1CN1", 0, Electrophile));
    // Tetrahydrofuran is not strained.
    assert!(sites("C1CCOC1").electrophiles.is_empty());
}

#[test]
fn aromatic_substitution() {
    // 4-Fluoronitrobenzene and 2-chloropyrimidine, at the carbon with the
    // halogen.
    assert_eq!(
        best("Fc1ccc(cc1)[N+](=O)[O-]", Electrophile),
        (1, SiteKind::ElectronPoorArene)
    );
    assert_eq!(
        best("Clc1ncccn1", Electrophile),
        (1, SiteKind::ElectronPoorArene)
    );
    // Chlorobenzene has nothing to take the electrons.
    assert!(site("Clc1ccccc1", 1, Electrophile).is_none());
    // Pyridinium at 2 and 4, and far more readily than pyridine.
    let (pyridine, pyridinium) = ("n1ccccc1", "C[n+]1ccccc1");
    assert!(score(pyridinium, 2, Electrophile) > score(pyridinium, 3, Electrophile));
    assert!(score(pyridinium, 4, Electrophile) > score(pyridinium, 3, Electrophile));
    assert!(score(pyridinium, 2, Electrophile) > score(pyridine, 1, Electrophile) + 0.2);
}

#[test]
fn sulfur_electrophiles() {
    assert_eq!(best("CS(=O)(=O)Cl", Electrophile), (1, SiteKind::Sulfonyl));
    assert!(score("CS(=O)(=O)Cl", 1, Electrophile) > score("CS(=O)(=O)F", 1, Electrophile));
    assert!(site("CS(C)(=O)=O", 1, Electrophile).is_none());
    assert_eq!(
        site("CSSC", 1, Electrophile).unwrap().kind,
        SiteKind::Disulfide
    );
    assert!(site("CSC", 1, Electrophile).is_none());
}

#[test]
fn acidic_carbons() {
    let found = site("CC(C)=O", 0, Nucleophile).unwrap();
    assert_eq!(found.kind, SiteKind::AlphaCarbon);
    // Between two C=O more than beside one; beside an ester less than a
    // ketone; beside an amide or with no hydrogen, not at all.
    let between = score("CC(=O)CC(C)=O", 3, Nucleophile);
    assert!(between > found.score);
    assert!(score("CC(=O)OC", 0, Nucleophile) < found.score);
    assert!(site("CC(=O)N(C)C", 0, Nucleophile).is_none());
    assert!(site("CC(C)(C)C(C)=O", 1, Nucleophile).is_none());
    // No Cα of a peptide.
    let peptide = sites("NCC(=O)NC(C)C(=O)O");
    let mut kinds = peptide.nucleophiles.iter().map(|site| site.kind);
    assert!(kinds.all(|kind| kind != SiteKind::AlphaCarbon));
}

#[test]
fn a_system_too_large_to_score_is_said_to_be() {
    // A chain of 300 carbons with an amine at one end and a bromide at the
    // other: the two ends are found, and the chain is listed as unscored.
    let found = sites(&format!("NC{}CBr", "C=C".repeat(150)));
    assert_eq!(found.unscored.len(), 300);
    assert_eq!(found.unscored[0].index(), 2);
    let kinds = |sites: &[ReactiveSite]| sites.iter().map(|site| site.kind).collect::<Vec<_>>();
    assert_eq!(kinds(&found.nucleophiles), [SiteKind::LonePair]);
    assert_eq!(kinds(&found.electrophiles), [SiteKind::LeavingGroup]);
    // One small enough has none.
    assert!(sites(&"C=C".repeat(20)).unscored.is_empty());
}

#[test]
fn drugs_that_bond_to_their_targets() {
    // Each with the atom that takes a cysteine's or a serine's pair.
    for (name, input, atom, kind) in [
        (
            "afatinib's acrylamide",
            "CN(C)C/C=C/C(=O)Nc1cc2c(Nc3ccc(F)c(Cl)c3)ncnc2cc1OC1CCOC1",
            4,
            SiteKind::ConjugateAcceptor,
        ),
        (
            "penicillin G's β-lactam",
            "CC1(C)SC2C(NC(=O)Cc3ccccc3)C(=O)N2C1C(=O)O",
            16,
            SiteKind::Carbonyl,
        ),
        ("a chloroacetamide", "ClCC(=O)NC", 1, SiteKind::LeavingGroup),
        (
            "a vinyl sulfone",
            "C=CS(=O)(=O)c1ccccc1",
            0,
            SiteKind::ConjugateAcceptor,
        ),
        (
            "a glycidyl ether's epoxide",
            "C1OC1COc1ccccc1",
            0,
            SiteKind::StrainedRing,
        ),
        (
            "a sulfonyl fluoride",
            "FS(=O)(=O)c1ccccc1",
            1,
            SiteKind::Sulfonyl,
        ),
        (
            "a boronic acid",
            "CC(C)CC(NC(C)=O)B(O)O",
            9,
            SiteKind::EmptyOrbital,
        ),
    ] {
        assert_eq!(best(input, Electrophile), (atom, kind), "{name}");
    }
}
