//! `reactive_sites`, on molecules read from SMILES. Atoms are given by
//! their place in the SMILES, from 0.

use mm_parse::smiles;
use mm_react::{Hardness, Reactant, ReactiveSite, ReactiveSites, Role, SiteKind, reactive_sites};

use Role::{Electrophile, Nucleophile};

fn sites(input: &str) -> ReactiveSites {
    let mol = smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"));
    reactive_sites(&Reactant::new(&mol))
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
fn alkanes_and_benzene_have_no_reactive_sites() {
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
            // Sites are in atom order, and each atom occurs once.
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
            ("c1cc[nH]c1", 3),  // the nitrogen of pyrrole, not listed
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
    // Halide ions are nucleophiles. A halogen on carbon is not.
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
    // The amide oxygen is also more nucleophilic than a ketone oxygen.
    assert!(score(amide, 2, Nucleophile) > score("CC(C)=O", 3, Nucleophile));
}

#[test]
fn a_charge_makes_and_unmakes_a_nucleophile() {
    // An ammonium ion has no lone pair.
    assert!(site("CC[NH3+]", 2, Nucleophile).is_none());
    assert!(sites("C[N+](C)(C)C").nucleophiles.is_empty());
    // A carboxylate scores higher than its acid, and a phenoxide higher
    // than its phenol.
    assert!(score("CC(=O)[O-]", 3, Nucleophile) > score("CC(=O)O", 3, Nucleophile));
    assert!(score("[O-]c1ccccc1", 0, Nucleophile) > score("Oc1ccccc1", 0, Nucleophile));
    // The two oxygens of a carboxylate have the same score. It does not
    // matter which oxygen has the charge.
    assert_eq!(
        score("CC(=O)[O-]", 2, Nucleophile),
        score("CC(=O)[O-]", 3, Nucleophile)
    );
}

#[test]
fn the_sulfur_of_sulfite_is_a_soft_nucleophile() {
    // Sulfite and bisulfite react at the sulfur. A sulfinate also reacts
    // at the sulfur when it is alkylated to a sulfone. The sulfur has one
    // lone pair and an expanded octet.
    for input in ["[O-]S([O-])=O", "OS([O-])=O", "CS(=O)[O-]"] {
        let sulfur = site(input, 1, Nucleophile).unwrap_or_else(|| panic!("{input}: no site"));
        assert_eq!(sulfur.kind, SiteKind::LonePair, "{input}");
        assert_eq!(sulfur.hardness, Hardness::Soft, "{input}");
    }
}

#[test]
fn the_charge_of_an_oxo_anion_belongs_to_the_sulfur() {
    // The sulfur of sulfite and of a sulfinate gets the value of an anion,
    // so it scores above the oxygens.
    for input in ["[O-]S([O-])=O", "CS(=O)[O-]"] {
        let oxygen = score(input, 2, Nucleophile);
        assert!(score(input, 1, Nucleophile) > oxygen, "{input}");
    }
    // Thiosulfate reacts at the terminal sulfur, written as S⁻ or as S=S.
    for input in ["[O-]S(=O)(=O)[S-]", "[O-]S([O-])(=O)=S"] {
        assert_eq!(best(input, Nucleophile), (4, SiteKind::LonePair), "{input}");
    }
    assert_eq!(
        score("[O-]S(=O)(=O)[S-]", 4, Nucleophile),
        score("[O-]S([O-])(=O)=S", 4, Nucleophile)
    );
    // SO₂ is an electrophile. Its sulfur has no lone-pair site.
    assert!(sites("O=S=O").nucleophiles.is_empty());
}

#[test]
fn a_cation_has_one_kind_in_every_resonance_form() {
    let kinds = |input: &str| -> Vec<(usize, SiteKind)> {
        sites(input)
            .electrophiles
            .iter()
            .map(|site| (site.atom.index(), site.kind))
            .collect()
    };
    // Tropylium, with the charge on three different carbons.
    for input in ["[CH+]1C=CC=CC=C1", "C1=C[CH+]C=CC=C1", "C1=CC=C[CH+]C=C1"] {
        let found = kinds(input);
        assert_eq!(found.len(), 7, "{input}");
        assert!(
            found
                .iter()
                .all(|(_, kind)| *kind == SiteKind::ElectronPoorArene),
            "{input}"
        );
    }
    // The ends of an allyl cation are both empty orbitals.
    for input in ["C=C[CH2+]", "[CH2+]C=C"] {
        let found = kinds(input);
        assert!(found.contains(&(0, SiteKind::EmptyOrbital)), "{input}");
        assert!(found.contains(&(2, SiteKind::EmptyOrbital)), "{input}");
    }
    // An amidinium ion is an imine carbon, and its nitrogens give their
    // pairs to the cation, so they are not nucleophiles.
    for input in ["NC(C)=[NH2+]", "[NH2+]=C(C)N"] {
        assert_eq!(kinds(input), vec![(1, SiteKind::Imine)], "{input}");
        assert!(sites(input).nucleophiles.is_empty(), "{input}");
    }
}

/// Returns `true` if two SMILES that write one molecule with the same
/// order of atoms give the same sites, with the same kinds and scores.
fn same_sites(a: &str, b: &str) -> bool {
    let (a, b) = (sites(a), sites(b));
    let same = |x: &[ReactiveSite], y: &[ReactiveSite]| {
        x.len() == y.len()
            && x.iter().zip(y).all(|(x, y)| {
                x.atom == y.atom && x.kind == y.kind && (x.score - y.score).abs() < 1e-9
            })
    };
    same(&a.nucleophiles, &b.nucleophiles) && same(&a.electrophiles, &b.electrophiles)
}

#[test]
fn the_scores_do_not_depend_on_the_resonance_form() {
    for (a, b) in [
        ("[CH2-]C(C)=O", "C=C(C)[O-]"),            // an enolate
        ("CC(=O)[CH-]C(C)=O", "CC([O-])=CC(C)=O"), // acetylacetonate
        ("C=C[CH2+]", "[CH2+]C=C"),                // an allyl cation
        ("C=C[CH2-]", "[CH2-]C=C"),                // an allyl anion
        ("NC(C)=[NH2+]", "[NH2+]=C(C)N"),          // an amidinium ion
        ("C[N+](C)=C", "CN(C)[CH2+]"),             // an iminium ion
        ("CO[CH+]c1ccccc1", "C[O+]=Cc1ccccc1"),    // an oxocarbenium ion
        ("[n-]1ccnc1", "n1cc[n-]c1"),              // imidazolide
    ] {
        assert!(same_sites(a, b), "{a} and {b}");
    }
    // The two ends of an allyl cation or anion have one score.
    for input in ["C=C[CH2+]", "C=C[CH-]"] {
        let found = sites(input);
        let role = if input.contains('+') {
            Electrophile
        } else {
            Nucleophile
        };
        let ends: Vec<f64> = found
            .of(role)
            .iter()
            .filter(|site| site.atom.index() != 1)
            .map(|site| site.score)
            .collect();
        assert_eq!(ends.len(), 2, "{input}");
        assert!((ends[0] - ends[1]).abs() < 1e-9, "{input}");
    }
}

#[test]
fn the_carbons_of_tropylium_have_one_kind_and_one_score() {
    // The charge on each of the seven carbons in turn.
    for input in [
        "[CH+]1C=CC=CC=C1",
        "C=1[CH+]C=CC=CC=1",
        "C1=C[CH+]C=CC=C1",
        "C=1C=C[CH+]C=CC=1",
        "C1=CC=C[CH+]C=C1",
        "C=1C=CC=C[CH+]C=1",
        "C1=CC=CC=C[CH+]1",
    ] {
        let found = sites(input).electrophiles;
        assert_eq!(found.len(), 7, "{input}");
        let first = found[0];
        assert!(
            found
                .iter()
                .all(|site| site.kind == first.kind && (site.score - first.score).abs() < 1e-9),
            "{input}: {found:?}"
        );
        let reference = sites("[CH+]1C=CC=CC=C1").electrophiles[0];
        assert!((first.score - reference.score).abs() < 1e-9, "{input}");
    }
}

#[test]
fn electron_withdrawing_groups_lower_the_nucleophile_score() {
    // A sulfonamide nitrogen scores lower than an amine nitrogen.
    assert!(score("CS(=O)(=O)NC", 4, Nucleophile) < score("CNC", 1, Nucleophile) - 0.3);
    // The oxygens of a nitro group and of a sulfone are not nucleophiles.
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
    // Markovnikov's rule: an electrophile bonds to the terminal carbon of
    // propene.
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
    // Anisole reacts at 2 and 4, not 3. Nitrobenzene does not react.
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
    // An anhydride scores higher than an ester, and a trifluoromethyl
    // ketone higher than a ketone.
    assert!(score("CC(=O)OC(C)=O", 1, Electrophile) > score("CC(=O)OC", 1, Electrophile));
    assert!(score("CC(=O)C(F)(F)F", 1, Electrophile) > score("CC(C)=O", 1, Electrophile));
    // An iminium ion scores much higher than an imine. A nitrile scores
    // lower than both.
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
    // A more stable cation accepts a pair less easily. The oxygens of a
    // boronic acid partly fill the empty orbital of the boron.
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
    // A maleimide reacts more easily than an acrylamide.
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
            ("CC(C)Cl", 1),    // a secondary chloride
            ("CC(C)(C)Cl", 1), // a tertiary chloride
            ("CCF", 1),        // a fluoride, not listed
        ],
    );
    assert_eq!(
        site("CCBr", 1, Electrophile).unwrap().kind,
        SiteKind::LeavingGroup
    );
    // A benzyl chloride scores higher than an alkyl chloride. A tosylate
    // scores at least as high as a bromide.
    assert!(score("ClCc1ccccc1", 1, Electrophile) > score("CCCl", 1, Electrophile));
    let tosylate = "CCOS(=O)(=O)c1ccc(C)cc1";
    assert!(score(tosylate, 1, Electrophile) >= score("CCBr", 1, Electrophile));
    // A simplified model of the sulfonium of S-adenosylmethionine.
    assert_eq!(best("C[S+](C)CC", Electrophile).1, SiteKind::LeavingGroup);
    // An alcohol and an ether are not leaving groups. An oxonium ion is.
    assert!(site("CCO", 1, Electrophile).is_none());
    assert!(site("CCOC", 1, Electrophile).is_none());
    assert!(score("CC[OH2+]", 1, Electrophile) > score("CCBr", 1, Electrophile));
}

#[test]
fn strained_rings() {
    assert_eq!(best("C1CO1", Electrophile).1, SiteKind::StrainedRing);
    // The less hindered carbon of propylene oxide scores higher.
    let epoxide = "CC1CO1";
    assert!(score(epoxide, 2, Electrophile) > score(epoxide, 1, Electrophile));
    assert!(score("C1CO1", 0, Electrophile) > score("C1CN1", 0, Electrophile));
    // Tetrahydrofuran is not strained.
    assert!(sites("C1CCOC1").electrophiles.is_empty());
}

#[test]
fn aromatic_substitution() {
    // 4-Fluoronitrobenzene and 2-chloropyrimidine react at the carbon with
    // the halogen.
    assert_eq!(
        best("Fc1ccc(cc1)[N+](=O)[O-]", Electrophile),
        (1, SiteKind::ElectronPoorArene)
    );
    assert_eq!(
        best("Clc1ncccn1", Electrophile),
        (1, SiteKind::ElectronPoorArene)
    );
    // Chlorobenzene has no acceptor group to hold the electrons.
    assert!(site("Clc1ccccc1", 1, Electrophile).is_none());
    // Pyridinium reacts at 2 and 4, and much more easily than pyridine.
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
    // A carbon between two C=O is more acidic than one next to a single
    // C=O. An ester gives less acidity than a ketone. An amide gives none,
    // and a carbon with no hydrogen is not acidic.
    let between = score("CC(=O)CC(C)=O", 3, Nucleophile);
    assert!(between > found.score);
    assert!(score("CC(=O)OC", 0, Nucleophile) < found.score);
    assert!(site("CC(=O)N(C)C", 0, Nucleophile).is_none());
    assert!(site("CC(C)(C)C(C)=O", 1, Nucleophile).is_none());
    // The Cα of a peptide is not an acidic carbon.
    let peptide = sites("NCC(=O)NC(C)C(=O)O");
    let mut kinds = peptide.nucleophiles.iter().map(|site| site.kind);
    assert!(kinds.all(|kind| kind != SiteKind::AlphaCarbon));
}

#[test]
fn a_system_too_large_to_score_is_listed_as_unscored() {
    // A chain of 300 carbons with an amine at one end and a bromide at the
    // other. The two ends are found, and the chain is listed as unscored.
    let found = sites(&format!("NC{}CBr", "C=C".repeat(150)));
    assert_eq!(found.unscored.len(), 300);
    assert_eq!(found.unscored[0].index(), 2);
    let kinds = |sites: &[ReactiveSite]| sites.iter().map(|site| site.kind).collect::<Vec<_>>();
    assert_eq!(kinds(&found.nucleophiles), [SiteKind::LonePair]);
    assert_eq!(kinds(&found.electrophiles), [SiteKind::LeavingGroup]);
    // A smaller chain has no unscored atoms.
    assert!(sites(&"C=C".repeat(20)).unscored.is_empty());
}

#[test]
fn drugs_that_bond_to_their_targets() {
    // Each drug, with the atom that accepts the pair of a cysteine or a
    // serine.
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

#[test]
fn each_site_has_its_hardness() {
    use mm_react::Hardness::{Borderline, Hard, Soft};
    let hardness = |input: &str, atom: usize, role: Role| {
        site(input, atom, role)
            .unwrap_or_else(|| panic!("{input}: no {} at {atom}", role.name()))
            .hardness
    };
    // Nucleophiles.
    assert_eq!(hardness("CC[O-]", 2, Nucleophile), Hard);
    assert_eq!(hardness("CCN", 2, Nucleophile), Hard);
    assert_eq!(hardness("c1ccncc1", 3, Nucleophile), Borderline);
    assert_eq!(hardness("Nc1ccccc1", 0, Nucleophile), Borderline);
    assert_eq!(hardness("[Br-]", 0, Nucleophile), Borderline);
    assert_eq!(hardness("[I-]", 0, Nucleophile), Soft);
    assert_eq!(hardness("CC[S-]", 2, Nucleophile), Soft);
    assert_eq!(hardness("CCP(CC)CC", 2, Nucleophile), Soft);
    // The carbon of an enolate is soft, and its oxygen is hard.
    assert_eq!(hardness("C=C(C)[O-]", 0, Nucleophile), Soft);
    assert_eq!(hardness("C=C(C)[O-]", 3, Nucleophile), Hard);
    // Electrophiles. The C=O carbon of an enone is hard, and its β carbon
    // is soft.
    assert_eq!(hardness("C=CC(C)=O", 2, Electrophile), Hard);
    assert_eq!(hardness("C=CC(C)=O", 0, Electrophile), Soft);
    assert_eq!(hardness("CI", 0, Electrophile), Soft);
    assert_eq!(hardness("C[C+](C)C", 1, Electrophile), Borderline);
    assert_eq!(hardness("FB(F)F", 1, Electrophile), Hard);
}

#[test]
fn the_carbon_of_the_cyanide_ion_is_a_nucleophile() {
    // Mayr's N of the cyanide ion is 16.27: more than an amine (about 13)
    // and less than a thiolate (about 22).
    let cyanide = site("[C-]#N", 0, Nucleophile).expect("the carbon is listed");
    assert_eq!(cyanide.kind, SiteKind::Carbanion);
    falling(Nucleophile, &[("CC[S-]", 2), ("[C-]#N", 0), ("NCCC", 0)]);
    // The carbon is the stronger site of the ion.
    assert_eq!(best("[C-]#N", Nucleophile).0, 0);
    // The carbon of an isocyanide is not a cyanide ion: its value does not
    // change.
    assert!(score("[C-]#[N+]C", 0, Nucleophile) > score("[C-]#N", 0, Nucleophile));
}
