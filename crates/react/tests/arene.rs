//! `substituents`, on molecules read from SMILES. Atoms are given by their
//! place in the SMILES, from 0.

use mm_core::{AtomId, CheckedMolecule};
use mm_parse::smiles;
use mm_react::{
    Directs, Reactant, RingEffect, SiteKind, Substituent, reactive_sites, substituents,
};

use Directs::{Meta, OrthoPara};
use RingEffect::*;

fn molecule(input: &str) -> CheckedMolecule {
    smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"))
}

/// The substituents of `input`, as `(ring atom, atom, effect, directs)`.
fn found(input: &str) -> Vec<(usize, usize, RingEffect, Directs)> {
    let mol = molecule(input);
    substituents(&Reactant::new(&mol))
        .into_iter()
        .map(|s: Substituent| (s.ring_atom.index(), s.atom.index(), s.effect, s.directs))
        .collect()
}

/// Each monosubstituted benzene, as the SMILES of the substituent, with
/// the effect and the direction from the table.
const MONOSUBSTITUTED: &[(&str, RingEffect, Directs)] = &[
    ("N", StronglyActivating, OrthoPara),
    ("N(C)C", StronglyActivating, OrthoPara),
    ("O", StronglyActivating, OrthoPara),
    ("[O-]", StronglyActivating, OrthoPara),
    ("OC", ModeratelyActivating, OrthoPara),
    ("NC(C)=O", ModeratelyActivating, OrthoPara),
    ("OC(C)=O", ModeratelyActivating, OrthoPara),
    ("C", WeaklyActivating, OrthoPara),
    ("CC", WeaklyActivating, OrthoPara),
    ("C(C)(C)C", WeaklyActivating, OrthoPara),
    ("C=C", WeaklyActivating, OrthoPara),
    ("c1ccccc1", WeaklyActivating, OrthoPara),
    ("F", WeaklyDeactivating, OrthoPara),
    ("Cl", WeaklyDeactivating, OrthoPara),
    ("Br", WeaklyDeactivating, OrthoPara),
    ("I", WeaklyDeactivating, OrthoPara),
    ("C=O", ModeratelyDeactivating, Meta),
    ("C(C)=O", ModeratelyDeactivating, Meta),
    ("C(=O)O", ModeratelyDeactivating, Meta),
    ("C(=O)OC", ModeratelyDeactivating, Meta),
    ("C(=O)N", ModeratelyDeactivating, Meta),
    ("C(=O)Cl", ModeratelyDeactivating, Meta),
    ("C#N", ModeratelyDeactivating, Meta),
    ("S(=O)(=O)O", ModeratelyDeactivating, Meta),
    ("S(=O)(=O)C", ModeratelyDeactivating, Meta),
    ("[N+](=O)[O-]", StronglyDeactivating, Meta),
    ("N(=O)=O", StronglyDeactivating, Meta),
    ("[N+](C)(C)C", StronglyDeactivating, Meta),
    ("[NH3+]", StronglyDeactivating, Meta),
    ("C(F)(F)F", StronglyDeactivating, Meta),
    ("C(Cl)(Cl)Cl", StronglyDeactivating, Meta),
];

/// A property where the table and the Hückel model of `reactive_sites`
/// disagree.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Property {
    Effect,
    Directs,
}

/// The known differences between the table and the Hückel model, with the
/// reason for each.
const DIFFERENCES: &[(&str, Property)] = &[
    // The model does not include the σ-inductive effect of a halogen on
    // the ring. It includes only the donation of a lone pair into the
    // ring, so the halogen activates the ring. The direction agrees.
    ("F", Property::Effect),
    ("Cl", Property::Effect),
    ("Br", Property::Effect),
    ("I", Property::Effect),
    // The nitrogen of the amide gives electrons through the C=O to the
    // ring. The localisation energies at ortho and meta differ by less
    // than 0.001 β, and ortho is lower.
    ("C(=O)N", Property::Directs),
    // The C≡N bond conjugates with the ring, and in the model it holds the
    // positive charge of the intermediate from an attack at ortho or para
    // better than the ring alone. The model does not include the
    // σ-inductive effect of the group.
    ("C#N", Property::Effect),
    ("C#N", Property::Directs),
];

/// Returns the effect and the direction that the Hückel model gives for a
/// benzene with one substituent, `c1ccccc1` + `group`.
///
/// The ring atoms are 0 to 5, and atom 5 has the substituent. Atoms 0 and 4
/// are ortho, atoms 1 and 3 are meta and atom 2 is para. The direction
/// comes from the lowest localisation energy for an electrophile, the
/// quantity that `reactive_sites` scores an aromatic carbon by. The effect
/// comes from a comparison of that energy with the energy for benzene. If
/// `reactive_sites` lists a carbon of the ring as a nucleophile, the
/// carbon with the best score must be at a position of the same direction.
fn huckel(group: &str) -> (bool, Directs) {
    let input = format!("c1ccccc1{group}");
    let mol = molecule(&input);
    let reactant = Reactant::new(&mol);
    let ids: Vec<AtomId> = mol.atoms().map(|atom| atom.id()).collect();
    let cost = |atoms: &[usize]| {
        atoms
            .iter()
            .map(|&i| {
                reactant
                    .pi_systems()
                    .electrophile_cost(ids[i])
                    .energy()
                    .unwrap()
            })
            .fold(f64::INFINITY, f64::min)
    };
    let (ortho_para, meta) = (cost(&[0, 2, 4]), cost(&[1, 3]));
    let directs = if ortho_para < meta { OrthoPara } else { Meta };

    let benzene = molecule("c1ccccc1");
    let benzene = Reactant::new(&benzene);
    let plain = benzene
        .pi_systems()
        .electrophile_cost(benzene.molecule().atoms().next().unwrap().id())
        .energy()
        .unwrap();
    let activating = ortho_para.min(meta) < plain;

    let sites = reactive_sites(&reactant);
    let best = sites
        .nucleophiles
        .iter()
        .filter(|site| site.kind == SiteKind::AromaticCarbon && site.atom.index() < 6)
        .max_by(|a, b| a.score.total_cmp(&b.score));
    if let Some(best) = best {
        let at = if [0, 2, 4].contains(&best.atom.index()) {
            OrthoPara
        } else {
            Meta
        };
        assert_eq!(at, directs, "{input}: the best site and the energies");
    }
    (activating, directs)
}

#[test]
fn the_table_gives_each_monosubstituted_benzene() {
    for &(group, effect, directs) in MONOSUBSTITUTED {
        let input = format!("c1ccccc1{group}");
        // The substituents on the ring atoms 0 to 5. Biphenyl also has a
        // substituent on its second ring.
        let on_ring: Vec<_> = found(&input)
            .into_iter()
            .filter(|&(ring_atom, ..)| ring_atom < 6)
            .collect();
        assert_eq!(on_ring, [(5, 6, effect, directs)], "{input}");
    }
}

#[test]
fn the_table_agrees_with_reactive_sites_on_monosubstituted_benzenes() {
    let differences: Vec<(&str, Property)> = MONOSUBSTITUTED
        .iter()
        .flat_map(|&(group, effect, directs)| {
            let (activating, by_huckel) = huckel(group);
            [
                (activating != effect.is_activating()).then_some((group, Property::Effect)),
                (by_huckel != directs).then_some((group, Property::Directs)),
            ]
        })
        .flatten()
        .collect();
    assert_eq!(differences, DIFFERENCES);
}

#[test]
fn the_effects_are_in_order_of_activation() {
    assert!(StronglyActivating < WeaklyActivating);
    assert!(WeaklyActivating < WeaklyDeactivating);
    assert!(WeaklyDeactivating < StronglyDeactivating);
    assert!(WeaklyActivating.is_activating());
    assert!(!WeaklyDeactivating.is_activating());
}

#[test]
fn a_fused_ring_is_not_a_substituent() {
    assert!(found("c1ccc2ccccc2c1").is_empty());
    assert!(found("c1ccccc1").is_empty());
}

#[test]
fn each_ring_of_biphenyl_is_a_substituent_of_the_other() {
    assert_eq!(
        found("c1ccccc1-c1ccccc1"),
        [
            (5, 6, WeaklyActivating, OrthoPara),
            (6, 5, WeaklyActivating, OrthoPara),
        ]
    );
}

#[test]
fn a_saturated_fused_ring_gives_alkyl_substituents() {
    // Tetralin: atoms 4 and 9 are the CH2 groups on the aromatic ring.
    assert_eq!(
        found("c1ccc2CCCCc2c1"),
        [
            (3, 4, WeaklyActivating, OrthoPara),
            (8, 7, WeaklyActivating, OrthoPara),
        ]
    );
}

#[test]
fn each_substituent_of_a_ring_is_listed() {
    // 4-Nitrophenol.
    assert_eq!(
        found("Oc1ccc(cc1)[N+](=O)[O-]"),
        [
            (1, 0, StronglyActivating, OrthoPara),
            (4, 7, StronglyDeactivating, Meta),
        ]
    );
}

#[test]
fn a_group_that_is_not_in_the_table_is_not_listed() {
    // A carboxylate, a sulfonate and a chloromethyl group.
    assert!(found("c1ccccc1C(=O)[O-]").is_empty());
    assert!(found("c1ccccc1S(=O)(=O)[O-]").is_empty());
    assert!(found("c1ccccc1CCl").is_empty());
}

#[test]
fn a_substituent_on_a_heteroaromatic_ring_is_listed() {
    // 2-Methylthiophene.
    assert_eq!(found("Cc1cccs1"), [(1, 0, WeaklyActivating, OrthoPara)]);
}

#[test]
fn ring_positions_count_the_shorter_way_round_the_ring() {
    use mm_core::AtomId;
    use mm_react::RingPosition;
    // Pyridine: the nitrogen is atom 0.
    let mol = mm_parse::smiles::molecule("n1ccccc1").unwrap();
    let ids: Vec<AtomId> = mol.atoms().map(|atom| atom.id()).collect();
    let ring: Vec<AtomId> = mol.atom(ids[0]).rings().next().unwrap().atoms().to_vec();
    let at = |b: usize| RingPosition::in_ring(&ring, ids[0], ids[b]);
    assert_eq!(at(1), Some(RingPosition::Ortho));
    assert_eq!(at(5), Some(RingPosition::Ortho));
    assert_eq!(at(2), Some(RingPosition::Meta));
    assert_eq!(at(4), Some(RingPosition::Meta));
    assert_eq!(at(3), Some(RingPosition::Para));
    assert_eq!(at(0), None);
}
