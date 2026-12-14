//! `ring_closures` on real molecules, to keep doubtful closures out of the
//! list. The molecules are examples of the web page
//! (`crates/wasm/demo/index.html`).
//!
//! A change of `reactive_sites` can change these lists. Check each new
//! closure before you change a test.

use mm_parse::smiles;
use mm_react::{Reactant, RingClosure, reactive_sites, ring_closures};

fn closures(input: &str) -> Vec<RingClosure> {
    let mol = smiles::parse(input).unwrap().into_molecule();
    let reactant = Reactant::new(&mol).unwrap();
    ring_closures(&reactant, &reactive_sites(&reactant))
}

/// The closures of `input` as `nucleophile>electrophile name`, with the
/// atoms by their place in the SMILES.
fn names(input: &str) -> Vec<String> {
    closures(input)
        .iter()
        .map(|c| format!("{}>{} {c}", c.nucleophile.index(), c.electrophile.index()))
        .collect()
}

const PEPTIDE: &str = "CC(=O)NCC(=O)N[C@@H](COP(=O)(O)O)C(=O)N(C)[C@@H](C)C(=O)N";
const LEU_ENKEPHALIN: &str =
    "N[C@@H](Cc1ccc(O)cc1)C(=O)NCC(=O)NCC(=O)N[C@@H](Cc1ccccc1)C(=O)N[C@@H](CC(C)C)C(=O)O";
const CYCLO_GRGDSP: &str =
    "N1CC(=O)N[C@@H](CCCNC(=N)N)C(=O)NCC(=O)N[C@@H](CC(=O)O)C(=O)N[C@@H](CO)C(=O)N2CCC[C@H]2C1=O";
const DINUCLEOTIDE: &str = "OCC1OC(n2cc(C)c(=O)[nH]c2=O)CC1OP(=O)(O)OCC1OC(n2cnc3c(N)ncnc23)CC1O";
const GATTACA: &str = "Nc1nc2n(cnc2c(=O)[nH]1)[C@H]1C[C@@H]([C@H](O1)CO)OP(=O)(O)OC[C@@H]1[C@H](C[C@H](n2c3ncnc(N)c3nc2)O1)OP(=O)(O)OC[C@@H]1[C@H](C[C@H](n2cc(C)c([nH]c2=O)=O)O1)OP(=O)(O)OC[C@@H]1[C@H](C[C@H](n2cc(C)c([nH]c2=O)=O)O1)OP(=O)(O)OC[C@@H]1[C@H](C[C@H](n2c3ncnc(N)c3nc2)O1)OP(=O)(O)OC[C@@H]1[C@H](C[C@H](n2ccc(N)nc2=O)O1)OP(=O)(O)OC[C@@H]1[C@H](C[C@H](n2c3ncnc(N)c3nc2)O1)O";

#[test]
fn tartaric_acid_closes_only_the_anhydride_and_the_beta_lactones() {
    // The hydroxy groups give no α-lactone (3-exo-trig), and the C=O
    // oxygens do not close onto their own α carbons.
    assert_eq!(
        names("O=C(O)[C@H](O)[C@H](O)C(=O)O"),
        [
            "0>7 5-exo-trig",
            "2>7 5-exo-trig",
            "4>7 4-exo-trig",
            "6>1 4-exo-trig",
            "8>1 5-exo-trig",
            "9>1 5-exo-trig",
        ]
    );
}

#[test]
fn aspirin_closes_only_six_membered_rings() {
    // The carboxylic acid attacks the acetyl group (intramolecular acyl
    // transfer). The ring carbons do not close a four-membered ring onto
    // the ester through the ring.
    assert_eq!(
        names("CC(=O)Oc1ccccc1C(=O)O"),
        ["7>1 6-exo-trig", "11>1 6-exo-trig", "12>1 6-exo-trig"]
    );
}

#[test]
fn an_enone_does_not_close_onto_itself() {
    assert!(closures("C=CC(C)=O").is_empty());
    assert!(closures("O=C1C=CCCC1").is_empty());
}

#[test]
fn a_dinucleotide_closes_rings_only_onto_the_carbons_of_the_phosphate() {
    // The oxygen of the sugar ring and the ester oxygens of the phosphate
    // close nothing. O13, the C2 oxygen of thymine, closes the
    // 2,3'-anhydro nucleoside.
    let found = names(DINUCLEOTIDE);
    assert!(found.contains(&"13>15 6-exo-tet".to_owned()), "{found:?}");
    assert_eq!(found.len(), 6, "{found:?}");
}

#[test]
fn large_molecules_have_few_closures() {
    // The counts were 22, 32, 44 and 84 before the rules of
    // `ring_closures` that exclude pairs.
    let at_most = [
        (PEPTIDE, 15),
        (LEU_ENKEPHALIN, 27),
        (CYCLO_GRGDSP, 38),
        (GATTACA, 28),
    ];
    for (input, most) in at_most {
        let count = closures(input).len();
        assert!(count <= most, "{input}: {count} closures");
    }
}

#[test]
fn no_closure_of_the_large_molecules_is_a_three_membered_ring_at_a_trigonal_carbon() {
    use mm_react::ElectrophileGeometry::Trig;
    for input in [PEPTIDE, LEU_ENKEPHALIN, CYCLO_GRGDSP, GATTACA] {
        let small: Vec<RingClosure> = closures(input)
            .into_iter()
            .filter(|c| c.size == 3 && c.mode.geometry == Trig)
            .collect();
        assert!(small.is_empty(), "{input}: {small:?}");
    }
}
