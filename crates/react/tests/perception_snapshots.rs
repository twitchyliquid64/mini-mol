//! Compares the leaving groups, the strongest acid and base, and the roles
//! as a reagent of some molecules with the reviewed output in
//! `data/perception.txt`. A change to the output fails the test until a
//! person checks and accepts it.
//!
//! The molecules come from `crates/descriptors/tests/data/descriptors_rdkit.py`.
//! The output of `leaving_groups`, `acidity` and `reagent` for all 726
//! molecules of that file was reviewed on 2026-12-13. This set keeps
//! the drugs and the small molecules that cover each kind of leaving group,
//! each common acid and base class, and the cases that the review fixed.
//!
//! If the change is intended, check the new output and save it with
//!
//! ```text
//! MM_BLESS=1 cargo test -p mm-react --test perception_snapshots
//! ```
//!
//! An atom is written as its element and its place in the SMILES, from 0.

use std::fmt::Write as _;
use std::path::PathBuf;

use mm_core::{AtomId, Molecule};
use mm_parse::smiles;
use mm_react::{Activation, Reactant, ReagentRole, Strength, acidity, leaving_groups, reagent};

/// The molecules: a name and a SMILES.
const MOLECULES: &[(&str, &str)] = &[
    // Small molecules: each kind of leaving group.
    ("ethanol", "CCO"),
    ("diethyl ether", "CCOCC"),
    ("triethylamine", "CCN(CC)CC"),
    ("iodomethane", "CI"),
    ("benzyl bromide", "BrCc1ccccc1"),
    ("chloroform", "ClC(Cl)Cl"),
    ("epichlorohydrin", "ClCC1CO1"),
    ("halothane", "FC(F)(F)C(Cl)Br"),
    ("chlorofluorobromomethane", "FC(Cl)Br"),
    ("trifluoromethylbenzene", "FC(F)(F)c1ccccc1"),
    ("busulfan", "CS(=O)(=O)OCCCCOS(C)(=O)=O"),
    ("sodium dodecyl sulfate", "CCCCCCCCCCCCOS(=O)(=O)[O-].[Na+]"),
    ("trimethyl phosphate", "COP(=O)(OC)OC"),
    ("oxonium trimethyl", "C[O+](C)C"),
    ("sulfonium", "C[S+](C)C"),
    ("sulfoxide chiral", "C[S@](=O)c1ccc(C)cc1"),
    ("tetramethylammonium", "C[N+](C)(C)C"),
    ("trimethylamine n-oxide", "C[N+](C)(C)[O-]"),
    ("acetylcholine", "CC(=O)OCC[N+](C)(C)C"),
    ("n-methylpyridinium", "C[n+]1ccccc1"),
    ("imidazolium", "Cn1cc[n+](C)c1"),
    // Small molecules: acids and bases.
    ("acetic acid", "CC(=O)O"),
    ("acetate", "CC(=O)[O-]"),
    ("acetone", "CC(=O)C"),
    ("ethyl acetate", "CCOC(=O)C"),
    ("acetamide", "CC(N)=O"),
    ("acetylacetone", "CC(=O)CC(C)=O"),
    ("phenol", "Oc1ccccc1"),
    ("aniline", "Nc1ccccc1"),
    ("pyridine", "c1ccncc1"),
    ("pyrrole", "c1cc[nH]c1"),
    ("imidazole", "c1cnc[nH]1"),
    ("tetrazole", "c1nn[nH]n1"),
    ("succinimide", "O=C1CCC(=O)N1"),
    ("amidinium", "CC(N)=[NH2+]"),
    ("guanidine", "NC(N)=N"),
    ("methanesulfonamide", "CS(N)(=O)=O"),
    ("hydroxamic acid", "CC(=O)NO"),
    ("thiolate", "C[S-]"),
    ("alkoxide", "CC[O-]"),
    ("enolate", "CC([O-])=C"),
    ("cyclopentadienyl anion", "c1cc[cH-]c1"),
    ("carbon monoxide", "[C-]#[O+]"),
    ("isocyanide", "[C-]#[N+]c1ccccc1"),
    ("hydronium", "[OH3+]"),
    ("ammonia", "N"),
    ("dimethyl sulfide", "CSC"),
    ("triphenylphosphine", "c1ccc(cc1)P(c1ccccc1)c1ccccc1"),
    ("hydrochloride salt", "Cl.CN1CCC[C@H]1c1cccnc1"),
    ("lithium carbonate", "[Li+].[Li+].[O-]C([O-])=O"),
    // Drugs.
    ("aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
    ("paracetamol", "CC(=O)Nc1ccc(O)cc1"),
    ("ibuprofen", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"),
    ("caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("fluoxetine", "CNCCC(Oc1ccc(cc1)C(F)(F)F)c1ccccc1"),
    ("diazepam", "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc12"),
    ("phenytoin", "O=C1NC(=O)C(N1)(c1ccccc1)c1ccccc1"),
    (
        "topiramate",
        "CC1(C)O[C@@H]2CO[C@@]3(COS(N)(=O)=O)OC(C)(C)O[C@H]3[C@@H]2O1",
    ),
    (
        "celecoxib",
        "Cc1ccc(cc1)-c1cc(nn1-c1ccc(cc1)S(N)(=O)=O)C(F)(F)F",
    ),
    (
        "losartan",
        "CCCCc1nc(Cl)c(CO)n1Cc1ccc(cc1)-c1ccccc1-c1nn[nH]n1",
    ),
    ("metformin", "CN(C)C(=N)NC(N)=N"),
    (
        "sitagliptin",
        "N[C@@H](CC(=O)N1CCn2c(C1)nnc2C(F)(F)F)Cc1cc(F)c(F)cc1F",
    ),
    ("omeprazole", "COc1ccc2[nH]c(nc2c1)S(=O)Cc1ncc(C)c(OC)c1C"),
    (
        "pantoprazole",
        "COc1ccnc(CS(=O)c2nc3cc(OC(F)F)ccc3[nH]2)c1OC",
    ),
    (
        "dexamethasone",
        "C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@]4(C)[C@@]3(F)[C@@H](O)C[C@]2(C)[C@@]1(O)C(=O)CO",
    ),
    ("cyclophosphamide", "ClCCN(CCCl)P1(=O)NCCCO1"),
    (
        "gemcitabine",
        "Nc1ccn([C@@H]2O[C@H](CO)[C@@H](O)C2(F)F)c(=O)n1",
    ),
    ("acyclovir", "Nc1nc2n(COCCO)cnc2c(=O)[nH]1"),
    (
        "zidovudine",
        "Cc1cn([C@H]2C[C@H](N=[N+]=[N-])[C@@H](CO)O2)c(=O)[nH]c1=O",
    ),
    (
        "ketoconazole",
        "CC(=O)N1CCN(CC1)c1ccc(OC[C@H]2CO[C@](Cn3ccnc3)(O2)c2ccc(Cl)cc2Cl)cc1",
    ),
    (
        "atropine",
        "CN1[C@H]2CC[C@@H]1C[C@@H](C2)OC(=O)C(CO)c1ccccc1",
    ),
    ("salbutamol", "CC(C)(C)NCC(O)c1ccc(O)c(CO)c1"),
    ("lidocaine", "CCN(CC)CC(=O)Nc1c(C)cccc1C"),
    ("diclofenac", "OC(=O)Cc1ccccc1Nc1c(Cl)cccc1Cl"),
    (
        "succinylcholine",
        "C[N+](C)(C)CCOC(=O)CCC(=O)OCC[N+](C)(C)C",
    ),
    (
        "sofosbuvir",
        "CC(C)OC(=O)[C@H](C)N[P@](=O)(OC[C@H]1O[C@@H](n2ccc(=O)[nH]c2=O)[C@](C)(F)[C@@H]1O)Oc1ccccc1",
    ),
    ("mesna", "OS(=O)(=O)CCS"),
    ("taurine", "NCCS(=O)(=O)O"),
    ("tris", "NC(CO)(CO)CO"),
    ("histamine", "NCCc1c[nH]cn1"),
];

fn snapshot_path() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/perception.txt")
}

/// Returns an atom as its element and its place in the SMILES.
fn atom(mol: &Molecule, id: AtomId) -> String {
    format!("{}{}", mol.atom(id).element, id.index())
}

fn strength(strength: Strength) -> &'static str {
    strength.name()
}

/// Returns a role with its details, for example `base (moderate)`.
fn role(role: &ReagentRole) -> String {
    match *role {
        ReagentRole::Base { strength: s, bulky } => {
            format!(
                "base ({}{})",
                strength(s),
                if bulky { ", bulky" } else { "" }
            )
        }
        ReagentRole::Nucleophile {
            strength: s,
            hardness,
        } => format!("nucleophile ({}, {})", strength(s), hardness.name()),
        ReagentRole::BronstedAcid { strength: s } => format!("Brønsted acid ({})", strength(s)),
        ReagentRole::HydrideDonor(s) => format!("hydride donor ({})", s.name()),
        ReagentRole::Oxidant(kind) => format!("oxidant ({})", kind.name()),
        ReagentRole::Reductant(kind) => format!("reductant ({})", kind.name()),
        other => other.name().to_owned(),
    }
}

/// Returns the output for one molecule, below a line with its name and
/// SMILES.
fn perceive(name: &str, input: &str) -> String {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    let reactant = Reactant::new(&mol).unwrap();
    let leaving: Vec<String> = leaving_groups(&reactant)
        .iter()
        .map(|group| {
            let when = match group.activation {
                Activation::AsWritten => "",
                Activation::AfterProtonation => ", after protonation",
            };
            format!(
                "{}–{} {}{when}",
                atom(&mol, group.carbon),
                atom(&mol, group.atom),
                group.kind.name()
            )
        })
        .collect();
    let found = acidity(&reactant);
    let acid = found.strongest_acid().map_or_else(
        || "none".to_owned(),
        |acid| {
            format!(
                "{} {} {}",
                atom(&mol, acid.atom()),
                acid.class().name(),
                acid.pka().value()
            )
        },
    );
    let base = found.strongest_base().map_or_else(
        || "none".to_owned(),
        |base| {
            format!(
                "{} {} {}",
                atom(&mol, base.atom()),
                base.class().name(),
                base.conjugate_acid().value()
            )
        },
    );
    let found = reagent(&mol).unwrap();
    let mut roles: Vec<String> = found.roles().iter().map(role).collect();
    if let Some(known) = found.known() {
        roles.insert(0, format!("known as {}", known.name()));
    }
    let list = |items: &[String]| {
        if items.is_empty() {
            "none".to_owned()
        } else {
            items.join("; ")
        }
    };
    let mut out = String::new();
    writeln!(out, "## {name}: {input}").expect("writing to a String does not fail");
    writeln!(out, "leaving: {}", list(&leaving)).expect("writing to a String does not fail");
    writeln!(out, "acid: {acid}").expect("writing to a String does not fail");
    writeln!(out, "base: {base}").expect("writing to a String does not fail");
    writeln!(out, "reagent: {}", list(&roles)).expect("writing to a String does not fail");
    out
}

#[test]
fn perception_matches_the_snapshot() {
    let now: Vec<String> = MOLECULES
        .iter()
        .map(|&(name, input)| perceive(name, input))
        .collect();
    if std::env::var_os("MM_BLESS").is_some() {
        std::fs::write(snapshot_path(), now.concat()).expect("the output can be written");
        return;
    }
    let kept = std::fs::read_to_string(snapshot_path())
        .expect("no output kept: run with MM_BLESS=1 to write it");
    let kept: Vec<String> = kept
        .split("## ")
        .skip(1)
        .map(|block| format!("## {block}"))
        .collect();
    assert_eq!(kept.len(), now.len(), "a different number of molecules");
    // Compare each molecule separately, so that a failure shows which
    // changed.
    for (kept, now) in kept.iter().zip(&now) {
        assert!(
            kept == now,
            "the output has changed; if it is meant, MM_BLESS=1 keeps it.\nwas:\n{kept}\nnow:\n{now}"
        );
    }
}
