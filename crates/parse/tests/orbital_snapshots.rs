//! Holds what is worked out about each atom and ring of some well-known
//! molecules (hybridisation, steric number, lone pairs, valence orbitals,
//! and Hückel's rule with π counts) to what is kept in
//! `data/orbitals.txt`, so that a change to any of it is seen and meant.
//!
//! When a change is meant, look over the new file's diff and keep it with
//!
//! ```text
//! MM_BLESS=1 cargo test -p mm-parse --test orbital_snapshots
//! ```

use std::fmt::Write as _;
use std::path::PathBuf;

use mm_parse::smiles;

const MOLECULES: &[(&str, &str)] = &[
    ("water", "O"),
    ("ammonium", "[NH4+]"),
    ("acetonitrile", "CC#N"),
    ("acetone", "CC(=O)C"),
    ("acetate", "CC(=O)[O-]"),
    ("nitromethane", "C[N+](=O)[O-]"),
    ("allyl cation", "C=C[CH2+]"),
    ("allyl anion", "C=C[CH2-]"),
    ("methyl radical", "[CH3]"),
    ("carbon dioxide", "O=C=O"),
    ("allene", "C=C=C"),
    ("trimethylborane", "CB(C)C"),
    ("dimethyl sulfoxide", "C[S+]([O-])C"),
    ("benzene", "c1ccccc1"),
    ("pyridine", "c1ccncc1"),
    ("pyrrole", "c1cc[nH]c1"),
    ("furan", "c1ccoc1"),
    ("imidazole", "c1cnc[nH]1"),
    ("4-pyridone", "O=c1cc[nH]cc1"),
    ("cyclopentadienide", "[cH-]1cccc1"),
    ("tropylium", "[cH+]1cccccc1"),
    ("cyclobutadiene", "C1=CC=C1"),
    ("naphthalene", "c1ccc2ccccc2c1"),
    ("azulene", "c1ccc2cccc2cc1"),
    ("indole", "c1ccc2[nH]ccc2c1"),
    ("purine", "c1ncc2nc[nH]c2n1"),
    ("glycine", "NCC(=O)O"),
    ("glycine zwitterion", "[NH3+]CC(=O)[O-]"),
    ("L-histidine", "N[C@@H](Cc1cnc[nH]1)C(=O)O"),
    ("L-tryptophan", "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O"),
    ("aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
    ("paracetamol", "CC(=O)Nc1ccc(O)cc1"),
    ("caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("thymine", "Cc1c[nH]c(=O)[nH]c1=O"),
    ("adenine", "Nc1ncnc2[nH]cnc12"),
    ("methylmagnesium bromide", "C[Mg]Br"),
    ("ammine copper", "[NH3][Cu]"),
];

fn snapshot_path() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/orbitals.txt")
}

fn or_none<T: ToString>(value: Option<T>) -> String {
    value.map_or("-".to_owned(), |v| v.to_string())
}

/// Every molecule written out, each under a line of its name and SMILES:
/// a line per atom, then a line per ring and ring system.
fn written() -> String {
    let mut out = String::new();
    for &(name, input) in MOLECULES {
        let mol = smiles::parse(input)
            .unwrap_or_else(|e| panic!("{input}: {e}"))
            .into_molecule();
        let _ = writeln!(out, "## {name}: {input}");
        for atom in mol.atoms() {
            let charge = match atom.charge {
                0 => String::new(),
                c => format!("{c:+}"),
            };
            let _ = writeln!(
                out,
                "{:>3} {:<4} H{} steric {} lone pairs {}: {}",
                atom.id().index(),
                format!("{}{charge}", atom.element.symbol()),
                or_none(atom.hydrogens),
                or_none(atom.steric_number()),
                or_none(atom.lone_pairs()),
                or_none(atom.valence_orbitals()),
            );
        }
        for ring in mol.rings() {
            let atoms: Vec<_> = ring.atoms().iter().map(|a| a.index()).collect();
            let _ = writeln!(
                out,
                "    ring {atoms:?}: {:?}, π {}",
                ring.huckel(),
                or_none(ring.pi_electrons())
            );
        }
        for system in mol.ring_systems().iter().filter(|s| s.rings().len() > 1) {
            let atoms: Vec<_> = system.atoms().iter().map(|a| a.index()).collect();
            let _ = writeln!(
                out,
                "    system {atoms:?}: {:?}, π {}",
                system.huckel(),
                or_none(system.pi_electrons())
            );
        }
        out.push('\n');
    }
    out
}

#[test]
fn orbitals_and_rings_are_as_they_were() {
    let now = written();
    if std::env::var_os("MM_BLESS").is_some() {
        std::fs::write(snapshot_path(), now).expect("the snapshot can be written");
        return;
    }
    let kept = std::fs::read_to_string(snapshot_path())
        .expect("no snapshot kept: run with MM_BLESS=1 to write it");
    // Molecule by molecule, so that a failure shows the one that changed.
    let split = |text: &str| -> Vec<String> {
        text.split("## ")
            .skip(1)
            .map(|molecule| format!("## {molecule}"))
            .collect()
    };
    let (kept, now) = (split(&kept), split(&now));
    assert_eq!(kept.len(), now.len(), "a different number of molecules");
    for (kept, now) in kept.iter().zip(&now) {
        assert!(
            kept == now,
            "a molecule has changed; if it is meant, MM_BLESS=1 keeps it.\nwas:\n{kept}\nnow:\n{now}"
        );
    }
}
