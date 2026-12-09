//! Compares the computed properties of each atom and ring of some
//! well-known molecules (hybridisation, steric number, lone pairs, valence
//! orbitals, and Hückel's rule with π counts) with the snapshot in
//! `data/orbitals.txt`. Compares the same properties of every CCD component
//! in `data/` with `data/ccd_orbitals.txt`. A change to any value makes the
//! test fail, so every change must be intentional.
//!
//! If a change is intentional, review the diff of the new file and accept
//! it with
//!
//! ```text
//! MM_BLESS=1 cargo test -p mm-parse --test orbital_snapshots
//! ```

use std::fmt::Write as _;
use std::path::PathBuf;

use mm_core::{AtomId, Molecule};
use mm_parse::{ccd, smiles};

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

fn snapshot_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name)
}

fn or_none<T: ToString>(value: Option<T>) -> String {
    value.map_or("-".to_owned(), |v| v.to_string())
}

/// Appends `mol` to `out` as text: a `heading` line, one line for each atom
/// with the label that `name` gives for it, then one line for each ring and
/// each ring system.
fn write_molecule(
    out: &mut String,
    heading: &str,
    mol: &Molecule,
    name: impl Fn(AtomId) -> String,
) {
    let _ = writeln!(out, "## {heading}");
    for atom in mol.atoms() {
        let charge = match atom.charge {
            0 => String::new(),
            c => format!("{c:+}"),
        };
        let _ = writeln!(
            out,
            "{:>3} {}{:<4} H{} steric {} lone pairs {}: {}",
            atom.id().index(),
            name(atom.id()),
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

/// Returns the text of every molecule. Each molecule starts with a line
/// that gives its name and SMILES.
fn written() -> String {
    let mut out = String::new();
    for &(name, input) in MOLECULES {
        let mol = smiles::parse(input)
            .unwrap_or_else(|e| panic!("{input}: {e}"))
            .into_molecule();
        write_molecule(&mut out, &format!("{name}: {input}"), &mol, |_| {
            String::new()
        });
    }
    out
}

/// Returns the text of every component in `data/`, in file name order. Each
/// component starts with a line that gives its id and name. Each atom has
/// its CCD name.
fn written_components() -> String {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let mut paths: Vec<_> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().is_some_and(|e| e == "cif"))
        .collect();
    paths.sort();
    let mut out = String::new();
    for path in paths {
        let text = std::fs::read_to_string(&path).unwrap();
        for component in ccd::parse(&text).unwrap_or_else(|e| panic!("{path:?}: {e}")) {
            let heading = format!("{}: {}", component.id(), component.name().unwrap_or("-"));
            write_molecule(&mut out, &heading, component.molecule(), |id| {
                format!("{:<4} ", component.atom_name(id))
            });
        }
    }
    out
}

/// Asserts that `now` is equal to the snapshot in `data/{name}`. If
/// `MM_BLESS` is set, writes `now` as the new snapshot.
fn assert_as_kept(name: &str, now: &str) {
    let path = snapshot_path(name);
    if std::env::var_os("MM_BLESS").is_some() {
        std::fs::write(path, now).expect("the snapshot can be written");
        return;
    }
    let kept = std::fs::read_to_string(path)
        .unwrap_or_else(|_| panic!("no snapshot {name} kept: run with MM_BLESS=1 to write it"));
    // Compare each molecule separately, so a failure shows which one changed.
    let split = |text: &str| -> Vec<String> {
        text.split("## ")
            .skip(1)
            .map(|molecule| format!("## {molecule}"))
            .collect()
    };
    let (kept, now) = (split(&kept), split(now));
    assert_eq!(
        kept.len(),
        now.len(),
        "a different number of molecules in {name}"
    );
    for (kept, now) in kept.iter().zip(&now) {
        assert!(
            kept == now,
            "a molecule has changed; if it is meant, MM_BLESS=1 keeps it.\nwas:\n{kept}\nnow:\n{now}"
        );
    }
}

#[test]
fn orbitals_and_rings_are_as_they_were() {
    assert_as_kept("orbitals.txt", &written());
}

#[test]
fn the_components_orbitals_and_rings_are_as_they_were() {
    assert_as_kept("ccd_orbitals.txt", &written_components());
}
