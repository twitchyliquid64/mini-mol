//! Holds the layout of every molecule in `data/benchmark.smi` to the faults
//! recorded for it in `data/baseline.tsv`: none may get worse.
//!
//! When a change makes layouts better, write the new counts down with
//!
//! ```text
//! MM_BLESS=1 cargo test -p mm-layout --test benchmark
//! ```
//!
//! and commit the baseline with the change, so the gain is kept.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::PathBuf;

use mm_layout::{Quality, layout};

const BENCHMARK: &str = include_str!("data/benchmark.smi");

fn baseline_path() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/baseline.tsv")
}

/// Each molecule's name and SMILES, in the file's order.
fn molecules() -> Vec<(&'static str, &'static str)> {
    BENCHMARK
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(|line| {
            let (smiles, name) = line.split_once(' ').expect("a SMILES and a name");
            (name.trim(), smiles)
        })
        .collect()
}

fn parse_baseline(text: &str) -> BTreeMap<String, Quality> {
    text.lines()
        .skip(1)
        .filter(|line| !line.trim().is_empty())
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let n = |i: usize| fields[i].parse().expect("a count");
            (
                fields[0].to_owned(),
                Quality {
                    crossings: n(1),
                    close_atoms: n(2),
                    uneven_bonds: n(3),
                    wrong_geometry: n(4),
                    wrong_chirality: n(5),
                    atoms_on_bonds: n(6),
                    hidden_atoms: n(7),
                },
            )
        })
        .collect()
}

#[test]
fn no_layout_gets_worse() {
    let measured: Vec<(&str, Quality)> = molecules()
        .into_iter()
        .map(|(name, smiles)| {
            let mol = mm_parse::smiles::parse(smiles)
                .unwrap_or_else(|e| panic!("{name}: {}", e.kind))
                .into_molecule();
            (name, Quality::of(&mol, &layout(&mol)))
        })
        .collect();

    if std::env::var_os("MM_BLESS").is_some() {
        let mut out = String::from(
            "name\tcrossings\tclose_atoms\tuneven_bonds\twrong_geometry\twrong_chirality\tatoms_on_bonds\thidden_atoms\n",
        );
        for (name, q) in &measured {
            let _ = writeln!(
                out,
                "{name}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                q.crossings,
                q.close_atoms,
                q.uneven_bonds,
                q.wrong_geometry,
                q.wrong_chirality,
                q.atoms_on_bonds,
                q.hidden_atoms
            );
        }
        std::fs::write(baseline_path(), out).expect("the baseline can be written");
        return;
    }

    let baseline = parse_baseline(
        &std::fs::read_to_string(baseline_path())
            .expect("no baseline: run with MM_BLESS=1 to write one"),
    );
    let mut worse = Vec::new();
    let mut better = Vec::new();
    for (name, now) in &measured {
        match baseline.get(*name) {
            None => worse.push(format!("{name}: not in the baseline ({now})")),
            Some(was) if !now.no_worse_than(was) => worse.push(format!("{name}: {was} -> {now}")),
            Some(was) if now != was => better.push(format!("{name}: {was} -> {now}")),
            Some(_) => {}
        }
    }
    let clean = measured.iter().filter(|(_, q)| q.is_clean()).count();
    eprintln!("{clean} of {} layouts clean", measured.len());
    if !better.is_empty() {
        eprintln!(
            "better than the baseline, which MM_BLESS=1 records:\n  {}",
            better.join("\n  ")
        );
    }
    assert!(
        worse.is_empty(),
        "worse than the baseline:\n  {}",
        worse.join("\n  ")
    );
}
