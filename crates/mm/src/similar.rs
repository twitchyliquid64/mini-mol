//! `mm similar` and `mm cluster`: the similarity of the molecules of a file
//! to a query, and the clusters or a diverse selection of the molecules of
//! a file.

use std::path::Path;
use std::process::ExitCode;

use clap::{Args, ValueEnum};
use mm_fingerprint::{
    BitFingerprint, Generator, Library, Measure, Prepared, Reordering, Tversky, butina,
};
use mm_parse::smiles;

use crate::fingerprint::{GeneratorArgs, KindArg, generator, prepare};
use crate::structures::{self, Format};

/// A similarity measure.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum MeasureName {
    /// Common bits divided by the bits in either fingerprint
    Tanimoto,
    /// Twice the common bits divided by the sum of the bit counts
    Dice,
    /// Tanimoto with the weights --alpha and --beta for the bits of the
    /// query only and of the other molecule only
    Tversky,
}

/// The choice of the fingerprint and the measure.
#[derive(Args)]
pub struct ComparisonArgs {
    /// The kind of fingerprint
    #[arg(long, value_enum, default_value_t = KindArg::Morgan)]
    kind: KindArg,
    #[command(flatten)]
    generator: GeneratorArgs,
    /// The similarity measure
    #[arg(long, value_enum, default_value_t = MeasureName::Tanimoto)]
    measure: MeasureName,
    /// The Tversky weight of the bits of the query only
    #[arg(long, default_value_t = 0.5)]
    alpha: f64,
    /// The Tversky weight of the bits of the other molecule only
    #[arg(long, default_value_t = 0.5)]
    beta: f64,
}

impl ComparisonArgs {
    fn measure(&self) -> Result<Measure, String> {
        Ok(match self.measure {
            MeasureName::Tanimoto => Measure::Tanimoto,
            MeasureName::Dice => Measure::Dice,
            MeasureName::Tversky => {
                Measure::Tversky(Tversky::new(self.alpha, self.beta).map_err(|e| e.to_string())?)
            }
        })
    }
}

/// The molecules of a file and their fingerprints.
struct Read {
    /// A label for each molecule: its record number from 1, and its title.
    labels: Vec<String>,
    /// The record number of each molecule, from 1. A record that could not
    /// be used has no molecule.
    records: Vec<usize>,
    library: Library,
    /// A message for each record that could not be used.
    problems: Vec<String>,
}

/// Reads the molecules of the file at `path` and makes their fingerprints.
fn read(path: &Path, generator: &Generator) -> Result<Read, String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    let (entries, mut problems) = structures::read(&text, Format::of(path)?, 0)
        .map_err(|e| format!("{}: {e}", path.display()))?;
    let mut library = Library::new(generator.size()).expect("a generator has a size of at least 1");
    let mut labels = Vec::new();
    let mut records = Vec::new();
    entries.iter().enumerate().for_each(|(index, entry)| {
        let title = match entry.title.as_str() {
            "" => smiles::write(&entry.molecule),
            title => title.to_owned(),
        };
        let label = format!("#{} {title}", index + 1);
        match entry.molecule.as_checked().map(Prepared::new) {
            Ok(prepared) => {
                library
                    .push(&generator.bits(&prepared))
                    .expect("each fingerprint of one generator has its size");
                labels.push(label);
                records.push(index + 1);
            }
            Err(e) => problems.push(format!("{label}: {e}")),
        }
    });
    if labels.is_empty() {
        return Err(format!("{}: no molecule to compare", path.display()));
    }
    Ok(Read {
        labels,
        records,
        library,
        problems,
    })
}

/// Prints the problems as warnings, and then `result` or its error.
fn finish(problems: &[String], result: Result<String, String>) -> ExitCode {
    problems
        .iter()
        .for_each(|problem| eprintln!("warning: {problem}"));
    match result {
        Ok(text) => {
            print!("{text}");
            ExitCode::SUCCESS
        }
        Err(message) => {
            eprintln!("error: {message}");
            ExitCode::FAILURE
        }
    }
}

#[derive(Args)]
pub struct SimilarArgs {
    /// The query SMILES. Quote it if it contains brackets or parentheses
    query: String,
    /// The file of molecules: .smi, .sdf or .mol
    file: std::path::PathBuf,
    #[command(flatten)]
    comparison: ComparisonArgs,
    /// The number of most similar molecules to print
    #[arg(long, default_value_t = 10, conflicts_with = "above")]
    best: usize,
    /// Print every molecule with a similarity of at least this value, in
    /// place of the best
    #[arg(long)]
    above: Option<f64>,
}

pub fn run_similar(args: SimilarArgs) -> ExitCode {
    let comparison = &args.comparison;
    let setup = || -> Result<(Generator, Measure, Prepared), String> {
        let generator =
            generator(comparison.kind.into(), &comparison.generator).map_err(|e| e.to_string())?;
        let (_, query) = prepare(&args.query)?;
        Ok((generator, comparison.measure()?, query))
    };
    let (generator, measure, query) = match setup() {
        Ok(setup) => setup,
        Err(message) => return finish(&[], Err(message)),
    };
    let query = generator.bits(&query);
    let read = match read(&args.file, &generator) {
        Ok(read) => read,
        Err(message) => return finish(&[], Err(message)),
    };
    let selection = match args.above {
        Some(limit) => Selection::Above(limit),
        None => Selection::Best(args.best),
    };
    let text = similar_text(&read, &query, selection, measure);
    finish(&read.problems, Ok(text))
}

/// The molecules that `mm similar` prints.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Selection {
    /// The given number of most similar molecules.
    Best(usize),
    /// Every molecule with a similarity of at least the given value.
    Above(f64),
}

/// Returns the selected molecules, the most similar first, one on each
/// line with its similarity and its label.
fn similar_text(
    read: &Read,
    query: &BitFingerprint,
    selection: Selection,
    measure: Measure,
) -> String {
    match selection {
        Selection::Best(count) => read.library.best(query, count, measure),
        Selection::Above(limit) => read.library.above(query, limit, measure),
    }
    .expect("the query and the library have one size")
    .iter()
    .map(|hit| format!("{:.4}  {}\n", hit.similarity, read.labels[hit.index]))
    .collect()
}

#[derive(Args)]
pub struct ClusterArgs {
    /// The file of molecules: .smi, .sdf or .mol
    file: std::path::PathBuf,
    #[command(flatten)]
    comparison: ComparisonArgs,
    /// The largest distance (1 minus the similarity) between a centroid and
    /// the other molecules of its cluster
    #[arg(long, default_value_t = 0.4)]
    distance: f64,
    /// After each cluster, count only the neighbours that are in no cluster
    #[arg(long)]
    reorder: bool,
    /// Pick this number of diverse molecules (MaxMin) in place of the
    /// clusters
    #[arg(long)]
    pick: Option<usize>,
    /// The record number of the first pick, from 1
    #[arg(long, default_value_t = 1, requires = "pick")]
    first: usize,
}

pub fn run_cluster(args: ClusterArgs) -> ExitCode {
    let comparison = &args.comparison;
    let setup = || -> Result<(Measure, Read), String> {
        let generator =
            generator(comparison.kind.into(), &comparison.generator).map_err(|e| e.to_string())?;
        Ok((comparison.measure()?, read(&args.file, &generator)?))
    };
    let (measure, read) = match setup() {
        Ok(setup) => setup,
        Err(message) => return finish(&[], Err(message)),
    };
    let result = match args.pick {
        Some(pick) => pick_text(&read, pick, args.first, measure),
        None => Ok(clusters_text(&read, &args, measure)),
    };
    finish(&read.problems, result)
}

/// Returns the clusters, one block for each cluster, the centroid first.
fn clusters_text(read: &Read, args: &ClusterArgs, measure: Measure) -> String {
    let reordering = if args.reorder {
        Reordering::AfterEachCluster
    } else {
        Reordering::Never
    };
    let clusters = butina(&read.library.distances(measure), args.distance, reordering);
    let header = format!(
        "{} clusters of {} molecules\n",
        clusters.len(),
        read.labels.len()
    );
    let blocks = clusters.iter().enumerate().map(|(number, cluster)| {
        let size = match cluster.members.len() {
            0 => "1 molecule".to_owned(),
            n => format!("{} molecules", n + 1),
        };
        let lines: String = cluster
            .items()
            .map(|item| format!("  {}\n", read.labels[item]))
            .collect();
        format!("cluster {}, {size}\n{lines}", number + 1)
    });
    std::iter::once(header).chain(blocks).collect()
}

/// Returns the MaxMin picks, one on each line.
fn pick_text(read: &Read, pick: usize, first: usize, measure: Measure) -> Result<String, String> {
    let first = read
        .records
        .iter()
        .position(|&record| record == first)
        .ok_or_else(|| format!("record {first} is not a molecule of the file"))?;
    let picks = read
        .library
        .max_min(pick, &[first], measure)
        .map_err(|e| e.to_string())?;
    Ok(picks
        .iter()
        .map(|&item| format!("{}\n", read.labels[item]))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Returns the fingerprints of molecules as records 1, 3 and 4 of a
    /// file, as if record 2 could not be used.
    fn read_of(smiles: [&str; 3]) -> Read {
        let generator = Generator::new(mm_fingerprint::Kind::Morgan);
        let mut library = Library::new(generator.size()).unwrap();
        smiles.iter().for_each(|input| {
            library
                .push(&generator.bits(&prepare(input).unwrap().1))
                .unwrap();
        });
        Read {
            labels: vec!["#1 a".into(), "#3 b".into(), "#4 c".into()],
            records: vec![1, 3, 4],
            library,
            problems: vec!["#2 x: unknown hydrogens".into()],
        }
    }

    #[test]
    fn the_first_pick_is_a_record_number() {
        let read = read_of(["CCO", "CCCO", "c1ccccc1"]);
        let picks = pick_text(&read, 2, 3, Measure::Tanimoto).unwrap();
        assert_eq!(picks, "#3 b\n#4 c\n");
        assert_eq!(
            pick_text(&read, 2, 2, Measure::Tanimoto),
            Err("record 2 is not a molecule of the file".to_owned())
        );
    }

    #[test]
    fn a_cluster_lists_its_centroid_first() {
        let read = read_of(["CCO", "CCCO", "c1ccccc1"]);
        let args = ClusterArgs {
            file: "unused.smi".into(),
            comparison: ComparisonArgs {
                kind: KindArg::Morgan,
                generator: GeneratorArgs::default(),
                measure: MeasureName::Tanimoto,
                alpha: 0.5,
                beta: 0.5,
            },
            distance: 0.9,
            reorder: false,
            pick: None,
            first: 1,
        };
        assert_eq!(
            clusters_text(&read, &args, Measure::Tanimoto),
            "2 clusters of 3 molecules\n\
             cluster 1, 2 molecules\n  #3 b\n  #1 a\n\
             cluster 2, 1 molecule\n  #4 c\n"
        );
    }

    #[test]
    fn similar_prints_the_best_or_the_molecules_above_a_limit() {
        let read = read_of(["CCO", "CCCO", "c1ccccc1"]);
        let generator = Generator::new(mm_fingerprint::Kind::Morgan);
        let query = generator.bits(&prepare("CCO").unwrap().1);
        let best = similar_text(&read, &query, Selection::Best(2), Measure::Tanimoto);
        let lines: Vec<&str> = best.lines().collect();
        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0], "1.0000  #1 a");
        assert!(lines[1].ends_with("  #3 b"), "{best}");
        // Benzene has no bit in common with ethanol.
        let above = similar_text(&read, &query, Selection::Above(0.01), Measure::Tanimoto);
        assert_eq!(above.lines().count(), 2, "{above}");
        assert!(!above.contains("#4 c"));
    }

    #[test]
    fn a_file_gives_a_label_for_each_molecule() {
        let directory = std::env::temp_dir().join(format!("mm-similar-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let generator = Generator::new(mm_fingerprint::Kind::Morgan);
        // A record with no title is labelled with its SMILES.
        let file = directory.join("molecules.smi");
        std::fs::write(&file, "CCO ethanol\nc1ccccc1\n").unwrap();
        let found = read(&file, &generator).unwrap();
        assert_eq!(found.labels, ["#1 ethanol", "#2 c1ccccc1"]);
        assert_eq!(found.records, [1, 2]);
        assert!(found.problems.is_empty());
        // A file with no molecule is an error.
        let empty = directory.join("empty.smi");
        std::fs::write(&empty, "").unwrap();
        assert_eq!(
            read(&empty, &generator).map(|found| found.labels),
            Err(format!("{}: no molecule to compare", empty.display()))
        );
        std::fs::remove_dir_all(&directory).unwrap();
    }
}
