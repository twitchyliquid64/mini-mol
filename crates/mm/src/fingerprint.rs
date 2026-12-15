//! `mm fingerprint`: prints the fingerprint of a molecule. The choice of
//! the generator is shared with `mm similar` and `mm cluster`.

use std::process::ExitCode;

use clap::{Args, ValueEnum};
use mm_core::{AtomId, Molecule};
use mm_fingerprint::{
    AtomPairOptions, AtomPairs, BitFingerprint, BitInfo, CountFingerprint, Environment,
    FingerprintError, Morgan, MorganOptions, PathOptions, Paths, Prepared, TorsionOptions,
    Torsions, maccs,
};
use mm_parse::smiles;

/// A kind of fingerprint.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum Kind {
    /// Morgan fingerprint (ECFP) with the atom invariants of RDKit
    Morgan,
    /// Morgan fingerprint with feature invariants (FCFP)
    FeatureMorgan,
    /// Atom pairs and their topological distances
    AtomPairs,
    /// Topological torsions: paths of four atoms
    Torsions,
    /// The 166 MACCS keys
    Maccs,
    /// RDKit's path fingerprint: all subgraphs of 1 to 7 bonds
    Paths,
}

/// The options of the generators. An option that is not given has the
/// default of RDKit. An option that does not apply to a kind is ignored.
#[derive(Args, Debug, Clone, Default)]
pub struct GeneratorArgs {
    /// The radius of a Morgan fingerprint, in bonds. The default is 3, as in
    /// RDKit. ECFP4 has radius 2
    #[arg(long)]
    radius: Option<u32>,
    /// The number of bits. The default is 2048. MACCS keys always have 167
    #[arg(long)]
    size: Option<u32>,
    /// Include the R and S labels of the stereocentres (Morgan, atom pairs
    /// and torsions)
    #[arg(long)]
    chirality: bool,
    /// The largest number of bonds of a path of the path fingerprint. The
    /// default is 7
    #[arg(long)]
    max_path: Option<u32>,
}

/// A fingerprint generator of any kind.
pub enum Generator {
    Morgan(Morgan),
    AtomPairs(AtomPairs),
    Torsions(Torsions),
    Maccs,
    Paths(Paths),
}

impl Generator {
    /// Returns the generator of `kind` with the options of `args`.
    pub fn new(kind: Kind, args: &GeneratorArgs) -> Result<Generator, FingerprintError> {
        let morgan = |options: MorganOptions| MorganOptions {
            radius: args.radius.unwrap_or(options.radius),
            size: args.size.unwrap_or(options.size),
            chirality: args.chirality,
            ..options
        };
        let defaults = MorganOptions::default();
        Ok(match kind {
            Kind::Morgan => Generator::Morgan(Morgan::new(morgan(defaults))?),
            Kind::FeatureMorgan => {
                let features = MorganOptions {
                    radius: defaults.radius,
                    ..MorganOptions::fcfp4()
                };
                Generator::Morgan(Morgan::new(morgan(features))?)
            }
            Kind::AtomPairs => {
                let defaults = AtomPairOptions::default();
                Generator::AtomPairs(AtomPairs::new(AtomPairOptions {
                    size: args.size.unwrap_or(defaults.size),
                    chirality: args.chirality,
                    ..defaults
                })?)
            }
            Kind::Torsions => {
                let defaults = TorsionOptions::default();
                Generator::Torsions(Torsions::new(TorsionOptions {
                    size: args.size.unwrap_or(defaults.size),
                    chirality: args.chirality,
                    ..defaults
                })?)
            }
            Kind::Maccs => Generator::Maccs,
            Kind::Paths => {
                let defaults = PathOptions::default();
                Generator::Paths(Paths::new(PathOptions {
                    size: args.size.unwrap_or(defaults.size),
                    max_bonds: args.max_path.unwrap_or(defaults.max_bonds),
                    ..defaults
                })?)
            }
        })
    }

    /// Returns the number of bits of the bit fingerprints.
    pub fn size(&self) -> u32 {
        match self {
            Generator::Morgan(g) => g.options().size,
            Generator::AtomPairs(g) => g.options().size,
            Generator::Torsions(g) => g.options().size,
            Generator::Maccs => mm_fingerprint::MACCS_SIZE,
            Generator::Paths(g) => g.options().size,
        }
    }

    /// Returns the bit fingerprint of a molecule.
    pub fn bits(&self, prepared: &Prepared) -> BitFingerprint {
        match self {
            Generator::Morgan(g) => g.bits(prepared),
            Generator::AtomPairs(g) => g.bits(prepared),
            Generator::Torsions(g) => g.bits(prepared),
            Generator::Maccs => maccs(prepared),
            Generator::Paths(g) => g.bits(prepared),
        }
    }

    /// Returns the counts of the codes, not folded, or `None` for MACCS
    /// keys, which have no codes.
    pub fn sparse_counts(&self, prepared: &Prepared) -> Option<CountFingerprint> {
        match self {
            Generator::Morgan(g) => Some(g.sparse_counts(prepared)),
            Generator::AtomPairs(g) => Some(g.sparse_counts(prepared)),
            Generator::Torsions(g) => Some(g.sparse_counts(prepared)),
            Generator::Maccs => None,
            Generator::Paths(g) => Some(g.sparse_counts(prepared)),
        }
    }

    /// Returns the bits and the environments of each bit, or `None` for
    /// MACCS keys.
    pub fn explain(&self, prepared: &Prepared) -> Option<(BitFingerprint, BitInfo)> {
        match self {
            Generator::Morgan(g) => Some(g.explain(prepared)),
            Generator::AtomPairs(g) => Some(g.explain(prepared)),
            Generator::Torsions(g) => Some(g.explain(prepared)),
            Generator::Maccs => None,
            Generator::Paths(g) => Some(g.explain(prepared)),
        }
    }
}

#[derive(Args)]
pub struct FingerprintArgs {
    /// The SMILES. Quote it if it contains brackets or parentheses
    smiles: String,
    /// The kind of fingerprint
    #[arg(value_enum, default_value_t = Kind::Morgan)]
    kind: Kind,
    #[command(flatten)]
    generator: GeneratorArgs,
    /// Print the bits in the hex form of the FPS format, as RDKit's
    /// BitVectToFPSText
    #[arg(long, conflicts_with_all = ["counts", "json", "explain"])]
    hex: bool,
    /// Print the count of each code, not folded, as RDKit's
    /// GetSparseCountFingerprint
    #[arg(long, conflicts_with = "explain")]
    counts: bool,
    /// Print one JSON object
    #[arg(long)]
    json: bool,
    /// Print the atoms of the environments that set each bit
    #[arg(long)]
    explain: bool,
}

pub fn run(args: FingerprintArgs) -> ExitCode {
    match fingerprint(&args) {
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

/// Parses a SMILES string and prepares its molecule.
pub fn prepare(input: &str) -> Result<(Molecule, Prepared), String> {
    let molecule = smiles::parse(input)
        .map_err(|e| e.pointed(input))?
        .into_molecule();
    let prepared = Prepared::new(&molecule).map_err(|e| e.to_string())?;
    Ok((molecule, prepared))
}

/// Returns the text that `mm fingerprint` prints.
fn fingerprint(args: &FingerprintArgs) -> Result<String, String> {
    let (molecule, prepared) = prepare(&args.smiles)?;
    let generator = Generator::new(args.kind, &args.generator).map_err(|e| e.to_string())?;
    if args.hex {
        return Ok(format!("{}\n", generator.bits(&prepared).to_fps_hex()));
    }
    let counts = args
        .counts
        .then(|| generator.sparse_counts(&prepared))
        .map(|counts| counts.ok_or("MACCS keys have no counts"))
        .transpose()?;
    let (bits, info) = if args.explain {
        let (bits, info) = generator
            .explain(&prepared)
            .ok_or("MACCS keys have no environments")?;
        (bits, Some(info))
    } else {
        (generator.bits(&prepared), None)
    };
    if args.json {
        return Ok(format!(
            "{}\n",
            json(&bits, counts.as_ref(), info.as_ref(), &molecule)
        ));
    }
    Ok(match (counts, info) {
        (Some(counts), _) => counts
            .iter()
            .map(|(code, count)| format!("{code} {count}\n"))
            .collect(),
        (None, Some(info)) => info
            .iter()
            .map(|(bit, environments)| {
                let described: Vec<String> = environments
                    .iter()
                    .map(|environment| describe(environment, &molecule))
                    .collect();
                format!("{bit}: {}\n", described.join("; "))
            })
            .collect(),
        (None, None) => format!("{}\n", bits.to_bit_list()),
    })
}

/// Returns an atom as its element and its number from 1, as `C#2`.
fn atom_label(molecule: &Molecule, id: AtomId) -> String {
    format!("{}#{}", molecule.atom(id).element.symbol(), id.index() + 1)
}

/// Returns a line of text for an environment.
fn describe(environment: &Environment, molecule: &Molecule) -> String {
    let atoms = |ids: &[AtomId]| -> String {
        ids.iter()
            .map(|&id| atom_label(molecule, id))
            .collect::<Vec<_>>()
            .join(" ")
    };
    match environment {
        Environment::Morgan {
            centre,
            radius,
            atoms: ids,
            ..
        } => format!(
            "radius {radius} at {}: {}",
            atom_label(molecule, *centre),
            atoms(ids)
        ),
        Environment::AtomPair {
            first,
            second,
            distance,
        } => format!(
            "pair {} {}, distance {distance}",
            atom_label(molecule, *first),
            atom_label(molecule, *second)
        ),
        Environment::Torsion { atoms: ids } => format!("torsion {}", atoms(ids)),
        other => format!("path {}", atoms(&other.atoms(molecule))),
    }
}

/// Returns one JSON object: the size, the bits, and the counts or the
/// environments if they were asked for. An environment is its kind and
/// its atoms, numbered from 1.
fn json(
    bits: &BitFingerprint,
    counts: Option<&CountFingerprint>,
    info: Option<&BitInfo>,
    molecule: &Molecule,
) -> String {
    let list = |values: Vec<String>| values.join(",");
    let mut members = vec![
        format!("\"size\":{}", bits.size()),
        format!("\"bits\":[{}]", bits.to_bit_list()),
    ];
    if let Some(counts) = counts {
        let entries = counts
            .iter()
            .map(|(code, count)| format!("\"{code}\":{count}"))
            .collect();
        members.push(format!("\"counts\":{{{}}}", list(entries)));
    }
    if let Some(info) = info {
        let entries = info
            .iter()
            .map(|(bit, environments)| {
                let values = environments
                    .iter()
                    .map(|environment| {
                        let atoms = environment
                            .atoms(molecule)
                            .iter()
                            .map(|id| (id.index() + 1).to_string())
                            .collect();
                        format!("{{\"atoms\":[{}]}}", list(atoms))
                    })
                    .collect();
                format!("\"{bit}\":[{}]", list(values))
            })
            .collect();
        members.push(format!("\"environments\":{{{}}}", list(entries)));
    }
    format!("{{{}}}", members.join(","))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(smiles: &str, kind: Kind) -> FingerprintArgs {
        FingerprintArgs {
            smiles: smiles.to_owned(),
            kind,
            generator: GeneratorArgs::default(),
            hex: false,
            counts: false,
            json: false,
            explain: false,
        }
    }

    #[test]
    fn hex_is_the_fps_text_of_rdkit() {
        // RDKit 2026.09.3: DataStructs.BitVectToFPSText of the Morgan
        // fingerprint of CCO with the defaults of GetMorganGenerator.
        let text = fingerprint(&FingerprintArgs {
            hex: true,
            ..args("CCO", Kind::Morgan)
        })
        .unwrap();
        assert_eq!(text.len(), 513);
        assert_eq!(text, format!("{}\n", RDKIT_CCO));
    }

    /// The FPS text of RDKit for CCO, from the test above.
    const RDKIT_CCO: &str = concat!(
        "0000000000000000000001000000000000000000000000000000004000000000",
        "0000000040000000000000000000000000000000000000000000000000000000",
        "0000000000000000000000000000000000000000000000000000000000000000",
        "0000000080000000000000000000000000000000000000000000000000000000",
        "0000000002000000000000000000000000000000000000000000000000000000",
        "0000000000000000000000000000000004000000000000000000000000000000",
        "0000000000000000000000000000000000000000000000000000000000000000",
        "0000000000000000000000000000000000000000000000000000000000000000",
    );

    #[test]
    fn explain_lists_the_atoms_of_each_bit() {
        let text = fingerprint(&FingerprintArgs {
            explain: true,
            ..args("CCO", Kind::Morgan)
        })
        .unwrap();
        assert!(text.contains("radius 0 at O#3: O#3\n"), "{text}");
        assert!(text.contains("radius 1 at C#2: C#1 C#2 O#3"), "{text}");
    }

    #[test]
    fn maccs_keys_have_no_counts() {
        let error = fingerprint(&FingerprintArgs {
            counts: true,
            ..args("CCO", Kind::Maccs)
        });
        assert_eq!(error, Err("MACCS keys have no counts".to_owned()));
        let json = fingerprint(&FingerprintArgs {
            json: true,
            ..args("CCO", Kind::Maccs)
        })
        .unwrap();
        assert!(json.starts_with("{\"size\":167,\"bits\":[82,"), "{json}");
    }
}
