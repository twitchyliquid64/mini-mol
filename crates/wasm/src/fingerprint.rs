//! Fingerprints and similarity for JavaScript: [`fingerprint`] and
//! [`similarity`].

use mm_fingerprint::{
    BitInfo, Environment, Generator, Kind, Measure, Prepared, Tversky, dice, tanimoto,
};
use mm_parse::smiles;

use crate::Json;
use crate::report::smiles_error;

/// Returns the kind with the code `code`: its index in [`Kind::ALL`], or
/// `None` for a code that is too large.
pub fn kind_of(code: u32) -> Option<Kind> {
    Kind::ALL.get(code as usize).copied()
}

/// Parses `input` as SMILES and prepares the molecule, or returns the
/// error report.
fn prepared(input: &str) -> Result<(mm_core::Molecule, Prepared), Json> {
    let molecule = smiles::parse(input)
        .map_err(|e| smiles_error(input, &e))?
        .into_molecule();
    let prepared = Prepared::new(&molecule)
        .map_err(|e| Json::object([("ok", false.into()), ("error", e.to_string().into())]))?;
    Ok((molecule, prepared))
}

/// Parses `input` as SMILES, with an optional title, and returns the
/// fingerprint of `kind` with the default options of RDKit.
///
/// The return value is a JSON object. If `ok` is `true`, it has the `kind`,
/// the `size` and the `bits` that are set. `info` lists each bit with its
/// environments, for every kind except the MACCS keys. An environment has
/// its `atoms` and `bonds`, numbered from 0. An atom pair has no bonds. A
/// Morgan environment also has its `centre` and `radius`. If `ok` is `false`, `error` gives the reason.
///
/// ```
/// use mm_fingerprint::Kind;
///
/// let json = mm_wasm::fingerprint("CCO", Kind::Morgan).to_string();
/// assert!(json.starts_with(r#"{"ok":true,"kind":"morgan","size":2048,"bits":[80,222,"#));
/// assert!(json.contains(r#"{"bit":807,"environments":[{"atoms":[2],"bonds":[],"centre":2,"radius":0}]}"#));
/// ```
pub fn fingerprint(input: &str, kind: Kind) -> Json {
    let (molecule, prepared) = match prepared(input.trim()) {
        Ok(found) => found,
        Err(report) => return report,
    };
    let generator = Generator::new(kind);
    let (bits, info) = match generator.explain(&prepared) {
        Some((bits, info)) => (bits, Some(info)),
        None => (generator.bits(&prepared), None),
    };
    Json::object([
        ("ok", true.into()),
        ("kind", kind.name().into()),
        ("size", Json::Int(i64::from(bits.size()))),
        ("bits", Json::array(bits.ones())),
        (
            "info",
            info.map_or(Json::Null, |info| info_json(&info, &molecule)),
        ),
    ])
}

/// Returns the bit information as a list of bits with their environments.
fn info_json(info: &BitInfo, molecule: &mm_core::Molecule) -> Json {
    Json::Array(
        info.iter()
            .map(|(bit, environments)| {
                let environments = environments
                    .iter()
                    .map(|environment| environment_json(environment, molecule))
                    .collect();
                Json::object([
                    ("bit", bit.into()),
                    ("environments", Json::Array(environments)),
                ])
            })
            .collect(),
    )
}

/// Returns the atoms and bonds of an environment, and the centre and the
/// radius of a Morgan environment.
fn environment_json(environment: &Environment, molecule: &mm_core::Molecule) -> Json {
    let atoms = environment.atoms(molecule);
    let bonds: Vec<usize> = match environment {
        Environment::Morgan { bonds, .. } | Environment::Path { bonds } => {
            bonds.iter().map(|id| id.index()).collect()
        }
        // The bonds of a torsion join the consecutive atoms of its path.
        Environment::Torsion { atoms: path } => path
            .windows(2)
            .filter_map(|pair| molecule.bond_between(pair[0], pair[1]))
            .map(|bond| bond.id().index())
            .collect(),
        _ => Vec::new(),
    };
    let mut json = Json::object([
        ("atoms", Json::array(atoms.iter().map(|id| id.index()))),
        ("bonds", Json::array(bonds)),
    ]);
    if let Environment::Morgan { centre, radius, .. } = environment {
        json.push("centre", centre.index());
        json.push("radius", *radius);
    }
    json
}

/// Parses `first` and `second` as SMILES and returns their similarity for
/// each kind of fingerprint, with the default options of RDKit.
///
/// The return value is a JSON object. If `ok` is `true`, `kinds` lists each
/// kind with its `tanimoto`, `dice` and `tversky` similarity. The Tversky
/// similarity has the weights 1 and 0: it is the fraction of the bits of
/// the first molecule that the second molecule also has. If `ok` is
/// `false`, `part` is `"first"` or `"second"`, and `error` gives the reason.
///
/// ```
/// let json = mm_wasm::similarity("CCO", "CCN").to_string();
/// assert!(json.starts_with(r#"{"ok":true,"kinds":[{"kind":"morgan","tanimoto":0.3333333333333333,"#));
/// ```
pub fn similarity(first: &str, second: &str) -> Json {
    let parse = |input: &str, name: &'static str| {
        prepared(input.trim()).map_err(|mut report| {
            report.push("part", name);
            report
        })
    };
    let (a, b) = match (parse(first, "first"), parse(second, "second")) {
        (Ok((_, a)), Ok((_, b))) => (a, b),
        (Err(report), _) | (_, Err(report)) => return report,
    };
    let tversky = Measure::Tversky(Tversky::new(1.0, 0.0).expect("the weights are in range"));
    let kinds = Kind::ALL
        .iter()
        .map(|&kind| {
            let generator = Generator::new(kind);
            let (x, y) = (generator.bits(&a), generator.bits(&b));
            let same_size = "one generator gives one size";
            Json::object([
                ("kind", kind.name().into()),
                ("tanimoto", tanimoto(&x, &y).expect(same_size).into()),
                ("dice", dice(&x, &y).expect(same_size).into()),
                ("tversky", tversky.bits(&x, &y).expect(same_size).into()),
            ])
        })
        .collect();
    Json::object([("ok", true.into()), ("kinds", Json::Array(kinds))])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn maccs_keys_have_no_info() {
        let json = fingerprint("CCO", Kind::Maccs).to_string();
        assert!(json.contains(r#""size":167"#), "{json}");
        assert!(json.ends_with(r#""info":null}"#), "{json}");
    }

    #[test]
    fn an_environment_of_a_pair_has_no_bonds() {
        let json = fingerprint("CCO", Kind::AtomPairs).to_string();
        assert!(json.contains(r#"{"atoms":[0,2],"bonds":[]}"#), "{json}");
        let json = fingerprint("CCO", Kind::Paths).to_string();
        assert!(
            json.contains(r#"{"atoms":[0,1,2],"bonds":[0,1]}"#),
            "{json}"
        );
    }

    #[test]
    fn errors_name_the_molecule_that_is_wrong() {
        let json = similarity("CCO", "C(").to_string();
        assert!(json.contains(r#""part":"second""#), "{json}");
        assert!(json.starts_with(r#"{"ok":false"#), "{json}");
    }
}
