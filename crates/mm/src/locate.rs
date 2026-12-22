//! `mm locate`: finds atoms by their conventional names. An atom of a
//! peptide or nucleic acid is found by residue and atom name, for example
//! `S2.OG`. An atom of a ring system that has a fixed numbering is found by
//! its locant, for example `N9` or `purine.N9`.

use std::process::ExitCode;

use clap::Args;
use mm_algo::{RingNumbering, ring_numberings};
use mm_bio::{AminoAcid, AminoAtom, Chain, Classification, Nucleobase, Nucleotide};
use mm_bio::{NucleotideAtom, Residue, Unit};
use mm_core::{AtomId, CheckedMolecule};
use mm_parse::smiles;

#[derive(Args)]
pub struct LocateArgs {
    /// The SMILES. Quote it if it contains brackets or parentheses
    smiles: String,
    /// The atoms to find. In a chain, give a position and an atom name:
    /// 2.OG. Use S2.OG to also check that the residue is serine, or -1.OG
    /// to count from the other end. On a ring, give the locant: 9. Use N9
    /// to also check that the atom is a nitrogen, or purine.N9 to select
    /// the ring. If no atoms are given, every named atom is listed
    #[arg(allow_hyphen_values = true)]
    locants: Vec<String>,
}

pub fn run(args: LocateArgs) -> ExitCode {
    let mol = match smiles::parse(&args.smiles) {
        Ok(parsed) => parsed.into_checked(),
        Err(e) => {
            eprintln!("error: {}", e.pointed(&args.smiles));
            return ExitCode::FAILURE;
        }
    };
    match located(&mol, &args.locants) {
        Ok(out) => {
            print!("{out}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}

/// A parsed chain locant. `S2.OG` is the letter `S`, the position 2 and the
/// atom name `OG`. `S-2.OG` is the same, with the position counted from the
/// far end.
#[derive(Debug, PartialEq)]
struct Written<'a> {
    letter: Option<char>,
    /// The position in the chain, counted from 1.
    position: usize,
    /// `true` if the position is counted from the C terminus or the 3′ end.
    /// A minus sign in the locant sets this.
    from_end: bool,
    atom: &'a str,
}

fn written(locant: &str) -> Result<Written<'_>, String> {
    let bad =
        || format!("'{locant}' is not a position and an atom name, as in 2.OG, S2.OG or -1.OG");
    let (residue, atom) = locant.split_once('.').ok_or_else(bad)?;
    let number = residue.trim_start_matches(|c: char| c.is_ascii_alphabetic());
    let letter = &residue[..residue.len() - number.len()];
    let digits = number.strip_prefix('-').unwrap_or(number);
    let from_end = digits.len() < number.len();
    let mut letters = letter.chars();
    let letter = match (letters.next(), letters.next()) {
        (letter, None) => letter.map(|c| c.to_ascii_uppercase()),
        _ => return Err(bad()),
    };
    if atom.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return Err(bad());
    }
    let position = digits.parse().map_err(|_| bad())?;
    Ok(Written {
        letter,
        position,
        from_end,
        atom,
    })
}

/// A kind of chain unit, for parsing locants.
trait Lettered: Unit {
    /// The name of this kind of unit, for error messages about unknown atom
    /// names.
    const NAMES: &'static str;

    /// Returns whether `letter` is the one-letter code of a unit of this
    /// kind.
    fn is_letter(letter: char) -> bool;

    /// Parses the atom name `name`, ignoring case.
    fn atom_named(name: &str) -> Option<Self::Atom>;
}

impl Lettered for Residue {
    const NAMES: &'static str = "an amino acid";

    fn is_letter(letter: char) -> bool {
        AminoAcid::from_letter(letter).is_some()
    }

    fn atom_named(name: &str) -> Option<AminoAtom> {
        AminoAtom::from_name(name)
    }
}

impl Lettered for Nucleotide {
    const NAMES: &'static str = "a nucleotide";

    fn is_letter(letter: char) -> bool {
        Nucleobase::from_letter(letter).is_some()
    }

    fn atom_named(name: &str) -> Option<NucleotideAtom> {
        NucleotideAtom::from_name(name)
    }
}

/// A chain in which atoms can be found by locant, for any kind of unit.
trait Named {
    /// Returns every named atom with its full locant: the letter and
    /// position of its unit and its atom name, for example `S2.OG`.
    fn atoms(&self) -> Vec<(String, AtomId)>;

    /// Returns the atom that a parsed locant identifies.
    fn find(&self, locant: &str) -> Result<AtomId, String>;
}

impl<U: Lettered> Named for Chain<U> {
    fn atoms(&self) -> Vec<(String, AtomId)> {
        let units = self.units.iter().enumerate();
        units
            .flat_map(|(i, unit)| {
                let letter = unit.letter();
                let names = unit.names().iter();
                names.map(move |(name, id)| (format!("{letter}{}.{name}", i + 1), id))
            })
            .collect()
    }

    fn find(&self, locant: &str) -> Result<AtomId, String> {
        let Written {
            letter,
            position,
            from_end,
            atom,
        } = written(locant)?;
        let unit = if from_end {
            self.unit_from_end(position)
        } else {
            self.unit(position)
        };
        let Some(unit) = unit else {
            let sign = if from_end { "-" } else { "" };
            return Err(format!(
                "{locant}: no position {sign}{position}, the chain has 1 to {len}, \
                 or -1 to -{len} from the other end",
                len = self.len()
            ));
        };
        // Convert the position so that it counts from the start.
        let position = if from_end {
            self.len() + 1 - position
        } else {
            position
        };
        let name = U::atom_named(atom)
            .ok_or_else(|| format!("{locant}: {atom} is not {} atom name", U::NAMES))?;
        let found = unit.letter();
        match letter {
            Some(letter) if !U::is_letter(letter) => {
                Err(format!("{locant}: {letter} is not a residue letter"))
            }
            Some(letter) if letter != found => Err(format!(
                "{locant}: position {position} is {found}, not {letter}"
            )),
            _ => unit
                .atom(name)
                .ok_or_else(|| format!("{locant}: {found}{position} has no atom {atom}")),
        }
    }
}

/// Returns `mol` as a chain, if it is a peptide or a nucleic acid.
fn chain(mol: &CheckedMolecule) -> Option<Box<dyn Named>> {
    // The recognition refuses a molecule with a wildcard atom. Such a
    // molecule is in no biological class.
    match mm_bio::classify(mol).unwrap_or(Classification::Other) {
        Classification::AminoAcid(residue) | Classification::AminoAcidResidue(residue) => {
            Some(Box::new(Chain::lone(residue)))
        }
        Classification::Peptide(peptide) => Some(Box::new(peptide)),
        Classification::NucleicAcid(found) => Some(Box::new(found)),
        Classification::Saccharide(_) | Classification::Lipid(_) | Classification::Other => None,
    }
}

/// The ring systems of a molecule that have a fixed numbering, each with a
/// name that identifies it.
struct Rings<'m> {
    mol: &'m CheckedMolecule,
    /// Each numbering with its name. The name is the name of the parent
    /// ring. If two ring systems have the same parent, the name also has an
    /// ordinal, as in `pyridine(2)`.
    numbered: Vec<(String, RingNumbering)>,
}

impl<'m> Rings<'m> {
    fn of(mol: &'m CheckedMolecule) -> Rings<'m> {
        let found = ring_numberings(mol);
        let numbered = found
            .iter()
            .enumerate()
            .map(|(i, numbering)| {
                let alike = |other: &&RingNumbering| other.parent == numbering.parent;
                let name = if found.iter().filter(alike).count() > 1 {
                    let nth = found[..=i].iter().filter(alike).count();
                    format!("{}({nth})", numbering.parent)
                } else {
                    numbering.parent.to_owned()
                };
                (name, numbering.clone())
            })
            .collect();
        Rings { mol, numbered }
    }

    /// Returns every numbered ring atom with the name of its ring, its
    /// element and its locant, as in `purine.N9`.
    fn atoms(&self) -> impl Iterator<Item = (String, AtomId)> + '_ {
        self.numbered.iter().flat_map(move |(name, numbering)| {
            numbering.locants.iter().map(move |(label, id)| {
                let symbol = self.mol.atom(id).symbol();
                (format!("{name}.{symbol}{label}"), id)
            })
        })
    }

    /// Returns the ring named `name`, ignoring case.
    fn named(&self, name: &str) -> Option<&(String, RingNumbering)> {
        self.numbered
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(name))
    }

    /// Returns the atom that a ring locant identifies. `atom` is the
    /// locant, with or without an element symbol before it. `ring` is the
    /// name of the ring, if the locant gives one.
    fn find(&self, locant: &str, ring: Option<&str>, atom: &str) -> Result<AtomId, String> {
        // `N9` is an element symbol and a locant. `3a` is only a locant.
        let label = atom.trim_start_matches(|c: char| c.is_ascii_alphabetic());
        let symbol = &atom[..atom.len() - label.len()];
        let found: Vec<(&str, AtomId)> = self
            .numbered
            .iter()
            .filter(|(name, _)| ring.is_none_or(|ring| name.eq_ignore_ascii_case(ring)))
            .filter_map(|(name, numbering)| {
                Some((name.as_str(), numbering.locants.atom_ignoring_case(label)?))
            })
            .collect();
        let (name, id) = match found[..] {
            [] => {
                let rings: Vec<&str> = self.numbered.iter().map(|(n, _)| n.as_str()).collect();
                return Err(match ring {
                    Some(ring) => format!("{locant}: {ring} has no atom {label}"),
                    None => format!("{locant}: no atom {label} in {}", rings.join(" or ")),
                });
            }
            [one] => one,
            _ => {
                let names: Vec<&str> = found.iter().map(|&(name, _)| name).collect();
                return Err(format!(
                    "{locant}: there is a {label} in {}; say which, as in {}.{atom}",
                    names.join(" and "),
                    names[0]
                ));
            }
        };
        let element = self.mol.atom(id).symbol();
        if symbol.is_empty() || symbol.eq_ignore_ascii_case(element) {
            Ok(id)
        } else {
            Err(format!(
                "{locant}: {label} of {name} is {element}, not {symbol}"
            ))
        }
    }
}

/// Returns each locant with the atom it identifies, one per line. If there
/// are no locants, returns every named atom.
fn located(mol: &CheckedMolecule, locants: &[String]) -> Result<String, String> {
    let chain = chain(mol);
    let rings = Rings::of(mol);
    if chain.is_none() && rings.numbered.is_empty() {
        return Err(
            "no atom here has a name: this is not an amino acid, peptide or nucleic acid, \
             and has no ring with a numbering of its own"
                .to_owned(),
        );
    }

    let mut found: Vec<(String, AtomId)> = Vec::new();
    if locants.is_empty() {
        if let Some(chain) = &chain {
            found.extend(chain.atoms());
        }
        found.extend(rings.atoms());
    }
    for locant in locants {
        // The text before the last full stop is a ring name or, if no ring
        // has that name, a position in the chain.
        let ring = locant
            .rsplit_once('.')
            .filter(|(before, _)| rings.named(before).is_some());
        let id = match (ring, &chain) {
            (Some((ring, atom)), _) => rings.find(locant, Some(ring), atom)?,
            (None, Some(chain)) if locant.contains('.') || rings.numbered.is_empty() => {
                chain.find(locant)?
            }
            (None, None) if locant.contains('.') => {
                let (before, _) = locant.rsplit_once('.').expect("it has a full stop");
                return Err(format!("{locant}: there is no {before} here"));
            }
            (None, _) => rings.find(locant, None, locant)?,
        };
        found.push((locant.clone(), id));
    }

    let width = found.iter().map(|(l, _)| l.len() + 2).max().unwrap_or(0);
    let width = width.max(10);
    let mut out = String::new();
    for (locant, id) in found {
        let symbol = mol.atom(id).symbol();
        out += &format!("{locant:<width$}{symbol}#{}\n", id.index() + 1);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn find(input: &str, locants: &[&str]) -> Result<String, String> {
        let mol = smiles::parse(input).unwrap().into_checked();
        let locants: Vec<String> = locants.iter().map(|&l| l.to_owned()).collect();
        located(&mol, &locants)
    }

    #[test]
    fn locants_are_taken_apart() {
        let parts = |letter, position, atom| Written {
            letter,
            position,
            from_end: false,
            atom,
        };
        let back = |letter, position, atom| Written {
            from_end: true,
            ..parts(letter, position, atom)
        };
        assert_eq!(written("-1.OG"), Ok(back(None, 1, "OG")));
        assert_eq!(written("S-2.OG"), Ok(back(Some('S'), 2, "OG")));
        assert_eq!(written("S2.OG"), Ok(parts(Some('S'), 2, "OG")));
        assert_eq!(written("12.ca"), Ok(parts(None, 12, "ca")));
        assert_eq!(written("a3.C5'"), Ok(parts(Some('A'), 3, "C5'")));
        for bad in [
            "", "OG", "S.OG", "Ser2.OG", "2.", "S2", "2a.OG", "--2.OG", "-.OG", "+2.OG",
        ] {
            assert!(written(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn finds_atoms_of_a_peptide() {
        // Gly-Ser.
        let gly_ser = "NCC(=O)N[C@@H](CO)C(=O)O";
        assert_eq!(
            find(gly_ser, &["S2.OG", "1.ca", "2.OXT"]).unwrap(),
            "S2.OG     O#8\n1.ca      C#2\n2.OXT     O#11\n"
        );
        assert_eq!(
            find("NCC(=O)O", &[]).unwrap(),
            "G1.N      N#1\nG1.CA     C#2\nG1.C      C#3\nG1.O      O#4\nG1.OXT    O#5\n"
        );
        // Negative positions count back from the C terminus.
        assert_eq!(
            find(gly_ser, &["-1.OG", "S-1.OXT", "-2.CA"]).unwrap(),
            "-1.OG     O#8\nS-1.OXT   O#11\n-2.CA     C#2\n"
        );
        for (locant, error) in [
            ("A2.OG", "A2.OG: position 2 is S, not A"),
            (
                "3.CA",
                "3.CA: no position 3, the chain has 1 to 2, or -1 to -2 from the other end",
            ),
            (
                "0.CA",
                "0.CA: no position 0, the chain has 1 to 2, or -1 to -2 from the other end",
            ),
            (
                "-3.CA",
                "-3.CA: no position -3, the chain has 1 to 2, or -1 to -2 from the other end",
            ),
            ("G-1.OG", "G-1.OG: position 2 is S, not G"),
            ("1.CB", "1.CB: G1 has no atom CB"),
            ("1.C5'", "1.C5': C5' is not an amino acid atom name"),
            ("Z1.CA", "Z1.CA: Z is not a residue letter"),
        ] {
            assert_eq!(find(gly_ser, &[locant]), Err(error.to_owned()));
        }
        assert!(find("CCO", &[]).is_err());
        assert!(find("c1ccccc1", &["1"]).is_err());
    }

    #[test]
    fn finds_atoms_of_a_nucleic_acid() {
        // Thymidine 5′-phosphate.
        let tmp = "OP(=O)(O)OCC1OC(n2cc(C)c(=O)[nH]c2=O)CC1O";
        assert_eq!(
            find(tmp, &["T1.P", "1.O5'", "1.c7", "1.N1"]).unwrap(),
            "T1.P      P#2\n1.O5'     O#5\n1.c7      C#13\n1.N1      N#10\n"
        );
        assert_eq!(
            find(tmp, &["1.N9"]),
            Err("1.N9: T1 has no atom N9".to_owned())
        );
        // Negative positions count back from the 3′ end. In a chain of two
        // thymidines, -1 is the second thymidine.
        let tt = "OCC1OC(n2cc(C)c(=O)[nH]c2=O)CC1OP(=O)(O)OCC1OC(n2cc(C)c(=O)[nH]c2=O)CC1O";
        let both = find(tt, &["-1.O3'", "2.O3'", "T-2.C5'", "1.C5'"]).unwrap();
        let atoms: Vec<&str> = both
            .lines()
            .map(|l| l.rsplit(' ').next().unwrap())
            .collect();
        assert_eq!(atoms[0], atoms[1]);
        assert_eq!(atoms[2], atoms[3]);
        assert_ne!(atoms[0], atoms[2]);
        assert_eq!(
            find(tmp, &["1.CA"]),
            Err("1.CA: CA is not a nucleotide atom name".to_owned())
        );
        // The list has the 21 atom names of the nucleotide and the ring
        // locants of its two rings.
        let all = find(tmp, &[]).unwrap();
        assert_eq!(all.lines().count(), 21 + 6 + 5);
        assert!(all.contains("pyrimidine.N1") && all.contains("furan.O1"));
    }
}

#[cfg(test)]
mod ring_tests {
    use super::*;

    fn find(input: &str, locants: &[&str]) -> Result<String, String> {
        let mol = smiles::parse(input).unwrap().into_checked();
        let locants: Vec<String> = locants.iter().map(|&l| l.to_owned()).collect();
        located(&mol, &locants)
    }

    #[test]
    fn finds_atoms_of_a_numbered_ring() {
        // Caffeine, 1,3,7-trimethylpurine-2,6-dione.
        let caffeine = "Cn1cnc2c1c(=O)n(C)c(=O)n2C";
        assert_eq!(
            find(caffeine, &["N7", "8", "purine.n1", "c2"]).unwrap(),
            "N7         N#2\n8          C#3\npurine.n1  N#9\nc2         C#11\n"
        );
        assert_eq!(
            find(caffeine, &[]).unwrap().lines().next(),
            Some("purine.N1  N#9")
        );
        assert_eq!(find(caffeine, &[]).unwrap().lines().count(), 9);
        for (locant, error) in [
            ("C7", "C7: 7 of purine is N, not C"),
            ("10", "10: no atom 10 in purine"),
            ("purine.10", "purine.10: purine has no atom 10"),
            ("indole.3", "indole.3: there is no indole here"),
            ("2.CA", "2.CA: there is no 2 here"),
        ] {
            assert_eq!(find(caffeine, &[locant]), Err(error.to_owned()));
        }
    }

    #[test]
    fn an_ambiguous_ring_locant_needs_the_ring_name_or_index() {
        // Nicotine has two rings, and each has a 2. 2,2'-Bipyridine has two
        // identical rings.
        let nicotine = "CN1CCCC1c1cccnc1";
        assert_eq!(
            find(nicotine, &["2"]),
            Err("2: there is a 2 in pyrrole and pyridine; say which, as in pyrrole.2".to_owned())
        );
        assert_eq!(find(nicotine, &["6"]).unwrap(), "6         C#10\n");
        assert_eq!(find(nicotine, &["pyrrole.2"]).unwrap(), "pyrrole.2  C#6\n");
        let bipyridine = "n1ccccc1c1ccccn1";
        assert_eq!(
            find(bipyridine, &["pyridine(1).N1", "pyridine(2).N1"]).unwrap(),
            "pyridine(1).N1  N#1\npyridine(2).N1  N#12\n"
        );
    }

    #[test]
    fn a_chain_with_a_numbered_ring_has_both() {
        // Tryptophan has the atom names of its residue and the ring
        // locants of its indole.
        let trp = "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O";
        let out = find(trp, &["1.CA", "W1.NE1", "indole.N1", "3"]).unwrap();
        let atoms: Vec<&str> = out.lines().map(|l| l.rsplit(' ').next().unwrap()).collect();
        assert_eq!(atoms, ["C#2", "N#6", "N#6", "C#4"]);
        assert!(find(trp, &[]).unwrap().contains("indole.C3a"));
    }
}
