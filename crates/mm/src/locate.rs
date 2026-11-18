//! `mm locate`: find atoms by the names chemists give them: an atom of a
//! peptide or nucleic acid by residue and atom name, as in `S2.OG`, and
//! an atom of a ring with a numbering of its own by its locant, as in
//! `N9` or `purine.N9`.

use std::fmt::Write as _;
use std::process::ExitCode;

use clap::Args;
use mm_algo::{RingNumbering, ring_numberings};
use mm_bio::{AminoAcid, AminoAtom, Classification, NucleicAcid, Nucleobase, NucleotideAtom};
use mm_bio::{Peptide, Residue};
use mm_core::{AtomId, Molecule};
use mm_parse::smiles;

#[derive(Args)]
pub struct LocateArgs {
    /// The SMILES. Quote it if it holds brackets or parentheses
    smiles: String,
    /// Atoms to find. In a chain, a position and a name: 2.OG, or S2.OG to
    /// also check the residue is serine, or -1.OG to count back from the
    /// other end. On a ring, its locant: 9, or N9 to also check it is a
    /// nitrogen, or purine.N9 to say which ring. With none, every named
    /// atom is listed
    #[arg(allow_hyphen_values = true)]
    locants: Vec<String>,
}

pub fn run(args: LocateArgs) -> ExitCode {
    let mol = match smiles::parse(&args.smiles) {
        Ok(parsed) => parsed.into_molecule(),
        Err(e) => {
            eprintln!("error: {}", e.kind);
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

/// A locant as written, taken apart: `S2.OG` is `S`, 2 and `OG`, and
/// `S-2.OG` the same counted back from the far end.
#[derive(Debug, PartialEq)]
struct Written<'a> {
    letter: Option<char>,
    /// How far along the chain, from 1.
    position: usize,
    /// Whether that is counted back from the C terminus or the 3′ end,
    /// as a minus sign says.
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

/// The chain atoms are found in.
enum Chain {
    Peptide(Peptide),
    Nucleic(NucleicAcid),
}

impl Chain {
    /// The chain `mol` is, if it is one.
    fn of(mol: &Molecule) -> Option<Chain> {
        let one = |residue: Residue| Peptide {
            residues: vec![residue],
            cyclic: false,
        };
        match mm_bio::classify(mol) {
            Classification::AminoAcid(residue) | Classification::AminoAcidResidue(residue) => {
                Some(Chain::Peptide(one(residue)))
            }
            Classification::Peptide(peptide) => Some(Chain::Peptide(peptide)),
            Classification::NucleicAcid(found) => Some(Chain::Nucleic(found)),
            Classification::Saccharide(_) | Classification::Lipid(_) | Classification::Other => {
                None
            }
        }
    }

    fn len(&self) -> usize {
        match self {
            Chain::Peptide(peptide) => peptide.residues.len(),
            Chain::Nucleic(found) => found.nucleotides.len(),
        }
    }

    /// The letter of what is at `position`, which is in the chain.
    fn letter(&self, position: usize) -> char {
        match self {
            Chain::Peptide(peptide) => peptide.residues[position - 1].letter(),
            Chain::Nucleic(found) => found.nucleotides[position - 1].letter(),
        }
    }

    /// Every named atom at `position`, with its name.
    fn atoms(&self, position: usize) -> Vec<(&'static str, AtomId)> {
        match self {
            Chain::Peptide(peptide) => peptide.residues[position - 1]
                .named_atoms()
                .iter()
                .map(|&(name, id)| (name.name(), id))
                .collect(),
            Chain::Nucleic(found) => found.nucleotides[position - 1]
                .named_atoms()
                .iter()
                .map(|&(name, id)| (name.name(), id))
                .collect(),
        }
    }

    /// The atom a written locant names.
    fn find(&self, locant: &str) -> Result<AtomId, String> {
        let Written {
            letter,
            position,
            from_end,
            atom,
        } = written(locant)?;
        if position == 0 || position > self.len() {
            let sign = if from_end { "-" } else { "" };
            return Err(format!(
                "{locant}: no position {sign}{position}, the chain has 1 to {len}, \
                 or -1 to -{len} from the other end",
                len = self.len()
            ));
        }
        // From here on, counted from the start.
        let position = if from_end {
            self.len() + 1 - position
        } else {
            position
        };
        let found = self.letter(position);
        let (known, id) = match self {
            Chain::Peptide(peptide) => (
                letter.is_none_or(|c| AminoAcid::from_letter(c).is_some()),
                AminoAtom::from_name(atom)
                    .ok_or_else(|| format!("{locant}: {atom} is not an amino acid atom name"))
                    .map(|name| peptide.atom(position, name))?,
            ),
            Chain::Nucleic(nucleic) => (
                letter.is_none_or(|c| Nucleobase::from_letter(c).is_some()),
                NucleotideAtom::from_name(atom)
                    .ok_or_else(|| format!("{locant}: {atom} is not a nucleotide atom name"))
                    .map(|name| nucleic.atom(position, name))?,
            ),
        };
        match letter {
            Some(letter) if !known => Err(format!("{locant}: {letter} is not a residue letter")),
            Some(letter) if letter != found => Err(format!(
                "{locant}: position {position} is {found}, not {letter}"
            )),
            _ => id.ok_or_else(|| format!("{locant}: {found}{position} has no atom {atom}")),
        }
    }
}

/// The rings of a molecule that have a numbering of their own, each under
/// a name to tell it by.
struct Rings<'m> {
    mol: &'m Molecule,
    /// Each numbering with its name: its parent's, with which one it is
    /// after it where two rings have the same parent, as in `pyridine(2)`.
    numbered: Vec<(String, RingNumbering)>,
}

impl<'m> Rings<'m> {
    fn of(mol: &'m Molecule) -> Rings<'m> {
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

    /// Every numbered ring atom, with its ring's name, its element and
    /// locant, as in `purine.N9`.
    fn atoms(&self) -> impl Iterator<Item = (String, AtomId)> + '_ {
        self.numbered.iter().flat_map(move |(name, numbering)| {
            numbering.locants.iter().map(move |(label, id)| {
                let symbol = self.mol.atom(id).element.symbol();
                (format!("{name}.{symbol}{label}"), id)
            })
        })
    }

    /// The ring called `name`, in either case.
    fn named(&self, name: &str) -> Option<&(String, RingNumbering)> {
        self.numbered
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(name))
    }

    /// The atom a written ring locant names: `atom` is the locant, with or
    /// without its element before it, and `ring` the ring's name if one
    /// was written.
    fn find(&self, locant: &str, ring: Option<&str>, atom: &str) -> Result<AtomId, String> {
        // `N9` is an element and a locant; `3a` is a locant alone.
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
        let element = self.mol.atom(id).element.symbol();
        if symbol.is_empty() || symbol.eq_ignore_ascii_case(element) {
            Ok(id)
        } else {
            Err(format!(
                "{locant}: {label} of {name} is {element}, not {symbol}"
            ))
        }
    }
}

/// Each locant with the atom it names, a line each; or every named atom
/// if there are no locants.
fn located(mol: &Molecule, locants: &[String]) -> Result<String, String> {
    let chain = Chain::of(mol);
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
            for position in 1..=chain.len() {
                let letter = chain.letter(position);
                for (name, id) in chain.atoms(position) {
                    found.push((format!("{letter}{position}.{name}"), id));
                }
            }
        }
        found.extend(rings.atoms());
    }
    for locant in locants {
        // What comes before the last full stop says where to look: a
        // ring's name, or else a position in the chain.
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
        let symbol = mol.atom(id).element.symbol();
        let _ = writeln!(out, "{locant:<width$}{symbol}#{}", id.index() + 1);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn find(input: &str, locants: &[&str]) -> Result<String, String> {
        let mol = smiles::parse(input).unwrap().into_molecule();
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
        // Counted back from the C terminus.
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
        // Counted back from the 3′ end: of two thymidines, the second.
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
        // Its 21 names, and the numbers of its two rings on their own.
        let all = find(tmp, &[]).unwrap();
        assert_eq!(all.lines().count(), 21 + 6 + 5);
        assert!(all.contains("pyrimidine.N1") && all.contains("furan.O1"));
    }
}

#[cfg(test)]
mod ring_tests {
    use super::*;

    fn find(input: &str, locants: &[&str]) -> Result<String, String> {
        let mol = smiles::parse(input).unwrap().into_molecule();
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
    fn rings_alike_are_told_apart() {
        // Nicotine has two rings, each with a 2; 2,2'-bipyridine two alike.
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
        // Tryptophan: its residue's names, and its indole's numbers.
        let trp = "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O";
        let out = find(trp, &["1.CA", "W1.NE1", "indole.N1", "3"]).unwrap();
        let atoms: Vec<&str> = out.lines().map(|l| l.rsplit(' ').next().unwrap()).collect();
        assert_eq!(atoms, ["C#2", "N#6", "N#6", "C#4"]);
        assert!(find(trp, &[]).unwrap().contains("indole.C3a"));
    }
}
