//! `mm locate`: find atoms of a peptide or nucleic acid by residue and
//! atom name, as in `S2.OG`.

use std::fmt::Write as _;
use std::process::ExitCode;

use clap::Args;
use mm_bio::{AminoAcid, AminoAtom, Classification, NucleicAcid, Nucleobase, NucleotideAtom};
use mm_bio::{Peptide, Residue};
use mm_core::{AtomId, Molecule};
use mm_parse::smiles;

#[derive(Args)]
pub struct LocateArgs {
    /// The SMILES. Quote it if it holds brackets or parentheses
    smiles: String,
    /// Atoms to find, each a position and a name: 2.OG, or S2.OG to also
    /// check the residue is serine. With none, every named atom is listed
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

/// A locant as written, taken apart: `S2.OG` is `S`, 2 and `OG`.
#[derive(Debug, PartialEq)]
struct Written<'a> {
    letter: Option<char>,
    position: usize,
    atom: &'a str,
}

fn written(locant: &str) -> Result<Written<'_>, String> {
    let bad = || format!("'{locant}' is not a position and an atom name, as in 2.OG or S2.OG");
    let (residue, atom) = locant.split_once('.').ok_or_else(bad)?;
    let digits = residue.trim_start_matches(|c: char| c.is_ascii_alphabetic());
    let letter = &residue[..residue.len() - digits.len()];
    let mut letters = letter.chars();
    let letter = match (letters.next(), letters.next()) {
        (letter, None) => letter.map(|c| c.to_ascii_uppercase()),
        _ => return Err(bad()),
    };
    let position = digits.parse().map_err(|_| bad())?;
    if atom.is_empty() {
        return Err(bad());
    }
    Ok(Written {
        letter,
        position,
        atom,
    })
}

/// The chain atoms are found in.
enum Chain {
    Peptide(Peptide),
    Nucleic(NucleicAcid),
}

impl Chain {
    fn of(mol: &Molecule) -> Result<Chain, String> {
        let one = |residue: Residue| Peptide {
            residues: vec![residue],
            cyclic: false,
        };
        match mm_bio::classify(mol) {
            Classification::AminoAcid(residue) | Classification::AminoAcidResidue(residue) => {
                Ok(Chain::Peptide(one(residue)))
            }
            Classification::Peptide(peptide) => Ok(Chain::Peptide(peptide)),
            Classification::NucleicAcid(found) => Ok(Chain::Nucleic(found)),
            Classification::Saccharide(_) | Classification::Lipid(_) | Classification::Other => {
                Err("not an amino acid, peptide or nucleic acid".to_owned())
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
            atom,
        } = written(locant)?;
        if position == 0 || position > self.len() {
            return Err(format!(
                "{locant}: no position {position}, the chain has 1 to {}",
                self.len()
            ));
        }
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

/// Each locant with the atom it names, a line each; or every named atom
/// if there are no locants.
fn located(mol: &Molecule, locants: &[String]) -> Result<String, String> {
    let chain = Chain::of(mol)?;
    let mut out = String::new();
    let mut line = |locant: &str, id: AtomId| {
        let symbol = mol.atom(id).element.symbol();
        let _ = writeln!(out, "{locant:<10}{symbol}#{}", id.index() + 1);
    };
    if locants.is_empty() {
        for position in 1..=chain.len() {
            for (name, id) in chain.atoms(position) {
                line(&format!("{}{position}.{name}", chain.letter(position)), id);
            }
        }
    }
    for locant in locants {
        line(locant, chain.find(locant)?);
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
            atom,
        };
        assert_eq!(written("S2.OG"), Ok(parts(Some('S'), 2, "OG")));
        assert_eq!(written("12.ca"), Ok(parts(None, 12, "ca")));
        assert_eq!(written("a3.C5'"), Ok(parts(Some('A'), 3, "C5'")));
        for bad in ["", "OG", "S.OG", "Ser2.OG", "2.", "S2", "2a.OG", "-2.OG"] {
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
        for (locant, error) in [
            ("A2.OG", "A2.OG: position 2 is S, not A"),
            ("3.CA", "3.CA: no position 3, the chain has 1 to 2"),
            ("0.CA", "0.CA: no position 0, the chain has 1 to 2"),
            ("1.CB", "1.CB: G1 has no atom CB"),
            ("1.C5'", "1.C5': C5' is not an amino acid atom name"),
            ("Z1.CA", "Z1.CA: Z is not a residue letter"),
        ] {
            assert_eq!(find(gly_ser, &[locant]), Err(error.to_owned()));
        }
        assert!(find("CCO", &[]).is_err());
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
        assert_eq!(
            find(tmp, &["1.CA"]),
            Err("1.CA: CA is not a nucleotide atom name".to_owned())
        );
        assert_eq!(find(tmp, &[]).unwrap().lines().count(), 21);
    }
}
