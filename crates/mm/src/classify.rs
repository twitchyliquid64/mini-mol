//! `mm classify`: reports whether a molecule is an amino acid, a peptide, a
//! nucleic acid, a sugar or a lipid. For any other molecule, it reports the
//! class that the functional groups give.

use std::process::ExitCode;

use clap::Args;
use mm_algo::{FunctionalGroup, GroupKind, compound_class, functional_groups};
use mm_bio::sequence::NucleicKind;
use mm_bio::{
    CCap, Chirality, Classification, End, FattyAcid, Lipid, NCap, Residue, Saccharide, SideChain,
};
use mm_core::CheckedMolecule;
use mm_parse::smiles;

#[derive(Args)]
pub struct ClassifyArgs {
    /// The SMILES, optionally followed by a title. Quote it if it contains
    /// brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,
}

pub fn run(args: ClassifyArgs) -> ExitCode {
    let input = args.smiles.join(" ");
    match smiles::parse(&input) {
        Ok(parsed) => {
            print!("{}", describe(parsed.molecule()));
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("error: {}", e.pointed(&input));
            ExitCode::FAILURE
        }
    }
}

/// Returns the classification of the molecule, one fact per line.
fn describe(mol: &CheckedMolecule) -> String {
    let mut out = String::new();
    let mut line = |label: &str, value: String| {
        out += &format!("{label:<10}{value}\n");
    };
    // The recognition refuses a molecule with a wildcard atom. Such a
    // molecule is in no biological class.
    match mm_bio::classify(mol).unwrap_or(Classification::Other) {
        Classification::AminoAcid(residue) => {
            line("kind", "amino acid".to_owned());
            line("is", name(&residue));
        }
        Classification::AminoAcidResidue(residue) => {
            line("kind", "amino acid residue".to_owned());
            line("is", name(&residue));
            line(
                "ends",
                format!(
                    "N {}, C {}",
                    end(residue.n_end.map(NCap::name)),
                    end(residue.c_end.map(CCap::name))
                ),
            );
        }
        Classification::Peptide(peptide) => {
            let ring = if peptide.cyclic { "cyclic " } else { "" };
            line("kind", format!("{ring}peptide, {} residues", peptide.len()));
            line("sequence", peptide.sequence().to_string());
            if let Some(helm) = peptide.helm() {
                line("helm", helm);
            }
            let (first, last) = (&peptide.units[0], peptide.units.last().unwrap());
            if !peptide.cyclic && (first.n_end, last.c_end) != (End::Free, End::Free) {
                line(
                    "ends",
                    format!(
                        "N {}, C {}",
                        end(first.n_end.map(NCap::name)),
                        end(last.c_end.map(CCap::name))
                    ),
                );
            }
            let changed: Vec<String> = peptide
                .units
                .iter()
                .enumerate()
                .filter(|(_, residue)| residue.is_modified())
                .map(|(i, residue)| format!("{} {}", i + 1, form(residue)))
                .collect();
            if !changed.is_empty() {
                line("modified", changed.join(", "));
            }
        }
        Classification::NucleicAcid(found) => {
            let kind = match found.kind() {
                NucleicKind::Dna => "DNA",
                NucleicKind::Rna => "RNA",
            };
            let n = found.len();
            let ring = if found.cyclic { "cyclic " } else { "" };
            let s = if n == 1 { "" } else { "s" };
            line("kind", format!("{ring}{kind}, {n} nucleotide{s}"));
            line("sequence", found.sequence().to_string());
        }
        Classification::Saccharide(sugar) => saccharide(&sugar, &mut line),
        Classification::Lipid(Lipid::FattyAcid(acid)) => {
            line("kind", "fatty acid".to_owned());
            line("is", chain(&acid));
        }
        Classification::Lipid(Lipid::Glyceride(found)) => {
            line("kind", found.name().to_owned());
            line("chains", chains(&found.chains));
        }
        Classification::Lipid(Lipid::Phospholipid(found)) => {
            line("kind", "phospholipid".to_owned());
            if let Some(name) = found.name() {
                line("is", name.to_owned());
            }
            line("chains", chains(&found.chains));
        }
        Classification::Lipid(Lipid::Steroid(_)) => line("kind", "steroid".to_owned()),
        Classification::Other => {
            let groups = functional_groups(mol);
            line(
                "kind",
                compound_class(mol, &groups).unwrap_or("other").to_owned(),
            );
            if !groups.is_empty() {
                line("groups", counted(&groups));
            }
        }
    }
    out
}

fn saccharide(sugar: &Saccharide, line: &mut impl FnMut(&str, String)) {
    let names: Vec<String> = sugar.units.iter().map(|unit| unit.name()).collect();
    if let [unit] = &sugar.units[..] {
        line("kind", "monosaccharide".to_owned());
        let class = match unit.sugar {
            Some(_) => format!(" ({})", unit.class()),
            None => String::new(),
        };
        line("is", format!("{}{class}", names[0]));
        return;
    }
    line(
        "kind",
        match sugar.units.len() {
            2 => "disaccharide".to_owned(),
            3 => "trisaccharide".to_owned(),
            n => format!("oligosaccharide, {n} units"),
        },
    );
    line("units", names.join(", "));
    let links: Vec<String> = sugar
        .links
        .iter()
        .map(|link| {
            let from = sugar.units[link.from].carbons.iter();
            let anomeric = sugar.units[link.from].anomeric();
            let carbon = from.take_while(|&&c| c != anomeric).count() + 1;
            format!(
                "{} C{carbon} to {} C{}",
                link.from + 1,
                link.to + 1,
                link.position
            )
        })
        .collect();
    line("links", links.join(", "));
}

/// Returns the name and the shorthand of a fatty acid: `oleic acid, 18:1
/// (9Z)`.
fn chain(acid: &FattyAcid) -> String {
    match acid.name() {
        Some(name) => format!("{name}, {}", acid.shorthand()),
        None => acid.shorthand(),
    }
}

fn chains(acids: &[FattyAcid]) -> String {
    let each: Vec<String> = acids.iter().map(chain).collect();
    each.join("; ")
}

/// Returns each kind of functional group with its count: `2 primary
/// alcohols`.
fn counted(groups: &[FunctionalGroup]) -> String {
    let mut kinds: Vec<GroupKind> = groups.iter().map(|group| group.kind).collect();
    kinds.sort();
    kinds.dedup();
    let each: Vec<String> = kinds
        .iter()
        .map(|kind| {
            let n = groups.iter().filter(|group| group.kind == *kind).count();
            match n {
                1 => kind.name().to_owned(),
                _ => format!("{n} {}s", kind.name()),
            }
        })
        .collect();
    each.join(", ")
}

fn name(residue: &Residue) -> String {
    let hand = match residue.chirality {
        Chirality::L => "L-",
        Chirality::D => "D-",
        Chirality::Unstated | Chirality::Achiral => "",
    };
    if let Some(SideChain::Noncanonical(noncanonical)) = residue.kind {
        return format!(
            "{hand}{} ({}), not one of the twenty",
            form(residue),
            noncanonical.code()
        );
    }
    match residue.amino_acid() {
        Some(acid) if residue.variant().is_some() || residue.n_methyl => format!(
            "{hand}{}, a form of {} ({}, {})",
            form(residue),
            acid.name(),
            acid.code(),
            acid.letter()
        ),
        Some(acid) => format!("{hand}{} ({}, {})", acid.name(), acid.code(), acid.letter()),
        None => "not one of the twenty".to_owned(),
    }
}

/// Returns the name of the modified form of a residue of a known amino
/// acid.
fn form(residue: &Residue) -> String {
    let methyl = if residue.n_methyl { "N-methyl" } else { "" };
    let name = residue.kind.map_or("residue", SideChain::name);
    format!("{methyl}{name}")
}

fn end(end: End<&'static str>) -> &'static str {
    match end {
        End::Free => "free",
        End::Open => "open",
        End::Peptide => "peptide bond",
        End::Capped(cap) => cap,
        End::Other => "other",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn described(input: &str) -> String {
        describe(smiles::parse(input).unwrap().molecule())
    }

    #[test]
    fn describes_each_kind() {
        assert_eq!(
            described("N[C@@H](C)C(=O)O"),
            "kind      amino acid\nis        L-alanine (Ala, A)\n"
        );
        assert_eq!(
            described("[NH]C[C]=O"),
            "kind      amino acid residue\nis        glycine (Gly, G)\nends      N open, C open\n"
        );
        assert_eq!(
            described("NCC(=O)N[C@@H](C)C(=O)O"),
            "kind      peptide, 2 residues\nsequence  GA\nhelm      PEPTIDE1{G.A}$$$$V2.0\n"
        );
        assert_eq!(
            described("Nc1ncnc2c1ncn2C1OC(CO)C(O)C1O"),
            "kind      RNA, 1 nucleotide\nsequence  A\n"
        );
        assert_eq!(
            described("CCO"),
            "kind      alcohol\ngroups    primary alcohol\n"
        );
    }

    #[test]
    fn describes_sugars_and_lipids() {
        assert_eq!(
            described("C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)O"),
            "kind      monosaccharide\nis        α-D-glucopyranose (aldohexose)\n"
        );
        assert_eq!(
            described("OCC1OC(O)C(O)C(O)C1O"),
            "kind      monosaccharide\nis        aldohexopyranose\n"
        );
        // Sucrose.
        assert_eq!(
            described(
                "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@]2([C@H]([C@@H]([C@H](O2)CO)O)O)CO)O)O)O)O"
            ),
            "kind      disaccharide\nunits     α-D-glucopyranose, β-D-fructofuranose\n\
             links     1 C1 to 2 C2\n"
        );
        assert_eq!(
            described("CCCCCCCC/C=C\\CCCCCCCC(=O)O"),
            "kind      fatty acid\nis        oleic acid, 18:1 (9Z)\n"
        );
        assert_eq!(
            described("CCCCCCCCCCCCCCCC(=O)OCC(OC(=O)CCCCCCCC=CCCCCCCCC)COC(=O)CCCCCCCCCCC"),
            "kind      triglyceride\n\
             chains    palmitic acid, 16:0; 18:1 (9); lauric acid, 12:0\n"
        );
        assert_eq!(
            described("CCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCC"),
            "kind      phospholipid\nis        phosphatidylcholine\n\
             chains    palmitic acid, 16:0; palmitic acid, 16:0\n"
        );
        // Testosterone.
        assert_eq!(
            described("C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C"),
            "kind      steroid\n"
        );
    }

    #[test]
    fn a_molecule_with_a_wildcard_atom_is_in_no_biological_class() {
        // This molecule is an alanine residue with a wildcard at each end.
        assert_eq!(described("*N[C@@H](C)C(*)=O"), "kind      other\n");
    }

    #[test]
    fn describes_other_molecules_by_their_groups() {
        for (input, expected) in [
            ("CCCC", "kind      alkane\n"),
            ("C=CC", "kind      alkene\ngroups    alkene\n"),
            (
                "Cc1ccccc1",
                "kind      aromatic hydrocarbon\ngroups    aromatic ring\n",
            ),
            (
                "OCC(O)CO",
                "kind      triol\ngroups    2 primary alcohols, secondary alcohol\n",
            ),
            ("CC(C)=O", "kind      ketone\ngroups    ketone\n"),
            (
                "Oc1ccccc1",
                "kind      phenol\ngroups    aromatic ring, phenol\n",
            ),
            // The molecule has groups of more than one type.
            (
                "NCCO",
                "kind      other\ngroups    primary alcohol, primary amine\n",
            ),
            // The nitrogen of pyridine and the oxygen of water are not in a
            // known group.
            ("c1ccncc1", "kind      other\ngroups    aromatic ring\n"),
            ("O", "kind      other\n"),
        ] {
            assert_eq!(described(input), expected, "{input}");
        }
    }

    #[test]
    fn describes_ends_variants_and_modifications() {
        // A capped peptide with a phosphoserine and an N-methylalanine.
        assert_eq!(
            described("CC(=O)NCC(=O)N[C@@H](COP(=O)(O)O)C(=O)N(C)[C@@H](C)C(=O)N"),
            "kind      peptide, 3 residues\nsequence  GSA\n\
             helm      PEPTIDE1{[ac].G.[Ser_PO3H2].[meA].[am]}$$$$V2.0\n\
             ends      N acetyl, C amide\nmodified  2 phosphoserine, 3 N-methylalanine\n"
        );
        // The C terminus is a methyl ester, which is not a named cap.
        assert_eq!(
            described("NCC(=O)NCC(=O)OC"),
            "kind      peptide, 2 residues\nsequence  GG\nhelm      PEPTIDE1{G.G.[-OMe]}$$$$V2.0\n\
             ends      N free, C methyl ester\n"
        );
        assert_eq!(
            described("O=C(c1ccccc1)NCC(=O)NCC(=O)O"),
            "kind      peptide, 2 residues\nsequence  GG\nends      N other, C free\n"
        );
        // A cyclic peptide has no ends.
        assert_eq!(
            described("C1C(=O)N[C@@H](C)C(=O)N1"),
            "kind      cyclic peptide, 2 residues\nsequence  GA\n\
             helm      PEPTIDE1{G.A}$PEPTIDE1,PEPTIDE1,2:R2-1:R1$$$V2.0\n"
        );
        assert_eq!(
            described("N[C@H](COP(=O)(O)O)C(=O)O"),
            "kind      amino acid\nis        D-phosphoserine, a form of serine (Ser, S)\n"
        );
        assert_eq!(
            described("CNCC(=O)O"),
            "kind      amino acid\nis        N-methylglycine, a form of glycine (Gly, G)\n"
        );
        assert_eq!(
            described("NCCC[C@H](N)C(=O)O"),
            "kind      amino acid\nis        L-ornithine (Orn), not one of the twenty\n"
        );
        assert_eq!(
            described("N[C@@H](CCCCCN)C(=O)O"),
            "kind      amino acid\nis        not one of the twenty\n"
        );
        assert_eq!(
            described("N[C@@H](C)[C]=O"),
            "kind      amino acid residue\nis        L-alanine (Ala, A)\nends      N free, C open\n"
        );
        assert_eq!(
            described("OCC1OC(n2cc(C)c(=O)[nH]c2=O)CC1OP(=O)(O)OCC1OC(n2cnc3c(N)ncnc23)CC1O"),
            "kind      DNA, 2 nucleotides\nsequence  TA\n"
        );
    }
}
