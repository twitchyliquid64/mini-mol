use std::process::ExitCode;

use clap::{Args, CommandFactory, Parser, Subcommand};
use clap_complete::Shell;

mod classify;
mod convert;
mod descriptors;
mod draw;
mod find;
mod locate;
mod react;
mod shape;
mod smiles;
mod standardise;
mod structures;

#[derive(Parser)]
#[command(name = "mm", version)]
#[command(about = "A small toolkit for working with molecules")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Read a SMILES string and describe the molecule
    #[command(
        long_about = "Read a SMILES string and describe the molecule: its canonical SMILES, formula, weight, \
                      atoms, bonds, stereo and rings, and whether each ring is aromatic.\n\n\
                      The canonical SMILES is one string for each molecule, however it was written: two inputs are the same molecule exactly when their canonical SMILES are equal. It is mini-mol's own and is not the canonical SMILES of RDKit or other toolkits. With --canonical, only the canonical SMILES is printed.\n\n\
                      Atoms are shown as their element and their position in the order the SMILES writes them, from 1: N#2 is the second atom written. These are not IUPAC locants; where a ring has a numbering of its own, as purine and indole have, its locants are listed too.\n\n   \
                      mm smiles 'Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine'\n   \
                      mm smiles --canonical 'OCC'"
    )]
    Smiles(smiles::SmilesArgs),
    /// Classify the molecule of a SMILES string: a peptide, DNA, a sugar,
    /// an alcohol
    #[command(
        long_about = "Read a SMILES string and say whether the molecule is an amino acid, an amino acid residue, a peptide, or DNA or RNA, with the sequence of a peptide or nucleic acid; a simple sugar, by name; or a fatty acid, glyceride, phospholipid or steroid. A molecule that is none of these is given by its functional groups: an alcohol, a ketone, an alkane.\n\n   \
                      mm classify 'NCC(=O)N[C@@H](C)C(=O)O'"
    )]
    Classify(classify::ClassifyArgs),
    /// Calculate the descriptors of a molecule: weight, log P, TPSA, QED
    #[command(
        long_about = "Read a SMILES string and print the descriptors of the molecule: its average and exact mass, the counts of heavy atoms, heteroatoms, hydrogen bond donors and acceptors and rotatable bonds, the topological polar surface area, the Wildman-Crippen log P and molar refractivity, the fraction of sp3 carbons, the counts of rings and stereocentres, and QED, the quantitative estimate of drug-likeness.\n\n\
                      Each descriptor has the definition and the value that RDKit gives it, and the name of the function that calculates it in the mm-descriptors crate. The donors and acceptors are those of Lipinski's rule of five, as RDKit counts them, and the number of rules of five that the molecule breaks is given too. The aromaticity comes from Hückel's rule, so a few molecules, such as azulene, have rings that RDKit does not take as aromatic.\n\n\
                      A mass is unknown if the molecule has an isotope that the table of isotopes does not have. With --json, the descriptors are printed as one JSON object.\n\n   \
                      mm descriptors 'CC(=O)Oc1ccccc1C(=O)O aspirin'\n   \
                      mm descriptors --json 'CCO'"
    )]
    Descriptors(descriptors::DescriptorsArgs),
    /// Find atoms by their names in a peptide or nucleic acid, or their locants on a ring
    #[command(
        long_about = "Read a SMILES string and find atoms by the names chemists give them.\n\nIn an amino acid, peptide, DNA or RNA, by position in the chain and atom name: 2.OG is the OG of the second residue, and S2.OG also checks that residue is serine. Positions count from 1, from the N terminus or the 5′ end; with a minus sign they count back from the C terminus or the 3′ end, so -1.O3' is the O3' of the last nucleotide. Nucleotide atoms are named as in 1.C5' and 1.N9.\n\nOn a ring with a numbering of its own, such as purine, indole, pyridine or a steroid's four rings, by locant: 9, or N9 to also check that atom is a nitrogen, or purine.N9 where more than one ring has a 9. A ring is numbered as its parent whatever is on it and however saturated it is. Benzene and other rings whose numbering depends on what is on them are not numbered.\n\nWith no locants, every named atom is listed. Atoms are shown as their element and their position in the order the SMILES writes them, from 1.\n\n   \
                      mm locate 'NCC(=O)N[C@@H](CO)C(=O)O' S2.OG 1.CA\n   \
                      mm locate 'Cn1cnc2c1c(=O)n(C)c(=O)n2C' N7 purine.C8"
    )]
    Locate(locate::LocateArgs),
    /// List the atoms that are likely nucleophiles and electrophiles
    #[command(
        long_about = "Read a SMILES string and list the atoms likely to give a pair of electrons to a new bond, the nucleophiles, and those likely to take one, the electrophiles, the strongest of each first.\n\nEach line gives the atom, a score from 0 to 1, the atom's partial charge, and why it is listed: a lone pair, a π bond, a carbonyl carbon, a conjugate acceptor, a leaving group. The sites are found by rule. A lone pair is scored by its element and charge, less what a π system beside it holds it by; a carbon of a π system by Hückel's method, as what the system loses when the carbon makes the new bond; a carbon with a leaving group by the group and by how crowded it is. The score orders the sites of a molecule and is no rate: nothing is known of the solvent or the other reactant. The partial charge is Gasteiger's.\n\nThe molecule is taken as written, so an amine is a nucleophile and an ammonium ion is not. Atoms are shown as their element and their position in the order the SMILES writes them, from 1.\n\n   \
                      mm react 'C=CC(=O)Nc1ccccc1'"
    )]
    React(react::ReactArgs),
    /// Find a SMARTS pattern in a SMILES string and list the matches
    #[command(
        name = "match",
        long_about = "Read a SMARTS pattern and a SMILES string, and list each place in the molecule where the pattern occurs. Each line gives the atom of the molecule that each atom of the pattern matches, in the order of the atoms of the pattern.\n\nThe pattern follows Daylight SMARTS, with recursive patterns $(...) and RDKit's ^ for hybridisation. The aromaticity of the molecule comes from Hückel's rule, so a molecule written with alternating single and double bonds matches an aromatic pattern. As in RDKit, a set of atoms is listed once, however many ways the pattern maps onto it; --all lists every map. The chirality and double bond geometry of the pattern are tested only with --stereo.\n\nAtoms are shown as their element and their position in the order the SMILES writes them, from 1.\n\n   \
                      mm match '[OX2H][CX4]' 'OCC(O)CO glycerol'\n   \
                      mm match 'c1ccccc1' 'c1ccc2ccccc2c1'"
    )]
    Match(find::MatchArgs),
    /// Draw a SMILES string, as an SVG image or in the terminal
    #[command(
        long_about = "Read a SMILES string and draw the molecule as a skeletal formula: in SVG, or in text, with the bonds in braille dots, which is what a terminal is shown. The coordinates are made up for the drawing: rings are regular polygons and chains zigzag. Double bonds are drawn cis or trans as stated, and each tetrahedral centre with a stated handedness gets a wedged or hashed bond; in text a wedge is a line that thickens, and a hashed bond a dotted one.\n\n   \
                      mm draw 'Cn1cnc2c1c(=O)n(C)c(=O)n2C'\n   \
                      mm draw 'Cn1cnc2c1c(=O)n(C)c(=O)n2C' -o caffeine.svg"
    )]
    Draw(draw::DrawArgs),
    /// Describe and draw a molecule in three dimensions, from a file of its coordinates
    #[command(
        long_about = "Read a molecule with 3D coordinates and say what its shape is like: how far it reaches each way, how much of its surface water can reach, whether any atoms are in each other's way, its energy by the Universal Force Field, and its partial charges with the dipole they make.\n\n\
                      The file is a component of the PDB's Chemical Component Dictionary (.cif), a Molfile (.mol), an SDF file (.sdf) or an XYZ file (.xyz). Atoms are named as a component names them, and otherwise by their element and their number in the file, from 1: O1. The bonds of an XYZ file are guessed from the distances between its atoms, with the total charge that --charge gives.\n\nWith --hartree-fock, also its energy, orbitals, charges and dipole by the Hartree–Fock method in the STO-3G basis: quantum mechanics from the nuclei and electrons alone. That takes no time for water, a second or so for an amino acid and a minute or two for a nucleotide.\n\nWith -o, draw the molecule as balls and sticks in SVG, turned to show as much of itself as it can.\n\nA component's file is at https://files.rcsb.org/ligands/download/ATP.cif, with its id in place of ATP.\n\n   \
                      mm shape ALA.cif\n   \
                      mm shape caffeine.sdf\n   \
                      mm shape ATP.cif -o atp.svg --colour charge"
    )]
    Shape(shape::ShapeArgs),
    /// Convert molecules between SMILES, Molfile, SDF and XYZ files
    #[command(
        long_about = "Read molecules from a file and write them to another file. The format of each file comes from its extension: .smi (one SMILES on each line, with an optional title), .mol (a V2000 Molfile), .sdf (Molfiles with data fields), .xyz (elements and 3D positions), and .cif (components of the PDB's Chemical Component Dictionary, read only). A SMILES string can be given in place of the input file.\n\n\
                      A molecule with no coordinates is written to .mol or .sdf in 2D, laid out as mm draw lays it out. With --3d, or for .xyz, a molecule with no 3D coordinates gets every hydrogen as an atom and 3D positions minimised by the Universal Force Field. Stereo is kept: wedges in 2D, the positions themselves in 3D.\n\n\
                      An XYZ file has no bonds. They are guessed from the distances between the atoms, with the bond orders and charges that fit the total charge, which --charge gives (0 if not given).\n\n   \
                      mm convert 'N[C@@H](C)C(=O)O alanine' -o alanine.mol\n   \
                      mm convert molecules.smi -o molecules.sdf --3d\n   \
                      mm convert acetate.xyz --charge -1 -o acetate.sdf"
    )]
    Convert(convert::ConvertArgs),
    /// Convert a SMILES string to its standard form or to a parent
    #[command(
        long_about = "Read a SMILES string and print the canonical SMILES of its standard form. Sources write one compound in different ways: a salt with a bond to the metal or with charges, a nitro group with or without charges, an acid or its anion. The standard form is the same for all of them.\n\nThe operations follow the rdMolStandardize module of RDKit, with its rules: remove the bonds between metals and non-metals, convert each functional group to one form, and move the hydrogens so that the strongest acids are ionised first.\n\nWith --parent, a parent is printed. The fragment parent is the largest component, without counter-ions and solvents. The charge parent is the fragment parent with its charges removed where a hydrogen can remove them. The tautomer parent is the canonical tautomer. The super parent is the charge parent with no isotopes and no stereo, as its canonical tautomer: it is a key that finds the same compound in different sources.\n\nWith --steps, the molecule is printed after each operation.\n\n   \
                      mm standardise 'CC(=O)O[Na]'\n   \
                      mm standardise --parent super --steps '[Na+].[O-]c1ccccn1'"
    )]
    Standardise(standardise::StandardiseArgs),
    /// List the tautomers of a SMILES string, with their scores
    #[command(
        long_about = "Read a SMILES string and list its tautomers: the molecules that differ from it in the position of a hydrogen and of the double bonds, as a ketone and its enol do. Each line gives the score of a tautomer and its canonical SMILES. The canonical tautomer, which has the highest score, is first.\n\nThe transforms and the score are those of RDKit. The score prefers aromatic rings and bonds such as C=O. It selects one tautomer in the same way for every input and is no measure of stability. The aromaticity comes from Hückel's rule, and a tie between two tautomers is decided by mini-mol's canonical SMILES, so the canonical tautomer of a few molecules is not that of RDKit.\n\nA centre or a double bond that takes part in a transform loses its stereo. The search stops at 1,000 tautomers, and says so.\n\n   \
                      mm tautomers 'Oc1ccccn1'"
    )]
    Tautomers(standardise::TautomersArgs),
    /// Generate shell completion script
    #[command(
        long_about = "Generate a shell tab-completion script for mm.\nSupported shells include bash, zsh, elvish and fish.\n\n   source <(mm completions bash)"
    )]
    Completions(CompletionsArgs),
}

#[derive(Args)]
struct CompletionsArgs {
    /// The shell to generate completions for
    shell: Shell,
}

fn main() -> ExitCode {
    match Cli::parse().command {
        Command::Smiles(args) => smiles::run(args),
        Command::Classify(args) => classify::run(args),
        Command::Descriptors(args) => descriptors::run(args),
        Command::Locate(args) => locate::run(args),
        Command::React(args) => react::run(args),
        Command::Match(args) => find::run(args),
        Command::Draw(args) => draw::run(args),
        Command::Shape(args) => shape::run(args),
        Command::Convert(args) => convert::run(args),
        Command::Standardise(args) => standardise::run(args),
        Command::Tautomers(args) => standardise::run_tautomers(args),
        Command::Completions(args) => {
            clap_complete::generate(
                args.shell,
                &mut Cli::command(),
                "mm",
                &mut std::io::stdout(),
            );
            ExitCode::SUCCESS
        }
    }
}
