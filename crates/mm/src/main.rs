use std::process::ExitCode;

use clap::{Args, CommandFactory, Parser, Subcommand};
use clap_complete::Shell;

mod classify;
mod convert;
mod descriptors;
mod draw;
mod find;
mod fingerprint;
mod fragment;
mod locate;
mod minimise;
mod protonate;
mod react;
mod rxn;
mod shape;
mod similar;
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
                      Atoms are shown as their element and their position in the order of the atoms in the SMILES, from 1: N#2 is the second atom written. These are not IUPAC locants; where a ring has a numbering of its own, as purine and indole have, its locants are listed too.\n\n   \
                      mm smiles 'Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine'\n   \
                      mm smiles --canonical 'OCC'"
    )]
    Smiles(smiles::SmilesArgs),
    /// Classify the molecule of a SMILES string: a peptide, DNA, a sugar,
    /// an alcohol
    #[command(
        long_about = "Read a SMILES string and say whether the molecule is an amino acid, an amino acid residue, a peptide, or DNA or RNA, with the sequence of a peptide or nucleic acid; a simple sugar, by name; or a fatty acid, glyceride, phospholipid or steroid. For any other molecule, the command gives its functional groups: an alcohol, a ketone, an alkane.\n\n   \
                      mm classify 'NCC(=O)N[C@@H](C)C(=O)O'"
    )]
    Classify(classify::ClassifyArgs),
    /// Calculate the descriptors of a molecule: weight, log P, TPSA, QED
    #[command(
        long_about = "Read a SMILES string and print the descriptors of the molecule: its average and exact mass, the counts of heavy atoms, heteroatoms, hydrogen bond donors and acceptors and rotatable bonds, the topological polar surface area, the Wildman-Crippen log P and molar refractivity, the fraction of sp3 carbons, the counts of rings and stereocentres, and QED, the quantitative estimate of drug-likeness.\n\n\
                      Each descriptor has the definition and the value that RDKit gives it, and the name of the function that calculates it in the mm-descriptors crate. The donors and acceptors are those of Lipinski's rule of five, as RDKit counts them, and the output also gives the number of rule-of-five violations. The aromaticity comes from Hückel's rule, so a few molecules, such as azulene, have rings that RDKit does not consider aromatic.\n\n\
                      A mass is unknown if the molecule has an isotope that the table of isotopes does not have. With --json, the descriptors are printed as one JSON object.\n\n   \
                      mm descriptors 'CC(=O)Oc1ccccc1C(=O)O aspirin'\n   \
                      mm descriptors --json 'CCO'"
    )]
    Descriptors(descriptors::DescriptorsArgs),
    /// Find atoms by their names in a peptide or nucleic acid, or their locants on a ring
    #[command(
        long_about = "Read a SMILES string and find atoms by the names chemists give them.\n\nIn an amino acid, peptide, DNA or RNA, give the position in the chain and the atom name: 2.OG is the OG of the second residue, and S2.OG also checks that the residue is serine. Positions count from 1, from the N terminus or the 5′ end; with a minus sign they count back from the C terminus or the 3′ end, so -1.O3' is the O3' of the last nucleotide. Nucleotide atoms are named as in 1.C5' and 1.N9.\n\nOn a ring with a numbering of its own, such as purine, indole, pyridine or a steroid's four rings, give the locant: 9, or N9 to also check that the atom is a nitrogen, or purine.N9 where more than one ring has a 9. A ring has the numbering of its parent ring for all substituents and all degrees of saturation. Benzene and other rings whose numbering depends on what is on them are not numbered.\n\nWith no locants, every named atom is listed. Atoms are shown as their element and their position in the order of the atoms in the SMILES, from 1.\n\n   \
                      mm locate 'NCC(=O)N[C@@H](CO)C(=O)O' S2.OG 1.CA\n   \
                      mm locate 'Cn1cnc2c1c(=O)n(C)c(=O)n2C' N7 purine.C8"
    )]
    Locate(locate::LocateArgs),
    /// List the reactive sites, acids, bases and leaving groups of a molecule, or the roles of a reagent
    #[command(
        long_about = "Read a SMILES string and list the facts about the molecule that the rules of organic reactions use: the nucleophiles, the electrophiles, the acids and bases, the leaving groups and the environment of each carbon of a site or a leaving group.\n\nThe nucleophiles are the atoms likely to give a pair of electrons to a new bond, and the electrophiles are those likely to take one. The strongest of each is first. Each line gives the atom, a score from 0 to 1, the atom's partial charge, its hardness in the hard and soft acid-base model, and why it is listed: a lone pair, a π bond, a carbonyl carbon, a conjugate acceptor, a leaving group. The sites are found by rule. The score of a lone pair comes from its element and charge, minus the amount by which an adjacent π system holds it. The score of a carbon of a π system comes from Hückel's method, as the energy that the system loses when the carbon makes the new bond. The score of a carbon with a leaving group comes from the group and from the steric hindrance at the carbon. The score orders the sites of one molecule. It is not a rate, because the command has no data about the solvent or the other reactant. The partial charge is Gasteiger's.\n\nThe acids are the atoms that can lose a hydrogen, with the aqueous pKa of their class, the strongest first. The bases are the atoms that can gain a hydrogen, with the pKa of the conjugate acid, the strongest first. A leaving group line gives the pKa of the conjugate acid of the group, its kind, its atom and carbon, and whether it leaves as written or only after protonation. Below it are the β carbons that have a hydrogen, with the alkene that an elimination toward each gives. A carbon line gives the class of the carbon, and for a saturated carbon its substitution, the groups next to it and whether it is a bridgehead.\n\nWith --reagent, the command reads the molecule as a reagent and lists its name if it is in the table of named reagents, its roles (base, nucleophile, Brønsted acid, hydride donor, oxidant and others) and its spectator ions.\n\nThe command uses the molecule as written, so an amine is a nucleophile and an ammonium ion is not. Atoms are shown as their element and their position in the order of the atoms in the SMILES, from 1.\n\n   \
                      mm react 'C=CC(=O)Nc1ccccc1'\n   \
                      mm react 'CC(Br)CC'\n   \
                      mm react --reagent 'CC(C)(C)[O-].[K+]'"
    )]
    React(react::ReactArgs),
    /// Work with reactions: search in a reaction, run a transform, predict products, find a route
    #[command(
        long_about = "Work with reactions. A reaction is written as a reaction SMILES, reactants>agents>products, with an atom map such as :1 on an atom to say which reactant atom becomes which product atom. A pattern or a transform is written as a reaction SMARTS.\n\n   \
                      mm rxn match '[C:1][OH]>>[C:1]Br' '[CH3:1][CH2:2]O.Br>>[CH3:1][CH2:2]Br.O'\n   \
                      mm rxn run '[C:1][OH]>>[C:1]Br' 'OCC(C)O'\n   \
                      mm rxn predict 'NCC(C)N' 'CC(=O)O' --reagent 'CCN=C=NCCCN(C)C'\n   \
                      mm rxn route 'CC(=O)NCC' --stock stock.smi --transform '[C:1](=[O:2])[OH].[N:3]>>[C:1](=[O:2])[N:3]'"
    )]
    Rxn(rxn::RxnArgs),
    /// Find a SMARTS pattern in a SMILES string and list the matches
    #[command(
        name = "match",
        long_about = "Read a SMARTS pattern and a SMILES string, and list each place in the molecule where the pattern occurs. Each line gives the atom of the molecule that each atom of the pattern matches, in the order of the atoms of the pattern.\n\nThe pattern follows Daylight SMARTS, with recursive patterns $(...) and RDKit's ^ for hybridisation. The aromaticity of the molecule comes from Hückel's rule, so a molecule written with alternating single and double bonds matches an aromatic pattern. As in RDKit, a set of atoms is listed once, however many ways the pattern maps onto it; --all lists every map. The chirality and double bond geometry of the pattern are tested only with --stereo.\n\nAtoms are shown as their element and their position in the order of the atoms in the SMILES, from 1.\n\n   \
                      mm match '[OX2H][CX4]' 'OCC(O)CO glycerol'\n   \
                      mm match 'c1ccccc1' 'c1ccc2ccccc2c1'"
    )]
    Match(find::MatchArgs),
    /// Print the fingerprint of a SMILES string: Morgan, atom pairs, MACCS
    #[command(
        long_about = "Read a SMILES string and print its fingerprint: the bits that are set, one number for each bit, from 0. The kinds are those of RDKit's rdFingerprintGenerator and MACCS keys, and the bits are equal to those of RDKit with the same options: morgan (ECFP), feature-morgan (FCFP), atom-pairs, torsions, maccs and paths (the RDKit path fingerprint). An option that is not given has the default of RDKit, so morgan has radius 3 and 2048 bits.\n\n\
                      The aromaticity comes from Hückel's rule, so a few molecules, such as azulene, have bits that differ from RDKit's. With --chirality, a stereocentre has the R or S label of the CIP rules.\n\n\
                      With --hex, the bits are printed as the hex text of the FPS format (RDKit's BitVectToFPSText). With --counts, each code is printed with the number of environments that have it, not folded to the size. With --explain, each bit is printed with the atoms of the environments that set it. Atoms are shown as their element and their position in the order of the atoms in the SMILES, from 1.\n\n   \
                      mm fingerprint 'CCO' morgan --hex\n   \
                      mm fingerprint 'c1ccccc1O' morgan --radius 2 --explain\n   \
                      mm fingerprint 'CC(=O)Oc1ccccc1C(=O)O' maccs"
    )]
    Fingerprint(fingerprint::FingerprintArgs),
    /// Find the molecules of a file that are most similar to a query
    #[command(
        long_about = "Read a query SMILES string and a file of molecules (.smi, .sdf or .mol), and print the molecules of the file that are most similar to the query, the most similar first. Each line gives the similarity, the record number of the molecule in the file, from 1, and its title or SMILES.\n\n\
                      The similarity compares the fingerprints of --kind (morgan by default, with the options of mm fingerprint) with --measure: Tanimoto (the default), Dice or Tversky. With --above, every molecule with at least that similarity is printed, in place of the best 10.\n\n   \
                      mm similar 'CC(=O)Oc1ccccc1C(=O)O' drugs.smi\n   \
                      mm similar 'c1ccccc1O' drugs.sdf --kind atom-pairs --above 0.5"
    )]
    Similar(similar::SimilarArgs),
    /// Cluster the molecules of a file, or pick diverse molecules
    #[command(
        long_about = "Read a file of molecules (.smi, .sdf or .mol) and print the clusters of Butina's algorithm, as RDKit's Butina.ClusterData. The distance between two molecules is 1 minus the similarity of their fingerprints (--kind and --measure, as in mm similar). The molecule with the most neighbours within --distance is the centroid of the first cluster, and its neighbours join it. The next cluster starts at the molecule with the most neighbours that remains, and so on. The centroid is the first molecule of each cluster.\n\n\
                      With --pick n, the command picks n diverse molecules in place of the clusters, as RDKit's MaxMinPicker: each next pick is the molecule that is furthest from the molecules already picked. --first gives the record number of the first pick (1 by default).\n\n   \
                      mm cluster drugs.smi --distance 0.6\n   \
                      mm cluster drugs.sdf --pick 20"
    )]
    Cluster(similar::ClusterArgs),
    /// Draw a SMILES string, as an SVG image or in the terminal
    #[command(
        long_about = "Read a SMILES string and draw the molecule as a skeletal formula: in SVG, or in text for a terminal, with the bonds as braille dots. The command calculates 2D coordinates for the drawing: rings are regular polygons and chains are zigzags. Double bonds are cis or trans as the SMILES specifies, and each tetrahedral centre with a specified chirality has a wedged or hashed bond. In text, a wedged bond is a line that becomes thicker, and a hashed bond is a dotted line.\n\n   \
                      mm draw 'Cn1cnc2c1c(=O)n(C)c(=O)n2C'\n   \
                      mm draw 'Cn1cnc2c1c(=O)n(C)c(=O)n2C' -o caffeine.svg"
    )]
    Draw(draw::DrawArgs),
    /// Describe and draw a molecule in three dimensions, from a file of its coordinates
    #[command(
        long_about = "Read a molecule with 3D coordinates and report its 3D properties: its size along each axis, its solvent-accessible surface area, its steric clashes, its energy by the Universal Force Field, and its partial charges with their dipole moment.\n\n\
                      The file is a component of the PDB's Chemical Component Dictionary (.cif), a Molfile (.mol), an SDF file (.sdf) or an XYZ file (.xyz). Atoms have the names that the component gives them. Otherwise, an atom name is its element and its number in the file, from 1: O1. The bonds of an XYZ file are guessed from the distances between its atoms, with the total charge that --charge gives.\n\nWith --hartree-fock, the command also calculates the energy, orbitals, charges and dipole moment by the Hartree–Fock method in the STO-3G basis set. This quantum-mechanical method uses only the nuclei and the electrons, and no parameters fitted to molecules. The calculation takes a negligible time for water, about 0.3 seconds for alanine, 2 seconds for phenylalanine and 13 seconds for a nucleotide. --basis selects a larger basis set, which gives a more accurate result and takes more time. --multiplicity sets the spin multiplicity: 2 for a radical, 3 for a triplet such as O2. The default is the lowest. Every multiplicity other than a singlet uses the unrestricted Hartree–Fock method, which also gives ⟨S²⟩ and the spin population of the atoms. --mp2 adds the correlation energy of second-order Møller–Plesset perturbation theory, with the core electrons frozen or, with --mp2 all, with all electrons. --ccsd adds the correlation energy of the coupled-cluster method with single and double excitations, and --ccsd-t adds the perturbative triples correction to it. The two options take frozen or all, as --mp2 does. --density writes the electron density of the calculation to a cube file. Molecule viewers read this format and draw the density as a surface.\n\nWith -o, draw the molecule as balls and sticks in SVG, rotated so that the view shows its largest projection.\n\nThe file of a component is at https://files.rcsb.org/ligands/download/ATP.cif, with its id in place of ATP.\n\n   \
                      mm shape ALA.cif\n   \
                      mm shape caffeine.sdf\n   \
                      mm shape ATP.cif -o atp.svg --colour charge\n   \
                      mm shape HOH.cif --hartree-fock --basis '6-31g*' --density water.cube"
    )]
    Shape(shape::ShapeArgs),
    /// Convert molecules between SMILES, Molfile, SDF and XYZ files
    #[command(
        long_about = "Read molecules from a file and write them to another file. The format of each file comes from its extension: .smi (one SMILES on each line, with an optional title), .mol (a V2000 Molfile), .sdf (Molfiles with data fields), .xyz (elements and 3D positions), and .cif (components of the PDB's Chemical Component Dictionary, read only). A SMILES string can be given in place of the input file.\n\n\
                      A molecule with no coordinates goes to .mol or .sdf in 2D, with the layout of mm draw. With --3d, or for .xyz, the command adds every hydrogen as an atom to a molecule with no 3D coordinates, and minimises its 3D positions with the Universal Force Field. The output keeps the stereochemistry: as wedges in 2D, and in the positions in 3D.\n\n\
                      An XYZ file has no bonds. The command guesses them from the distances between the atoms, with the bond orders and charges that fit the total charge. --charge gives the total charge (0 if not given).\n\n   \
                      mm convert 'N[C@@H](C)C(=O)O alanine' -o alanine.mol\n   \
                      mm convert molecules.smi -o molecules.sdf --3d\n   \
                      mm convert acetate.xyz --charge -1 -o acetate.sdf"
    )]
    Convert(convert::ConvertArgs),
    /// Move the atoms of a molecule to a minimum of its energy, by UFF or Hartree–Fock
    #[command(
        long_about = "Read a molecule, move its atoms to a local minimum of the energy, and print the energy and the largest force on an atom before and after. With -o, write the molecule with the minimised positions to a file (.mol, .sdf or .xyz).\n\n\
                      The input is a file with 3D coordinates (.mol, .sdf, .xyz, or .cif for a component of the PDB's Chemical Component Dictionary), or a SMILES string or a .smi file. A molecule with no 3D coordinates starts from the 3D positions that mm convert --3d makes. The result has every hydrogen as an atom.\n\n\
                      The energy is that of the Universal Force Field. With --hartree-fock, it is the Hartree–Fock energy, a quantum-mechanical method that uses only the nuclei and the electrons, with the options of mm shape: --basis, --multiplicity, --unrestricted, --mp2, --ccsd and --ccsd-t. The forces of Hartree–Fock come from the analytic gradient of the energy. With --mp2, --ccsd or --ccsd-t, they are finite differences of the energy, which take much more time. Each step is one calculation of the energy and the forces. A minimisation of ethanol in the STO-3G basis set takes about 3 seconds, and one of benzene about 10 seconds.\n\n\
                      The minimisation stops when the force on every atom is at or below --force (0.05 kcal/mol/Å if not given), or after --steps steps (500 if not given). If it stops at the step limit, the command prints a note, writes the positions that it reached, and fails. The result is the local minimum nearest to the start. It is not necessarily the conformer with the lowest energy.\n\n   \
                      mm minimise 'CCO' --hartree-fock -o ethanol.xyz\n   \
                      mm minimise caffeine.sdf -o relaxed.sdf\n   \
                      mm minimise HOH.cif --hartree-fock --basis '6-31g*'"
    )]
    Minimise(minimise::MinimiseArgs),
    /// Convert a SMILES string to its standard form or to a parent
    #[command(
        long_about = "Read a SMILES string and print the canonical SMILES of its standard form. Sources write one compound in different ways: a salt with a bond to the metal or with charges, a nitro group with or without charges, an acid or its anion. The standard form is the same for all of them.\n\nThe operations follow the rdMolStandardize module of RDKit, with its rules: remove the bonds between metals and non-metals, convert each functional group to one form, and move the hydrogens so that the strongest acids are ionised first.\n\nWith --parent, a parent is printed. The fragment parent is the largest component, without counter-ions and solvents. The charge parent is the fragment parent with its charges removed where a hydrogen can remove them. The tautomer parent is the canonical tautomer. The super parent is the charge parent with no isotopes and no stereo, as its canonical tautomer. Use it to find the same compound in different sources.\n\nWith --steps, the molecule is printed after each operation.\n\n   \
                      mm standardise 'CC(=O)O[Na]'\n   \
                      mm standardise --parent super --steps '[Na+].[O-]c1ccccn1'"
    )]
    Standardise(standardise::StandardiseArgs),
    /// Give the protonation state of a molecule in water at a given pH
    #[command(
        long_about = "Read a SMILES string and print the canonical SMILES of the main protonation state of the molecule in water at a given pH (7.4 if --ph is not given): carboxylic acids lose a hydrogen and amines gain one where the pH makes them charged.\n\n\
                      The command finds the acid and base sites of the neutral form of the molecule from a table of ionisable groups, each with a typical pKa from standard tables. It then charges the sites one at a time, the site furthest past its pKa first. Each charge shifts the pKa of the sites of the same kind near it, so the second nitrogen of piperazine stays neutral at pH 7.4. The pKa of a group is not calculated for the molecule, so a value can differ from the measured pKa by a unit or more. The result does not depend on the charges of the input: acetic acid and acetate give the same result.\n\n\
                      With --sites, each site is listed: the atom, acid or base, the pKa with the shifts from the other charges, the charge of the site in the result, the fraction of the site that is charged at the pH, and the group. A fraction near 0.5 shows a site with both states in similar amounts.\n\n   \
                      mm protonate 'NCCCC[C@H](N)C(=O)O lysine'\n   \
                      mm protonate --ph 3 --sites 'C1CNCCN1'"
    )]
    Protonate(protonate::ProtonateArgs),
    /// List the tautomers of a SMILES string, with their scores
    #[command(
        long_about = "Read a SMILES string and list its tautomers: the molecules that differ from it in the position of a hydrogen and of the double bonds, as a ketone and its enol do. Each line gives the score of a tautomer and its canonical SMILES. The canonical tautomer, which has the highest score, is first.\n\nThe transforms and the score are those of RDKit. The score prefers aromatic rings and bonds such as C=O. It selects one tautomer in the same way for every input. It does not measure stability. The aromaticity comes from Hückel's rule, and a tie between two tautomers is decided by mini-mol's canonical SMILES, so the canonical tautomer of a few molecules is not that of RDKit.\n\nA centre or a double bond that takes part in a transform loses its stereo. The search stops at 1,000 tautomers and prints a note.\n\n   \
                      mm tautomers 'Oc1ccccn1'"
    )]
    Tautomers(standardise::TautomersArgs),
    /// Find the scaffold, the RECAP or BRICS fragments, or the R groups of molecules
    #[command(
        long_about = "Take molecules apart: the Murcko scaffold of a molecule, a core and its side chains, the RECAP and BRICS fragments, and the R groups of a series of molecules with one core. A wildcard atom * in the output is an attachment point: the place where a bond was cut. Each subcommand follows the function of RDKit with the same purpose.\n\n   \
                      mm fragment scaffold 'CC(=O)Nc1ccc(O)cc1'\n   \
                      mm fragment brics 'CCCOCc1cc(c2ncccc2)ccc1'\n   \
                      mm fragment rgroups --core '[1*]c1ccnc([2*])c1' 'Cc1ccnc(O)c1' 'CCc1ccncc1'"
    )]
    Fragment(fragment::FragmentArgs),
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
        Command::Rxn(args) => rxn::run(args),
        Command::Match(args) => find::run(args),
        Command::Fingerprint(args) => fingerprint::run(args),
        Command::Similar(args) => similar::run_similar(args),
        Command::Cluster(args) => similar::run_cluster(args),
        Command::Draw(args) => draw::run(args),
        Command::Shape(args) => shape::run(args),
        Command::Convert(args) => convert::run(args),
        Command::Minimise(args) => minimise::run(args),
        Command::Standardise(args) => standardise::run(args),
        Command::Tautomers(args) => standardise::run_tautomers(args),
        Command::Protonate(args) => protonate::run(args),
        Command::Fragment(args) => fragment::run(args),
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
