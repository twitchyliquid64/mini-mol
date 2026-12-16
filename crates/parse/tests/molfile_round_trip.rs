//! The Molfile writers: a molecule written and read again is the same
//! molecule, for the SMILES of `data/molfile_rdkit.sdf` and for the CCD
//! fixtures.

use mm_core::{Hydrogens, Matching, Molecule, MoleculeBuilder, StereoMatching};
use mm_parse::molfile::{self, Header, MAX_COUNT, TooLarge};
use mm_parse::{ccd, smiles};
use mm_space::Conformer;

const SDF: &str = include_str!("data/molfile_rdkit.sdf");

const CCD: &[&str] = &[
    include_str!("data/A.cif"),
    include_str!("data/ALA.cif"),
    include_str!("data/ARG.cif"),
    include_str!("data/ASN.cif"),
    include_str!("data/ASP.cif"),
    include_str!("data/BNZ.cif"),
    include_str!("data/C.cif"),
    include_str!("data/CL.cif"),
    include_str!("data/CYS.cif"),
    include_str!("data/DT.cif"),
    include_str!("data/G.cif"),
    include_str!("data/GLN.cif"),
    include_str!("data/GLU.cif"),
    include_str!("data/GLY.cif"),
    include_str!("data/HIS.cif"),
    include_str!("data/HOH.cif"),
    include_str!("data/ILE.cif"),
    include_str!("data/LEU.cif"),
    include_str!("data/LYS.cif"),
    include_str!("data/MET.cif"),
    include_str!("data/PHE.cif"),
    include_str!("data/PRO.cif"),
    include_str!("data/SER.cif"),
    include_str!("data/THR.cif"),
    include_str!("data/TRP.cif"),
    include_str!("data/TYR.cif"),
    include_str!("data/U.cif"),
    include_str!("data/VAL.cif"),
];

/// The source SMILES of the records of the RDKit file, each once.
fn corpus() -> Vec<&'static str> {
    let mut smiles: Vec<&str> = SDF
        .split("> <smiles>\n")
        .skip(1)
        .map(|rest| rest.lines().next().unwrap())
        .collect();
    smiles.dedup();
    smiles
}

fn read(text: &str) -> Molecule {
    molfile::parse(text)
        .unwrap_or_else(|e| panic!("{e}\n{text}"))
        .into_molecule()
}

/// Returns `molecule` with only the stereo that gives stereoisomers. A
/// reader keeps only that stereo.
fn effective(molecule: &Molecule) -> Molecule {
    let kept = molecule.as_checked().unwrap().effective_stereo();
    // An append to an empty builder keeps the id of every atom.
    let mut builder = MoleculeBuilder::new();
    builder.append(&strip(molecule), |atom| Some(*atom));
    for centre in molecule.stereocentres() {
        if kept.centres().contains(&centre.centre()) {
            builder
                .set_tetrahedral(centre.centre(), centre.neighbours(), centre.winding())
                .unwrap();
        }
    }
    for &id in kept.bonds() {
        let bond = molecule.bond(id);
        let stereo = bond.stereo().unwrap();
        let ((a, b), (x, y)) = (bond.atoms(), stereo.references());
        builder
            .set_bond_stereo((a, x), (b, y), stereo.geometry())
            .unwrap();
    }
    builder.build(Hydrogens::AsStated).unwrap()
}

/// Returns `molecule` with no stereo.
fn strip(molecule: &Molecule) -> Molecule {
    let mut builder = MoleculeBuilder::new();
    for atom in molecule.atoms() {
        builder.add_atom(*atom);
    }
    for bond in molecule.bonds() {
        let (a, b) = bond.atoms();
        builder.add_bond(a, b, bond.order()).unwrap();
    }
    builder.build(Hydrogens::AsStated).unwrap()
}

fn same(a: &Molecule, b: &Molecule, stereo: StereoMatching) -> bool {
    a.is_same_molecule_with(b, Matching { stereo })
}

#[test]
fn smiles_written_flat_and_read_again() {
    for input in corpus() {
        let molecule = smiles::parse(input).unwrap().into_molecule();
        let layout = mm_layout::layout(&molecule);
        let text = molfile::write_flat(&layout, Header::default()).unwrap();
        let back = read(&text);
        assert!(
            same(&back, &effective(&molecule), StereoMatching::Exact),
            "{input}\n{text}\nread as {}",
            smiles::write(&back)
        );
    }
}

#[test]
fn smiles_written_in_space_and_read_again() {
    for input in corpus() {
        let molecule = smiles::parse(input).unwrap().into_molecule();
        let Ok(positions) = mm_layout::layout(&molecule).to_3d_guess() else {
            continue;
        };
        let conformer = Conformer::new(&molecule, &positions).unwrap();
        let text = molfile::write_space(conformer, Header::default()).unwrap();
        let back = read(&text);
        assert!(
            same(&back, &effective(&molecule), StereoMatching::Exact),
            "{input}\n{text}"
        );
    }
}

#[test]
fn smiles_written_without_coordinates_and_read_again() {
    for input in corpus() {
        let molecule = smiles::parse(input).unwrap().into_molecule();
        let text = molfile::write(&molecule, Header::default()).unwrap();
        let back = read(&text);
        assert!(back.stereocentres().is_empty());
        assert!(
            same(&back, &molecule, StereoMatching::Ignored),
            "{input}\n{text}"
        );
    }
}

#[test]
fn ccd_components_written_and_read_again() {
    for text in CCD {
        for component in ccd::parse(text).unwrap() {
            let Ok(conformer) = component.conformer(ccd::CoordinateSet::Ideal) else {
                continue;
            };
            let header = Header {
                title: component.id(),
                comment: "",
            };
            let written = molfile::write_space(conformer, header).unwrap();
            let back = molfile::parse(&written).unwrap();
            assert_eq!(back.title(), component.id());
            assert!(
                same(back.molecule(), component.molecule(), StereoMatching::Exact),
                "{}\n{written}",
                component.id()
            );
        }
    }
}

#[test]
fn rdkit_records_written_and_read_again() {
    for record in SDF.split("$$$$\n").filter(|text| !text.trim().is_empty()) {
        let first = molfile::parse(record).unwrap();
        let written = first.write().unwrap();
        let second = molfile::parse(&written).unwrap();
        assert!(
            same(second.molecule(), first.molecule(), StereoMatching::Exact),
            "{record}\n{written}"
        );
        assert_eq!(second.title(), first.title());
        assert_eq!(
            std::mem::discriminant(second.coordinates()),
            std::mem::discriminant(first.coordinates())
        );
    }
}

#[test]
fn charges_isotopes_and_hydrogens_survive() {
    for input in [
        "[NH4+].[Cl-]",
        "[13CH3][2H]",
        "[CH3]",
        "[CH2]",
        "[Fe+3]",
        "C[N+](C)(C)[O-]",
        "[O-][n+]1ccccc1",
        "[SiH4]",
        "[H][H]",
        "[2H+]",
        "N(=O)(=O)C",
        "[C-]#[O+]",
    ] {
        let molecule = smiles::parse(input).unwrap().into_molecule();
        let text = molfile::write(&molecule, Header::default()).unwrap();
        assert!(
            same(&read(&text), &molecule, StereoMatching::Exact),
            "{input}\n{text}"
        );
    }
}

#[test]
fn more_than_999_atoms_is_too_large() {
    let chain = "C".repeat(MAX_COUNT + 1);
    let molecule = smiles::parse(&chain).unwrap().into_molecule();
    assert_eq!(
        molfile::write(&molecule, Header::default()),
        Err(TooLarge {
            atoms: 1000,
            bonds: 999
        })
    );
    let fits = smiles::parse(&"C".repeat(MAX_COUNT))
        .unwrap()
        .into_molecule();
    assert_eq!(
        read(&molfile::write(&fits, Header::default()).unwrap()).len(),
        999
    );
}

#[test]
fn only_the_first_lines_of_the_title_and_comment_are_written() {
    let molecule = smiles::parse("CCO").unwrap().into_molecule();
    let header = Header {
        title: "ethanol\nsecond line",
        comment: "made by a test\nsecond line",
    };
    let written = molfile::write(&molecule, header).unwrap();
    let read = molfile::parse(&written).unwrap();
    assert_eq!(read.title(), "ethanol");
    assert_eq!(read.comment(), "made by a test");
    assert!(read.molecule().is_same_molecule(&molecule));
}
