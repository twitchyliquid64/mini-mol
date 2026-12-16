//! Structures read from files of the PDB, cut down to their atoms and
//! connections.

mod common;

use common::{fixture, library};
use mm_bio::structure::{Alternates, Gap, Residue, Structure};
use mm_core::{AtomId, Element};
use mm_parse::mmcif::{self, AtomSite, Connection, ConnectionKind, Partner, ResidueKey};
use mm_space::{CLASH_TOLERANCE, Disagreement, Point3, clashes};

fn read(name: &str) -> Structure {
    Structure::parse(&fixture(name), &library()).unwrap()
}

/// Returns the residue of chain `chain` with the sequence number
/// (`label_seq_id`) `number`.
fn residue<'s>(structure: &'s Structure, chain: &str, number: u32) -> &'s Residue {
    let chain = structure.chain_named(chain).unwrap();
    chain
        .residues()
        .iter()
        .map(|&id| structure.residue(id))
        .find(|residue| residue.number() == Some(number))
        .unwrap()
}

fn atom(structure: &Structure, chain: &str, number: u32, name: &str) -> AtomId {
    let residue = residue(structure, chain, number);
    structure
        .atom(residue.id(), name)
        .unwrap_or_else(|| panic!("no {name} in residue {number}"))
}

fn hydrogens(structure: &Structure, atom: AtomId) -> Option<u8> {
    structure.molecule().atom(atom).hydrogens
}

fn bonded(structure: &Structure, a: AtomId, b: AtomId) -> bool {
    structure.molecule().bond_between(a, b).is_some()
}

#[test]
fn crambin_is_one_complete_molecule() {
    let crambin = read("1CRN.cif");
    let molecule = crambin.molecule();
    assert_eq!(molecule.len(), 327);
    // The full formula of crambin, with hydrogens, although the file has no
    // hydrogens.
    assert_eq!(molecule.formula().to_string(), "C202H317N55O64S6");
    assert!(molecule.atoms().all(|atom| atom.hydrogens.is_some()));

    let [chain] = crambin.chains() else {
        panic!("one chain")
    };
    assert_eq!((chain.name(), chain.author_name()), ("A", Some("A")));
    assert_eq!(chain.residues().len(), 46);
    assert_eq!(crambin.residues().len(), 46);
    assert_eq!(crambin.models().frames().len(), 1);

    assert!(crambin.missing_atoms().is_empty());
    assert!(crambin.gaps().is_empty());
    assert!(crambin.unread().is_empty());
}

#[test]
fn sites_and_residues_index_each_other() {
    let crambin = read("1CRN.cif");
    let mut seen = 0;
    for residue in crambin.residues() {
        assert_eq!(crambin.residue(residue.id()), residue);
        assert!(
            crambin
                .chain(residue.chain())
                .residues()
                .contains(&residue.id())
        );
        for &atom in residue.atoms() {
            let site = crambin.site(atom);
            assert_eq!(site.residue(), residue.id());
            assert_eq!(crambin.atom(residue.id(), site.name()), Some(atom));
            seen += 1;
        }
    }
    assert_eq!(seen, crambin.molecule().len());

    let first = residue(&crambin, "A", 1);
    assert_eq!(first.component(), "THR");
    assert_eq!(first.author_number(), Some(1));
    assert_eq!(first.insertion(), None);
    let names: Vec<&str> = first
        .atoms()
        .iter()
        .map(|&atom| crambin.site(atom).name())
        .collect();
    assert_eq!(names, ["N", "CA", "C", "O", "CB", "OG1", "CG2"]);
    let nitrogen = crambin.site(first.atoms()[0]);
    assert_eq!(nitrogen.occupancy().get(), 1.0);
    assert_eq!(nitrogen.b_factor(), Some(13.79));
    assert_eq!(nitrogen.alternate(), None);
    assert_eq!(
        crambin.positions().position(first.atoms()[0]),
        Point3::new(17.047, 14.099, 3.625)
    );
}

#[test]
fn residues_of_a_protein_are_joined_by_peptide_bonds() {
    let crambin = read("1CRN.cif");
    for number in 1..46 {
        let carbon = atom(&crambin, "A", number, "C");
        let nitrogen = atom(&crambin, "A", number + 1, "N");
        assert!(bonded(&crambin, carbon, nitrogen), "after residue {number}");
        // The peptide bond replaces the OXT of the carbon and one hydrogen
        // of the nitrogen. A proline nitrogen has only one hydrogen, so in
        // the chain it has none.
        assert_eq!(hydrogens(&crambin, carbon), Some(0));
        let proline = residue(&crambin, "A", number + 1).component() == "PRO";
        assert_eq!(hydrogens(&crambin, nitrogen), Some(u8::from(!proline)));
    }
    // The end atoms have the hydrogens that their components give.
    assert_eq!(hydrogens(&crambin, atom(&crambin, "A", 1, "N")), Some(2));
    let last = atom(&crambin, "A", 46, "C");
    assert!(bonded(&crambin, last, atom(&crambin, "A", 46, "OXT")));
    assert_eq!(hydrogens(&crambin, atom(&crambin, "A", 46, "OXT")), Some(1));
}

#[test]
fn a_disulfide_bonds_two_sulfurs_and_removes_their_hydrogens() {
    let crambin = read("1CRN.cif");
    for (a, b) in [(3, 40), (4, 32), (16, 26)] {
        let [a, b] = [a, b].map(|number| atom(&crambin, "A", number, "SG"));
        assert!(bonded(&crambin, a, b));
        assert_eq!(hydrogens(&crambin, a), Some(0));
        assert_eq!(hydrogens(&crambin, b), Some(0));
    }
    // Each disulfide closes a ring through the backbone.
    let large = crambin
        .molecule()
        .rings()
        .iter()
        .filter(|ring| ring.atoms().len() > 6)
        .count();
    assert_eq!(large, 3);
}

#[test]
fn the_molecule_has_the_configurations_that_the_model_shows() {
    let crambin = read("1CRN.cif");
    // The stereocentres are the alpha carbons, except that of glycine, and
    // the beta carbons of threonine and isoleucine.
    let expected = crambin
        .residues()
        .iter()
        .map(|residue| match residue.component() {
            "GLY" => 0,
            "THR" | "ILE" => 2,
            _ => 1,
        })
        .sum::<usize>();
    assert_eq!(expected, 53);
    assert_eq!(crambin.molecule().stereocentres().len(), expected);
    // All centres agree with the components.
    assert!(crambin.departures().centres.is_empty());
    assert!(crambin.departures().bonds.is_empty());
    let conformer = crambin.conformer();
    assert!(clashes(conformer, CLASH_TOLERANCE).is_empty());
}

#[test]
fn a_mirrored_model_gives_the_mirror_image_and_lists_every_centre() {
    let text = fixture("1CRN.cif");
    let library = library();
    let mut file = mmcif::parse(&text).unwrap();
    let crambin = Structure::read(&file, &library, &Alternates::MostOccupied).unwrap();
    for site in &mut file.sites {
        site.position.x = -site.position.x;
    }
    let mirrored = Structure::read(&file, &library, &Alternates::MostOccupied).unwrap();

    let centres = &mirrored.departures().centres;
    assert_eq!(centres.len(), 53);
    assert!(
        centres
            .iter()
            .all(|&(_, how)| how == Disagreement::Opposite)
    );
    // The molecule is the mirror image, because the model is the mirror
    // image.
    for (was, is) in crambin
        .molecule()
        .stereocentres()
        .iter()
        .zip(mirrored.molecule().stereocentres())
    {
        assert_eq!(was.centre(), is.centre());
        assert_eq!(was.neighbours(), is.neighbours());
        assert_eq!(was.winding(), is.winding().reversed());
    }
    mirrored.conformer();
}

#[test]
fn a_skip_in_sequence_numbers_is_a_gap() {
    let text = fixture("1CRN.cif");
    let mut file = mmcif::parse(&text).unwrap();
    file.sites
        .retain(|site| !matches!(site.residue.sequence, Some(10..=12)));
    file.connections.clear();
    let broken = Structure::read(&file, &library(), &Alternates::MostOccupied).unwrap();

    let before = residue(&broken, "A", 9).id();
    let after = residue(&broken, "A", 13).id();
    assert_eq!(
        broken.gaps(),
        [Gap {
            after: before,
            before: after,
            residues: 3
        }]
    );
    let (carbon, nitrogen) = (atom(&broken, "A", 9, "C"), atom(&broken, "A", 13, "N"));
    assert!(!bonded(&broken, carbon, nitrogen));
    // The carbon's third neighbour is missing, and no bond replaces it.
    assert_eq!(hydrogens(&broken, carbon), None);
    let [missing] = broken.missing_atoms() else {
        panic!("one residue")
    };
    assert_eq!(
        (missing.residue, &missing.atoms[..]),
        (before, &["OXT".to_owned()][..])
    );
    // The nitrogen has the hydrogens of its component. It has no missing
    // atoms.
    assert_eq!(hydrogens(&broken, nitrogen), Some(2));
    // The reader reads no connections, so the sulfurs keep their hydrogens.
    assert_eq!(hydrogens(&broken, atom(&broken, "A", 3, "SG")), Some(1));
}

#[test]
fn strands_of_rna_are_joined_through_their_phosphates() {
    let duplex = read("157D.cif");
    let names: Vec<(&str, usize)> = duplex
        .chains()
        .iter()
        .map(|chain| (chain.name(), chain.residues().len()))
        .collect();
    assert_eq!(names, [("A", 12), ("B", 12), ("C", 53), ("D", 44)]);

    for strand in ["A", "B"] {
        for number in 1..12 {
            let oxygen = atom(&duplex, strand, number, "O3'");
            let phosphorus = atom(&duplex, strand, number + 1, "P");
            assert!(bonded(&duplex, oxygen, phosphorus));
            assert_eq!(hydrogens(&duplex, oxygen), Some(0));
            // OP3 is a leaving atom and is not in the strand. OP2 keeps the
            // hydrogen that the component gives it.
            assert_eq!(hydrogens(&duplex, phosphorus), Some(0));
        }
        // The strand starts at O5', with no phosphate modelled.
        let start = residue(&duplex, strand, 1);
        assert_eq!(duplex.atom(start.id(), "P"), None);
        assert_eq!(hydrogens(&duplex, atom(&duplex, strand, 1, "O5'")), None);
        // The strand ends in a hydroxyl.
        assert_eq!(
            hydrogens(&duplex, atom(&duplex, strand, 12, "O3'")),
            Some(1)
        );
    }
    let missing: Vec<_> = duplex
        .missing_atoms()
        .iter()
        .map(|missing| (missing.residue, missing.atoms.join(" ")))
        .collect();
    assert_eq!(
        missing,
        [
            (residue(&duplex, "A", 1).id(), "P OP1 OP2".to_owned()),
            (residue(&duplex, "B", 1).id(), "P OP1 OP2".to_owned()),
        ]
    );
    assert!(duplex.departures().centres.is_empty());
    assert_eq!(duplex.molecule().stereocentres().len(), 96);
}

#[test]
fn each_water_is_a_residue_of_one_oxygen_with_two_hydrogens() {
    let duplex = read("157D.cif");
    let waters = duplex.chain_named("C").unwrap();
    assert_eq!(waters.author_name(), Some("A"));
    for &id in waters.residues() {
        let water = duplex.residue(id);
        assert_eq!(water.component(), "HOH");
        assert_eq!(water.number(), None);
        let [oxygen] = water.atoms() else {
            panic!("one atom")
        };
        let oxygen = duplex.molecule().atom(*oxygen);
        assert_eq!(
            (oxygen.element(), oxygen.hydrogens),
            (Some(Element::Oxygen), Some(2))
        );
        assert_eq!(oxygen.degree(), 0);
    }
    // Only the author numbers distinguish the waters.
    let mut numbers: Vec<_> = waters
        .residues()
        .iter()
        .map(|&id| duplex.residue(id).author_number())
        .collect();
    numbers.sort();
    numbers.dedup();
    assert_eq!(numbers.len(), 53);
}

#[test]
fn the_most_occupied_alternate_location_is_read() {
    let crambin = read("3NIR.cif");
    // The file has 1026 rows and 752 atoms.
    assert_eq!(crambin.molecule().len(), 752);
    for residue in crambin.residues() {
        let mut names: Vec<&str> = residue
            .atoms()
            .iter()
            .map(|&atom| crambin.site(atom).name())
            .collect();
        names.sort();
        let all = names.len();
        names.dedup();
        assert_eq!(names.len(), all, "an atom twice in {residue:?}");
        // The whole residue uses one alternate.
        let mut alternates: Vec<&str> = residue
            .atoms()
            .iter()
            .filter_map(|&atom| crambin.site(atom).alternate())
            .collect();
        alternates.dedup();
        assert!(alternates.len() <= 1, "{residue:?}");
    }
    let first = crambin.site(atom(&crambin, "A", 1, "N"));
    assert_eq!(
        (first.alternate(), first.occupancy().get()),
        (Some("A"), 0.87)
    );
    // Tyrosine 29 has three positions. A has the highest occupancy.
    let tyrosine = crambin.site(atom(&crambin, "A", 29, "OH"));
    assert_eq!(tyrosine.alternate(), Some("A"));
    // Two positions in the crystal hold a mixture of two residues. At each
    // position, the reader uses the residue with the higher occupancy.
    assert_eq!(residue(&crambin, "A", 22).component(), "PRO");
    assert_eq!(residue(&crambin, "A", 25).component(), "LEU");
    assert!(crambin.departures().centres.is_empty());
}

#[test]
fn a_named_alternate_is_read_wherever_there_is_one() {
    let text = fixture("3NIR.cif");
    let file = mmcif::parse(&text).unwrap();
    let crambin = Structure::read(&file, &library(), &Alternates::Named("B".into())).unwrap();
    assert_eq!(crambin.molecule().len(), 749);
    let first = crambin.site(atom(&crambin, "A", 1, "N"));
    assert_eq!(
        (first.alternate(), first.occupancy().get()),
        (Some("B"), 0.25)
    );
    // Alternate B selects the other residue at each mixed position.
    assert_eq!(residue(&crambin, "A", 22).component(), "SER");
    assert_eq!(residue(&crambin, "A", 25).component(), "ILE");
    // For a residue with no B, the reader uses the default alternate.
    let alternates: Vec<&str> = crambin
        .sites()
        .values()
        .iter()
        .filter_map(|site| site.alternate())
        .collect();
    assert!(alternates.contains(&"A"));
    assert!(
        crambin
            .molecule()
            .atoms()
            .all(|atom| atom.hydrogens.is_some())
    );
    crambin.conformer();
}

#[test]
fn modelled_hydrogens_are_atoms_and_the_others_are_implicit() {
    let crambin = read("3NIR.cif");
    // This backbone nitrogen has its hydrogen modelled as an atom.
    let nitrogen = atom(&crambin, "A", 3, "N");
    let hydrogen = atom(&crambin, "A", 3, "H");
    assert!(bonded(&crambin, nitrogen, hydrogen));
    assert_eq!(hydrogens(&crambin, nitrogen), Some(0));
    // The first nitrogen is written as NH3+, with H1, H2 and H3. Its
    // component is the neutral amine, with H and H2.
    let unread: Vec<(usize, &str)> = crambin
        .unread()
        .iter()
        .map(|unread| (unread.residue.index(), unread.name.as_str()))
        .collect();
    assert_eq!(unread, [(0, "H1"), (0, "H3")]);
    let first = atom(&crambin, "A", 1, "N");
    assert!(bonded(&crambin, first, atom(&crambin, "A", 1, "H2")));
    assert_eq!(hydrogens(&crambin, first), Some(1));
    // Ethanol, a ligand, is a separate chain.
    let ethanol = crambin.chain_named("B").unwrap();
    let [id] = ethanol.residues() else {
        panic!("one residue")
    };
    assert_eq!(crambin.residue(*id).component(), "EOH");
    assert_eq!(crambin.residue(*id).number(), None);
}

#[test]
fn a_glycan_is_bonded_as_the_file_connects_it() {
    let glycan = read("6VXX_glycan.cif");
    let [protein, sugars] = glycan.chains() else {
        panic!("two chains")
    };
    assert_eq!((protein.name(), sugars.name()), ("A", "D"));
    let [first, second] = sugars.residues() else {
        panic!("two sugars")
    };
    let sugar = |id, name: &str| glycan.atom(id, name).unwrap();

    // The asparagine nitrogen bonds to the first sugar.
    let nitrogen = atom(&glycan, "A", 253, "ND2");
    assert!(bonded(&glycan, nitrogen, sugar(*first, "C1")));
    assert_eq!(hydrogens(&glycan, nitrogen), Some(1));
    // O4 of the first sugar bonds to the second sugar.
    assert!(bonded(&glycan, sugar(*first, "O4"), sugar(*second, "C1")));
    assert_eq!(hydrogens(&glycan, sugar(*first, "O4")), Some(0));
    assert_eq!(hydrogens(&glycan, sugar(*second, "O4")), Some(1));

    // The glycosidic bond replaces the O1 of each C1, and C1 is still a
    // stereocentre. The atom that replaces the oxygen sets the chirality.
    for id in [*first, *second] {
        assert_eq!(glycan.atom(id, "O1"), None);
        let carbon = glycan.molecule().atom(sugar(id, "C1"));
        assert_eq!(carbon.hydrogens, Some(1));
        assert_eq!(carbon.degree(), 3);
        assert!(carbon.stereo().is_some());
    }
    // The stereocentres are five in each sugar, the three alpha carbons,
    // and the beta carbons of the two isoleucines.
    assert_eq!(glycan.molecule().stereocentres().len(), 15);
    assert!(glycan.departures().centres.is_empty());

    // The chain fragment ends after its third residue.
    let [missing] = glycan.missing_atoms() else {
        panic!("one residue")
    };
    assert_eq!(missing.residue, residue(&glycan, "A", 254).id());
    assert_eq!(missing.atoms, ["OXT"]);
}

#[test]
fn a_hydrogen_bond_of_the_file_is_not_a_bond() {
    let text = fixture("157D.cif");
    let file = mmcif::parse(&text).unwrap();
    let duplex = Structure::read(&file, &library(), &Alternates::MostOccupied).unwrap();
    let pairs: Vec<[AtomId; 2]> = file
        .connections
        .iter()
        .filter(|connection| connection.kind == ConnectionKind::HydrogenBond)
        .map(|connection| {
            connection.partners.map(|partner| {
                let number = partner.residue.sequence.unwrap();
                atom(&duplex, partner.residue.chain, number, partner.atom)
            })
        })
        .collect();
    assert_eq!(pairs.len(), 30);
    for [a, b] in pairs {
        assert!(!bonded(&duplex, a, b));
    }
    // The atoms of a base pair keep the hydrogens of their components:
    // N4 of cytosine has two, and N1 of guanine has one.
    assert_eq!(hydrogens(&duplex, atom(&duplex, "A", 1, "N4")), Some(2));
    assert_eq!(hydrogens(&duplex, atom(&duplex, "B", 12, "N1")), Some(1));
}

#[test]
fn a_metal_coordination_of_the_file_is_not_a_bond() {
    let text = fixture("1CRN.cif");
    let mut file = mmcif::parse(&text).unwrap();
    let sulfur = *file
        .sites
        .iter()
        .find(|site| site.residue.sequence == Some(3) && site.atom == "SG")
        .unwrap();
    // Add a zinc ion 2.3 Å from the sulfur of cysteine 3, and a `metalc`
    // row that connects the two atoms.
    let zinc = AtomSite {
        residue: ResidueKey {
            chain: "B",
            sequence: None,
            author_sequence: Some(101),
            insertion: None,
        },
        component: "ZN",
        atom: "ZN",
        alternate: None,
        element: Some("ZN"),
        position: Point3::new(
            sulfur.position.x + 2.3,
            sulfur.position.y,
            sulfur.position.z,
        ),
        entity: Some("2"),
        hetero: true,
        ..sulfur
    };
    file.sites.push(zinc);
    fn partner<'a>(site: &AtomSite<'a>) -> Partner<'a> {
        Partner {
            residue: site.residue,
            component: site.component,
            atom: site.atom,
            alternate: None,
            symmetry: Some("1_555"),
        }
    }
    file.connections.push(Connection {
        kind: ConnectionKind::Metal,
        partners: [partner(&sulfur), partner(&zinc)],
        order: None,
    });
    let structure = Structure::read(&file, &library(), &Alternates::MostOccupied).unwrap();

    let zinc = structure.chain_named("B").unwrap().residues()[0];
    let zinc = structure
        .molecule()
        .atom(structure.atom(zinc, "ZN").unwrap());
    assert_eq!(
        (zinc.element(), zinc.charge, zinc.degree()),
        (Some(Element::Zinc), 2, 0)
    );
    // The sulfur has only its bonds to CB and to the sulfur of cysteine 40.
    let sulfur = atom(&structure, "A", 3, "SG");
    assert_eq!(structure.molecule().atom(sulfur).degree(), 2);
    assert_eq!(hydrogens(&structure, sulfur), Some(0));
}

#[test]
fn each_chain_has_the_entity_of_its_molecule() {
    let duplex = read("157D.cif");
    let entities: Vec<(&str, Option<&str>)> = duplex
        .chains()
        .iter()
        .map(|chain| (chain.name(), chain.entity()))
        .collect();
    // The two strands are copies of one entity. The waters are copies of a
    // second entity.
    assert_eq!(
        entities,
        [
            ("A", Some("1")),
            ("B", Some("1")),
            ("C", Some("2")),
            ("D", Some("2"))
        ]
    );
}
