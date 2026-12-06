//! Writing molecules as SMILES: what is written, and that reading it back
//! gives the same molecule.

use mm_core::{
    AromaticOrder, AtomId, BondOrder, Element, Geometry, Hydrogens, Molecule, MoleculeBuilder,
    Neighbour, Winding,
};
use mm_parse::ccd;
use mm_parse::smiles::{self, write};

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

type AtomFacts = (u8, i8, Option<u16>, Option<u8>, usize, u8);

/// What a molecule is, in terms that do not depend on the order of its
/// atoms: its formula, bonds, rings and stereo.
#[derive(Debug, PartialEq)]
struct Signature {
    formula: String,
    /// Each atom's element, charge, isotope, hydrogens, neighbours and bond
    /// sum.
    atoms: Vec<AtomFacts>,
    aromatic_bonds: usize,
    rings: Vec<(usize, bool)>,
    /// Each centre's element and handedness, its neighbours taken by
    /// element, then how many atoms each is bonded to, then hydrogens.
    centres: Vec<(u8, Winding)>,
    /// For each stated double bond, each pair of neighbours across it: their
    /// elements, and whether they are cis or trans.
    geometries: Vec<(u8, u8, Geometry)>,
}

fn signature(mol: &Molecule) -> Signature {
    let element = |id: AtomId| mol.atom(id).element.atomic_number();
    let mut atoms: Vec<_> = mol
        .atoms()
        .map(|a| {
            (
                a.element.atomic_number(),
                a.charge,
                a.isotope,
                a.hydrogens,
                a.degree(),
                a.bond_sum(),
            )
        })
        .collect();
    atoms.sort();
    let mut rings: Vec<_> = mol
        .rings()
        .iter()
        .map(|r| (r.len(), r.is_stated_aromatic()))
        .collect();
    rings.sort();
    let mut centres: Vec<_> = mol
        .stereocentres()
        .iter()
        .map(|centre| {
            let key = |n: &Neighbour| match *n {
                Neighbour::Atom(id) => (element(id), mol.atom(id).degree(), mol.atom(id).hydrogens),
                Neighbour::Hydrogen => (1, 0, None),
                Neighbour::LonePair => (0, 0, None),
            };
            let mut order = centre.neighbours();
            order.sort_by_key(key);
            assert!(
                order.windows(2).all(|pair| key(&pair[0]) != key(&pair[1])),
                "neighbours not told apart"
            );
            (element(centre.centre()), centre.winding_of(order).unwrap())
        })
        .collect();
    centres.sort_by_key(|&(e, w)| (e, w == Winding::Clockwise));
    let mut geometries = Vec::new();
    for bond in mol.bonds().filter(|b| b.stereo().is_some()) {
        let (a, b) = bond.atoms();
        for x in mol.atom(a).neighbours().filter(|x| x.id() != b) {
            for y in mol.atom(b).neighbours().filter(|y| y.id() != a) {
                let geometry = bond.geometry(x.id(), y.id()).unwrap();
                let (x, y) = (element(x.id()), element(y.id()));
                geometries.push((x.min(y), x.max(y), geometry));
            }
        }
    }
    geometries.sort_by_key(|&(a, b, g)| (a, b, g == Geometry::Cis));
    Signature {
        formula: mol.formula().to_string(),
        atoms,
        aromatic_bonds: mol.bonds().filter(|b| b.is_aromatic()).count(),
        rings,
        centres,
        geometries,
    }
}

/// The same molecule with its atoms in another order: atom `i` becomes
/// atom `order(i)`.
fn renumbered(mol: &Molecule, order: impl Fn(usize) -> usize) -> Molecule {
    let n = mol.len();
    let old: Vec<_> = mol.atoms().collect();
    let mut from = vec![0; n];
    for i in 0..n {
        from[order(i)] = i;
    }
    let mut b = MoleculeBuilder::new();
    let new: Vec<AtomId> = from.iter().map(|&i| b.add_atom(*old[i])).collect();
    let id = |old: AtomId| new[order(old.index())];
    for bond in mol.bonds() {
        let (x, y) = bond.atoms();
        if bond.is_aromatic() {
            let order = bond.order().try_into().expect("single or double");
            b.add_aromatic_bond(id(x), id(y), order).unwrap();
        } else {
            b.add_bond(id(x), id(y), bond.order()).unwrap();
        }
    }
    for centre in mol.stereocentres() {
        let neighbours = centre.neighbours().map(|n| match n {
            Neighbour::Atom(a) => Neighbour::Atom(id(a)),
            other => other,
        });
        b.set_tetrahedral(id(centre.centre()), neighbours, centre.winding())
            .unwrap();
    }
    for bond in mol.bonds() {
        if let Some(stereo) = bond.stereo() {
            let (x, y) = bond.atoms();
            let (beside_x, beside_y) = stereo.references();
            b.set_bond_stereo(
                (id(x), id(beside_x)),
                (id(y), id(beside_y)),
                stereo.geometry(),
            )
            .unwrap();
        }
    }
    b.build(Hydrogens::AsStated).unwrap()
}

const MOLECULES: &[&str] = &[
    "O",
    "CCO",
    "CC(=O)O",
    "C#N",
    "CC(C)(C)C.O",
    "c1ccccc1",
    "c1ccncc1",
    "c1cc[nH]c1",
    "c1ccoc1",
    "c1cc[se]c1",
    "c1ccc2ccccc2c1",
    "c1ccc2cccc2cc1",
    "c1ccccc1-c1ccccc1",
    "CC(=O)Oc1ccccc1C(=O)O",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "O=c1cccc[nH]1",
    "c1cc[n+]([O-])cc1",
    "[cH-]1cccc1",
    "C1CC2CCC1C2",
    "C12C3C4C1C5C2C3C45",
    "C1CCCC%10CCCCC1%10",
    "C1CCCCC=1",
    "[NH4+]",
    "[Na+].[Cl-]",
    "[2H]O[2H]",
    "[13CH4]",
    "[CH3][C]",
    "C[N+](C)(C)C",
    "[Fe+2]",
    "[OH-]",
    "CS(=O)(=O)C",
    "N[C@@H](C)C(=O)O",
    "N[C@H](C)C(=O)O",
    "[C@H](N)(C)C(=O)O",
    "N[C@](Br)(O)C",
    "C[C@H]1CCCCO1",
    "O1CCCC[C@@H]1C",
    "C[S@](=O)CC",
    "O=[S@@](C)CC",
    "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O",
    "C[C@H](O)[C@@H](N)C(=O)O",
    "F/C=C/F",
    "F/C=C\\F",
    "C(\\F)=C/F",
    "F/C=C/1.Br1",
    "Cl/C(Br)=C/F",
    "F/C=C(Br)/Cl",
    "F/C=C/C=C/Cl",
    "F/C=C\\C=C/Cl",
    "F/C=C/C=C\\C=C/Cl",
    "c1ccccc1/C=C/c1ccccc1",
    "c1ccccc1/C=C\\c1ccccc1",
    "C/C=C1/CCCCO1",
    "C/C=C/[C@@H](O)Cl",
    "C/C=C\\[C@H](O)Cl",
    "CC(C)=C/C=C/C(C)=N/O",
    // Ligands bound to metals.
    "N[Cu]",
    "CN(C)(C)[Cu]",
    "C1=CC=N([Cu])C=C1",
    "CP(C)(C)[Pd]",
    "CS(C)[Fe]",
    "CS(=O)(C)[Ru]",
    "C[Mg]Br",
];

#[test]
fn what_is_written_reads_back_as_the_same_molecule() {
    for input in MOLECULES {
        let mol = read(input);
        let written = write(&mol);
        let back = read(&written);
        assert_eq!(signature(&back), signature(&mol), "{input} as {written}");
        assert!(back.is_same_molecule(&mol), "{input} as {written}");
        assert_eq!(write(&back), written, "{input}: written again");
    }
}

#[test]
fn atoms_in_another_order_are_the_same_molecule() {
    for input in MOLECULES {
        let mol = read(input);
        let n = mol.len();
        let orders: [&dyn Fn(usize) -> usize; 3] =
            [&|i| n - 1 - i, &|i| (i + n / 2) % n, &|i| (i * 7 + 3) % n];
        for (which, order) in orders.into_iter().enumerate() {
            // The third order is a permutation only if 7 does not divide the
            // number of atoms.
            if which == 2 && n.is_multiple_of(7) {
                continue;
            }
            let other = renumbered(&mol, order);
            assert!(other.is_same_molecule(&mol), "{input}, order {which}");
            let written = write(&other);
            let back = read(&written);
            assert_eq!(
                signature(&back),
                signature(&mol),
                "{input}, order {which}, as {written}"
            );
            assert!(
                back.is_same_molecule(&mol),
                "{input}, order {which}, as {written}"
            );
            assert_eq!(write(&back), written, "{input}: written again");
        }
    }
}

#[test]
fn written_as_read_when_the_walk_is_the_same() {
    for input in [
        "CCO",
        "CC(=O)O",
        "c1ccccc1",
        "c1cc[nH]c1",
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        "c1ccccc1-c1ccccc1",
        "[Na+].[Cl-]",
        "[2H]O[2H]",
        "[13CH4]",
        "[Fe+2]",
        "N[C@@H](C)C(=O)O",
        "C[S@](=O)CC",
        "F/C=C/F",
        "F/C=C\\F",
        "Cl/C(Br)=C/F",
        "c1ccccc1/C=C/c1ccccc1",
        "C/C=C/[C@@H](O)Cl",
    ] {
        assert_eq!(write(&read(input)), *input);
    }
    for (input, written) in [
        ("", ""),
        // The writer closes a ring where the walk reaches it again.
        ("C1CCCCC=1", "C=1CCCCC1"),
        ("F/C=C/1.Br1", "F/C=C/Br"),
        // The writer makes the first mark of a set `/`.
        ("F\\C=C\\F", "F/C=C/F"),
        ("[CH4]", "C"),
        ("[C@H](N)(C)C(=O)O", "[C@H](N)(C)C(=O)O"),
        ("OC(=O)[C@@H](N)C", "OC(=O)[C@@H](N)C"),
        // The writer uses a digit again after its ring is closed.
        ("C12C3C4C1C5C2C3C45", "C12C3C4C1C1C2C3C41"),
        // The writer omits marks that do not set a stereo configuration.
        ("F/C=CF", "FC=CF"),
        ("N[C@H2]C", "NCC"),
        // An atom bound to a metal can have no hydrogens where OpenSMILES
        // would add one. The writer puts it in brackets so all readers agree.
        ("CN(C)(C)[Cu]", "C[N](C)(C)[Cu]"),
        ("CP(C)(C)[Pd]", "C[P](C)(C)[Pd]"),
        ("C1=CC=N([Cu])C=C1", "C1=CC=[N]([Cu])C=C1"),
        ("N[Cu]", "N[Cu]"),
    ] {
        assert_eq!(write(&read(input)), written, "{input}");
    }
}

#[test]
fn aromatic_bonds_the_reader_would_not_take_are_written_as_held() {
    // Aromatic bonds that are not in a ring.
    let mut b = MoleculeBuilder::new();
    let c1 = b.add_atom(Element::Carbon);
    let c2 = b.add_atom(Element::Carbon);
    b.add_aromatic_bond(c1, c2, AromaticOrder::Double).unwrap();
    assert_eq!(write(&b.build(Hydrogens::AsStated).unwrap()), "C=C");

    // A ring that contains an element with no lowercase symbol.
    let mut b = MoleculeBuilder::new();
    let ring: Vec<_> = [Element::Silicon, Element::Carbon, Element::Carbon]
        .into_iter()
        .cycle()
        .take(6)
        .map(|e| b.add_atom(e))
        .collect();
    for i in 0..6 {
        let order = [AromaticOrder::Double, AromaticOrder::Single][i % 2];
        b.add_aromatic_bond(ring[i], ring[(i + 1) % 6], order)
            .unwrap();
    }
    let written = write(&b.build(Hydrogens::Infer).unwrap());
    assert_eq!(written, "[SiH]1=CC=[SiH]C=C1");
    assert_eq!(read(&written).formula().to_string(), "C4H6Si2");
}

#[test]
fn hydrogens_not_known_are_left_to_the_reader() {
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Element::Carbon);
    let o = b.add_atom(Element::Oxygen);
    let fe = b.add_atom(Element::Iron);
    b.add_bond(c, o, BondOrder::Single).unwrap();
    b.add_bond(o, fe, BondOrder::Single).unwrap();
    assert_eq!(write(&b.build(Hydrogens::AsStated).unwrap()), "CO[Fe]");
}

/// The CCD's molecules, with their hydrogens as atoms, read back with the
/// same formula and rings.
#[test]
fn ccd_components() {
    for (file, written) in [
        (include_str!("data/HOH.cif"), Some("O([H])[H]")),
        (include_str!("data/CL.cif"), Some("[Cl-]")),
        (include_str!("data/GLY.cif"), None),
        (include_str!("data/BNZ.cif"), None),
    ] {
        let component = ccd::parse(file).unwrap().remove(0);
        let mol = component.molecule();
        let out = write(mol);
        if let Some(written) = written {
            assert_eq!(out, written);
        }
        let back = read(&out);
        assert_eq!(back.formula(), mol.formula(), "{out}");
        assert_eq!(back.len(), mol.len(), "{out}");
        let rings = |m: &Molecule| {
            m.rings()
                .iter()
                .map(|r| (r.len(), r.is_stated_aromatic()))
                .collect::<Vec<_>>()
        };
        assert_eq!(rings(&back), rings(mol), "{out}");
    }
}

/// Well-known molecules, written the way the writer walks them, come back
/// as the very same molecule: every atom, bond, ring and stereo mark equal,
/// under the same ids.
#[test]
fn well_known_molecules_round_trip_identically() {
    for (name, input, formula) in [
        ("caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "C8H10N4O2"),
        ("aspirin", "CC(=O)Oc1ccccc1C(=O)O", "C9H8O4"),
        ("paracetamol", "CC(=O)Nc1ccc(O)cc1", "C8H9NO2"),
        ("nicotine", "CN1CCC[C@H]1c1cccnc1", "C10H14N2"),
        (
            "glucose",
            "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
            "C6H12O6",
        ),
        // The twenty amino acids.
        ("glycine", "NCC(=O)O", "C2H5NO2"),
        ("alanine", "N[C@@H](C)C(=O)O", "C3H7NO2"),
        ("valine", "N[C@@H](C(C)C)C(=O)O", "C5H11NO2"),
        ("leucine", "N[C@@H](CC(C)C)C(=O)O", "C6H13NO2"),
        ("isoleucine", "N[C@@H]([C@@H](C)CC)C(=O)O", "C6H13NO2"),
        ("proline", "N1CCC[C@H]1C(=O)O", "C5H9NO2"),
        ("phenylalanine", "N[C@@H](Cc1ccccc1)C(=O)O", "C9H11NO2"),
        ("tyrosine", "N[C@@H](Cc1ccc(O)cc1)C(=O)O", "C9H11NO3"),
        (
            "tryptophan",
            "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O",
            "C11H12N2O2",
        ),
        ("serine", "N[C@@H](CO)C(=O)O", "C3H7NO3"),
        ("threonine", "N[C@@H]([C@H](O)C)C(=O)O", "C4H9NO3"),
        ("cysteine", "N[C@@H](CS)C(=O)O", "C3H7NO2S"),
        ("methionine", "N[C@@H](CCSC)C(=O)O", "C5H11NO2S"),
        ("aspartic acid", "N[C@@H](CC(=O)O)C(=O)O", "C4H7NO4"),
        ("glutamic acid", "N[C@@H](CCC(=O)O)C(=O)O", "C5H9NO4"),
        ("asparagine", "N[C@@H](CC(=O)N)C(=O)O", "C4H8N2O3"),
        ("glutamine", "N[C@@H](CCC(=O)N)C(=O)O", "C5H10N2O3"),
        ("lysine", "N[C@@H](CCCCN)C(=O)O", "C6H14N2O2"),
        ("arginine", "N[C@@H](CCCNC(=N)N)C(=O)O", "C6H14N4O2"),
        ("histidine", "N[C@@H](Cc1c[nH]cn1)C(=O)O", "C6H9N3O2"),
    ] {
        let mol = read(input);
        assert_eq!(mol.formula().to_string(), formula, "{name}");
        let written = write(&mol);
        assert_eq!(written, input, "{name}");
        assert_eq!(read(&written), mol, "{name}");
    }
}
