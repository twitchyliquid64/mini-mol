//! Checks that apply to the layout of every molecule: each bond has unit
//! length, no two atoms are too close, and each specified cis or trans
//! geometry is drawn correctly.

use mm_core::{Geometry, Molecule};
use mm_layout::{Layout, Point, Size, layout};

/// Molecules with no bridged rings, which should lay out cleanly.
const PLAIN: &[&str] = &[
    "CCO",
    "CCCCCCCCCC",
    "c1ccccc1",
    "Cc1ccccc1",
    "c1ccc2ccccc2c1",
    "c1ccc2cc3ccccc3cc2c1",
    "c1ccc2c(c1)ccc1ccccc12",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "CC(=O)Oc1ccccc1C(=O)O",
    "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
    "c1ccc2[nH]ccc2c1",
    "C1CCC2(CC1)CCCC2",
    "CC12CCC3C(CCC4=CC(=O)CCC34C)C1CCC2O",
    "c1ccc(cc1)-c1ccccc1",
    "CC(C)(C)O",
    "CC1=C(C(CCC1)(C)C)/C=C/C(=C/C=C/C(=C/CO)/C)/C",
    "NCC(=O)N[C@@H](C)C(=O)N[C@@H](CO)C(=O)O",
    "C1CCCCCCCCC1",
    "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc12",
    "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
    "C1CC1",
    "C1CC2CCCC2C1",
    "CC#CC",
    "C=C=C",
    // Wildcard atoms: on a ring, in a ring, in a chain and alone.
    "[1*]c1ccc(cc1)C(=O)N[2*]",
    "*1CCc2ccccc12",
    "*N[C@@H](C)C(*)=O",
    "*/C=C/*",
    "*",
];

fn bond_lengths(mol: &Molecule, layout: &Layout) -> Vec<f64> {
    mol.bonds()
        .map(|b| {
            let (x, y) = b.atoms();
            layout.position(x).distance(layout.position(y))
        })
        .collect()
}

fn closest_pair(layout: &Layout) -> f64 {
    let points: Vec<Point> = layout.iter().map(|(_, p)| p).collect();
    let mut closest = f64::INFINITY;
    for (i, p) in points.iter().enumerate() {
        for q in &points[i + 1..] {
            closest = closest.min(p.distance(*q));
        }
    }
    closest
}

#[test]
fn every_bond_is_one_long() {
    for smiles in PLAIN {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let layout = layout(&mol);
        for length in bond_lengths(&mol, &layout) {
            assert!(
                (length - 1.0).abs() < 1e-6,
                "{smiles}: a bond {length} long"
            );
        }
    }
}

#[test]
fn no_two_atoms_are_close() {
    for smiles in PLAIN {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let layout = layout(&mol);
        let closest = closest_pair(&layout);
        assert!(closest > 0.7, "{smiles}: two atoms {closest} apart");
    }
}

#[test]
fn every_point_is_a_number() {
    for smiles in PLAIN.iter().chain(&[
        "C12C3C4C1C5C2C3C45",
        "C1C2CC3CC1CC(C2)C3",
        "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5",
        "[Na+].[Cl-]",
        "O",
    ]) {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let layout = layout(&mol);
        assert!(
            layout
                .iter()
                .all(|(_, p)| p.x.is_finite() && p.y.is_finite()),
            "{smiles}"
        );
    }
}

#[test]
fn rings_are_regular_polygons() {
    let mol = mm_parse::smiles::molecule("c1ccc2ccccc2c1").unwrap();
    let layout = layout(&mol);
    for ring in mol.rings() {
        let centre = ring
            .atoms()
            .iter()
            .fold(Point::default(), |s, &a| s + layout.position(a))
            * (1.0 / ring.len() as f64);
        for &atom in ring.atoms() {
            assert!((layout.position(atom).distance(centre) - 1.0).abs() < 1e-6);
        }
    }
}

#[test]
fn a_triple_bond_is_straight() {
    let mol = mm_parse::smiles::molecule("CC#CC").unwrap();
    let layout = layout(&mol);
    let p: Vec<Point> = layout.iter().map(|(_, p)| p).collect();
    assert!((p[0].distance(p[3]) - 3.0).abs() < 1e-6);
}

/// Returns the geometry that the layout shows for atoms `x` and `y`
/// across the double bond between `a` and `b`.
fn drawn(layout: &Layout, mol: &Molecule, x: usize, a: usize, b: usize, y: usize) -> Geometry {
    let id = |i: usize| mol.atoms().nth(i).unwrap().id();
    let bond = mol.bond_between(id(a), id(b)).unwrap();
    layout.shown_geometry(bond.id(), id(x), id(y))
}

#[test]
fn cis_and_trans_are_drawn_as_stated() {
    for (smiles, x, a, b, y, geometry) in [
        ("C/C=C/C", 0, 1, 2, 3, Geometry::Trans),
        (r"C/C=C\C", 0, 1, 2, 3, Geometry::Cis),
        (r"CCCC/C=C\CCCC", 3, 4, 5, 6, Geometry::Cis),
        ("CCCC/C=C/CCCC", 3, 4, 5, 6, Geometry::Trans),
        (r"OC(=O)/C=C\C(=O)O", 1, 3, 4, 5, Geometry::Cis),
        ("F/C(Cl)=C(/Br)I", 0, 1, 3, 4, Geometry::Trans),
    ] {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let layout = layout(&mol);
        assert_eq!(drawn(&layout, &mol, x, a, b, y), geometry, "{smiles}");
    }
}

#[test]
fn every_double_bond_of_retinol_is_drawn_as_stated() {
    let mol = mm_parse::smiles::molecule("CC1=C(C(CCC1)(C)C)/C=C/C(=C/C=C/C(=C/CO)/C)/C").unwrap();
    let layout = layout(&mol);
    let mut checked = 0;
    for (i, bond) in mol.bonds().enumerate() {
        if bond.stereo().is_none() {
            continue;
        }
        let (a, b) = bond.atoms();
        assert_eq!(bond.id().index(), i);
        for x in mol.atom(a).neighbours().filter(|n| n.id() != b) {
            for y in mol.atom(b).neighbours().filter(|n| n.id() != a) {
                let stated = bond.geometry(x.id(), y.id()).unwrap();
                let axis = layout.position(b) - layout.position(a);
                let side = |p: Point| axis.cross(p - layout.position(a));
                let same = side(layout.position(x.id())) * side(layout.position(y.id())) > 0.0;
                assert_eq!(same, stated == Geometry::Cis);
                checked += 1;
            }
        }
    }
    assert!(checked >= 4);
}

#[test]
fn parts_are_set_side_by_side() {
    let mol = mm_parse::smiles::molecule("CCO.c1ccccc1.[Na+]").unwrap();
    let layout = layout(&mol);
    let parts = [0..3, 3..9, 9..10];
    let span = |range: std::ops::Range<usize>| {
        let xs: Vec<f64> = layout
            .iter()
            .filter(|(atom, _)| range.contains(&atom.index()))
            .map(|(_, p)| p.x)
            .collect();
        (
            xs.iter().copied().fold(f64::INFINITY, f64::min),
            xs.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        )
    };
    let spans: Vec<_> = parts.into_iter().map(span).collect();
    assert!(
        spans[0].1 < spans[1].0 && spans[1].1 < spans[2].0,
        "{spans:?}"
    );
}

#[test]
fn a_chain_lies_along_the_page() {
    let mol = mm_parse::smiles::molecule("CCCCCCCC").unwrap();
    let layout = layout(&mol);
    let (low, high) = layout.bounds().unwrap();
    assert!(high.x - low.x > 5.0 * (high.y - low.y));
}

#[test]
fn bridged_systems_keep_their_atoms_apart() {
    // A flat drawing of a cage cannot give all bonds the same length. A
    // template keeps the lengths close: norbornane's back bridge is shorter
    // than its front bridge, as in perspective. The bonds between cubane's
    // front face and back face are also short. A layout made without a
    // template can have a wider range of lengths.
    for (smiles, lengths) in [
        ("C1CC2CCC1C2", 0.6..1.4),
        ("CC1(C)C2CCC1(C)C(=O)C2", 0.6..1.4),
        ("CN1C2CCC1CC(O)C2", 0.6..1.4),
        ("C1CC2CCC1CC2", 0.6..1.4),
        ("C1CN2CCC1CC2", 0.6..1.4),
        ("C1C2CC3CC1CC(C2)C3", 0.85..1.15),
        ("C12C3C4C1C5C2C3C45", 0.6..1.4),
        ("C1CC2CC1C2C", 0.4..1.8),
    ] {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let layout = layout(&mol);
        assert!(closest_pair(&layout) > 0.35, "{smiles}");
        for length in bond_lengths(&mol, &layout) {
            assert!(lengths.contains(&length), "{smiles}: a bond {length} long");
        }
    }
}

#[test]
fn bicyclooctane_is_drawn_without_crossings() {
    let mol = mm_parse::smiles::molecule("C1CC2CCC1CC2").unwrap();
    let layout = layout(&mol);
    let lines: Vec<_> = mol.bonds().map(|b| b.atoms()).collect();
    for (i, &(a, b)) in lines.iter().enumerate() {
        for &(c, d) in &lines[i + 1..] {
            if [c, d].contains(&a) || [c, d].contains(&b) {
                continue;
            }
            let (p, q) = (layout.position(a), layout.position(b));
            let (r, s) = (layout.position(c), layout.position(d));
            let side = |o: Point, t: Point, x: Point| (t - o).cross(x - o);
            let crossed =
                side(r, s, p) * side(r, s, q) < 0.0 && side(p, q, r) * side(p, q, s) < 0.0;
            assert!(!crossed);
        }
    }
}

#[test]
fn the_same_molecule_gets_the_same_layout() {
    let smiles = "CC12CCC3C(CCC4=CC(=O)CCC34C)C1CCC2O";
    assert_eq!(
        layout(&mm_parse::smiles::molecule(smiles).unwrap()),
        layout(&mm_parse::smiles::molecule(smiles).unwrap())
    );
}

#[test]
fn a_wildcard_is_placed_as_a_carbon_is() {
    let points = |smiles: &str| -> Vec<Point> {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        layout(&mol).iter().map(|(_, point)| point).collect()
    };
    assert_eq!(points("*c1ccc(cc1)C(=O)N*"), points("Cc1ccc(cc1)C(=O)NC"));
    assert_eq!(points("*1CCc2ccccc12"), points("C1CCc2ccccc12"));
}

#[test]
fn an_empty_molecule_has_an_empty_layout() {
    let empty = mm_core::MoleculeBuilder::new()
        .build(mm_core::Hydrogens::AsStated)
        .unwrap();
    let layout = layout(&empty);
    assert!(layout.is_empty());
    assert_eq!(layout.bounds(), None);
}

#[test]
fn cis_and_trans_are_kept_at_a_ring() {
    // Double bonds with one end on a ring. The layout places the ring as a
    // whole and turns it so that the stated geometry is kept.
    for smiles in [
        "O/N=C1/CCCCC1C",
        r"O/N=C1\CCCCC1C",
        "C/C=C1/CCCC(C)C1",
        r"C/C=C1\CCCC(C)C1",
        "CC1CCC/C1=C/c1ccccc1",
        r"CC1CCC/C1=C\c1ccccc1",
        "c1ccccc1/C=C/c1ccccc1",
        r"c1ccccc1/C=C\c1ccccc1",
        r"CC1=CC=CC=C1/C=C\C1=CC=CC(C)=C1",
    ] {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let layout = layout(&mol);
        for bond in mol.bonds().filter(|b| b.stereo().is_some()) {
            let (a, b) = bond.atoms();
            for x in mol.atom(a).neighbours().filter(|n| n.id() != b) {
                for y in mol.atom(b).neighbours().filter(|n| n.id() != a) {
                    let stated = bond.geometry(x.id(), y.id()).unwrap();
                    let axis = layout.position(b) - layout.position(a);
                    let side = |p: Point| axis.cross(p - layout.position(a));
                    let same = side(layout.position(x.id())) * side(layout.position(y.id())) > 0.0;
                    assert_eq!(same, stated == Geometry::Cis, "{smiles}");
                }
            }
        }
    }
}

#[test]
fn the_layout_has_one_point_per_atom_in_atom_order() {
    let mol = mm_parse::smiles::molecule("CC(=O)O").unwrap();
    let layout = layout(&mol);
    assert!(layout.fits(&mol));
    let ids: Vec<_> = layout.iter().map(|(atom, _)| atom).collect();
    let expected: Vec<_> = mol.atoms().map(|a| a.id()).collect();
    assert_eq!(ids, expected);
    for (atom, point) in layout.iter() {
        assert_eq!(layout.position(atom), point);
    }
}

#[test]
fn a_layout_can_come_from_elsewhere() {
    let mol = mm_parse::smiles::molecule("CCO").unwrap();
    // The coordinates can come from a file. Here, x is the atom index and
    // y is the atomic number.
    let layout = Layout::new(&mol, |atom| {
        Point::new(atom.id().index() as f64, f64::from(atom.atomic_number()))
    });
    let oxygen = mol.atoms().nth(2).unwrap().id();
    assert_eq!(layout.position(oxygen), Point::new(2.0, 8.0));
    assert!(!layout.fits(&mm_parse::smiles::molecule("CCCC").unwrap()));
}

#[test]
fn layout_coordinates_can_be_stored_apart_and_reattached() {
    let ethanol = mm_parse::smiles::molecule("CCO").unwrap();
    let drawn = layout(&ethanol);
    assert!(std::ptr::eq(drawn.molecule(), ethanol.as_molecule()));
    // The coordinates do not hold the molecule. You can store them anywhere.
    let coordinates = drawn.clone().into_coordinates();
    assert_eq!(&coordinates, drawn.coordinates());
    assert_eq!(coordinates.len(), 3);

    // For the same molecule or an equal one, they give the same layout.
    let again = coordinates.clone().for_molecule(&ethanol).unwrap();
    assert_eq!(again, drawn);
    let other = mm_parse::smiles::molecule("CCO").unwrap();
    assert_eq!(coordinates.clone().for_molecule(&other).unwrap(), drawn);

    // For a molecule that they do not fit, they return an error.
    let butane = mm_parse::smiles::molecule("CCCC").unwrap();
    let refused = coordinates.for_molecule(&butane).unwrap_err();
    assert_eq!(refused.coordinates, Size { atoms: 3, bonds: 2 });
    assert_eq!(refused.molecule, Size { atoms: 4, bonds: 3 });
    assert_eq!(
        refused.to_string(),
        "coordinates for 3 atoms and 2 bonds do not fit a molecule of 4 atoms and 3 bonds"
    );
}

/// Molecules with stated tetrahedral centres, of many kinds.
const STEREO: &[&str] = &[
    "N[C@@H](C)C(=O)O",
    "N[C@H](C)C(=O)O",
    "F[C@](Cl)(Br)I",
    "F[C@@](Cl)(Br)I",
    "C[S@](=O)c1ccccc1",
    "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
    "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
    "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O",
    "COC(=O)[C@H]1[C@@H](OC(=O)c2ccccc2)C[C@@H]2CC[C@H]1N2C",
    "C[C@H](O)[C@@H](C)O",
    "[H][C@@](C)(O)CC",
    "C1C[C@H]2CC[C@@H]1C2",
];

#[test]
fn every_stated_centre_is_shown() {
    for smiles in STEREO {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let layout = layout(&mol);
        for centre in mol.stereocentres() {
            assert_eq!(
                layout.shown_winding(centre),
                Some(centre.winding()),
                "{smiles}: centre {}",
                centre.centre()
            );
        }
    }
}

#[test]
fn a_wedge_is_narrow_at_its_centre_and_one_to_a_bond() {
    for smiles in STEREO {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let layout = layout(&mol);
        assert_eq!(layout.wedges().len(), mol.stereocentres().len(), "{smiles}");
        for (bond, wedge) in layout.wedges() {
            let (a, b) = mol.bond(bond).atoms();
            assert!(wedge.narrow == a || wedge.narrow == b);
            assert!(mol.atom(wedge.narrow).stereo().is_some());
            assert_eq!(layout.wedge(bond), Some(wedge));
        }
        let centres: Vec<_> = layout.wedges().map(|(_, w)| w.narrow).collect();
        let mut distinct = centres.clone();
        distinct.dedup();
        assert_eq!(
            centres.len(),
            distinct.len(),
            "{smiles}: a centre wedged twice"
        );
    }
}

#[test]
fn mirror_images_are_drawn_as_mirror_images() {
    // Each molecule is turned so that its stereocentre has a solid wedge.
    // Thus the two drawings are mirror images of each other.
    let l = mm_parse::smiles::molecule("N[C@@H](C)C(=O)O").unwrap();
    let d = mm_parse::smiles::molecule("N[C@H](C)C(=O)O").unwrap();
    let (layout_l, layout_d) = (layout(&l), layout(&d));
    let points = |layout: &Layout| layout.iter().map(|(_, p)| p).collect::<Vec<_>>();
    let (p, q) = (points(&layout_l), points(&layout_d));
    // A reflection keeps all distances and changes clockwise to
    // anticlockwise.
    for i in 0..p.len() {
        for j in 0..p.len() {
            assert!((p[i].distance(p[j]) - q[i].distance(q[j])).abs() < 1e-6);
        }
    }
    let turn = |r: &[Point]| (r[1] - r[0]).cross(r[2] - r[0]);
    assert!(turn(&p) * turn(&q) < 0.0);
    let style = |layout: &Layout| layout.wedges().next().unwrap().1.style;
    assert_eq!(style(&layout_l), mm_layout::WedgeStyle::Solid);
    assert_eq!(style(&layout_d), mm_layout::WedgeStyle::Solid);
}

#[test]
fn solid_wedges_outnumber_hashed_ones() {
    for smiles in STEREO {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let layout = layout(&mol);
        let solid = layout
            .wedges()
            .filter(|(_, w)| w.style == mm_layout::WedgeStyle::Solid)
            .count();
        assert!(2 * solid >= layout.wedges().len(), "{smiles}");
    }
}

#[test]
fn rings_come_first_reading_left_to_right() {
    // Cholesterol: the rings are on the left and the tail is on the right.
    let mol = mm_parse::smiles::molecule(
        "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
    )
    .unwrap();
    let layout = layout(&mol);
    let mean = |ring: bool| {
        let xs: Vec<f64> = layout
            .iter()
            .filter(|(a, _)| mol.atom(*a).is_in_ring() == ring)
            .map(|(_, p)| p.x)
            .collect();
        xs.iter().sum::<f64>() / xs.len() as f64
    };
    assert!(mean(true) < mean(false));
}

#[test]
fn steroid_angular_methyls_have_solid_wedges_and_point_up() {
    // Testosterone's two angular methyls are β. They have solid wedges and
    // point up.
    let mol =
        mm_parse::smiles::molecule("C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@]34C)[C@@H]1CC[C@@H]2O")
            .unwrap();
    let layout = layout(&mol);
    let mut methyls = 0;
    for (bond, wedge) in layout.wedges() {
        let wide = mol.bond(bond).other(wedge.narrow).unwrap();
        if mol.atom(wide).degree() == 1
            && mol.atom(wide).element().unwrap() == mm_core::Element::Carbon
        {
            assert_eq!(wedge.style, mm_layout::WedgeStyle::Solid);
            assert!(layout.position(wide).y > layout.position(wedge.narrow).y);
            methyls += 1;
        }
    }
    assert_eq!(methyls, 2);
}

#[test]
fn coordinates_from_elsewhere_get_wedges_too() {
    // F[C@](Cl)(Br)I with Cl, Br and I anticlockwise around the carbon and
    // the fluorine below it. The fluorine must come towards the viewer.
    let mol = mm_parse::smiles::molecule("F[C@](Cl)(Br)I").unwrap();
    let angles = [270.0f64, 0.0, 0.0, 90.0, 180.0];
    let layout = Layout::new(&mol, |atom| match atom.id().index() {
        1 => Point::default(),
        i => Point::unit(angles[i].to_radians()),
    });
    let centre = &mol.stereocentres()[0];
    assert_eq!(layout.shown_winding(centre), Some(centre.winding()));
    let (bond, wedge) = layout.wedges().next().unwrap();
    let fluorine = mol.atoms().next().unwrap().id();
    if mol.bond(bond).atoms().0 == fluorine || mol.bond(bond).atoms().1 == fluorine {
        assert_eq!(wedge.style, mm_layout::WedgeStyle::Solid);
    }
}

#[test]
fn a_centre_drawn_flat_gets_no_wedge() {
    // All neighbours are on one line, so no wedge can show the chirality.
    let mol = mm_parse::smiles::molecule("F[C@](Cl)(Br)I").unwrap();
    let layout = Layout::new(&mol, |atom| Point::new(atom.id().index() as f64, 0.0));
    assert_eq!(layout.wedges().len(), 0);
    assert_eq!(layout.shown_winding(&mol.stereocentres()[0]), None);
}

#[test]
fn crowded_molecules_are_untangled() {
    // Long, branched molecules whose chains overlapped in earlier versions.
    for smiles in [
        "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O",
        "NCCCC[C@H](N[C@@H](CCc1ccccc1)C(=O)O)C(=O)N1CCC[C@H]1C(=O)O",
    ] {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let quality = mm_layout::Quality::of(&layout(&mol));
        assert!(quality.is_clean(), "{smiles}: {quality}");
    }
}

#[test]
fn cages_are_drawn_without_crossings() {
    for smiles in [
        "C1CC2CCC1CC2",
        "C1CN2CCC1CC2",
        "C1CN2CCN1CC2",
        "C1CC2CCC1C2",
        "COc1ccc2nccc([C@@H](O)[C@@H]3C[C@@H]4CCN3C[C@@H]4C=C)c2c1",
        // Cages with substituents, which must go outside the cage.
        "CC1(C)C2CCC1(C)C(=O)C2",
        "CC1(C)[C@@H]2CC[C@@]1(C)[C@H](O)C2",
        "COC(=O)[C@H]1[C@@H](OC(=O)c2ccccc2)C[C@@H]2CC[C@H]1N2C",
        "CN1[C@@H]2CC[C@H]1C[C@@H](C2)OC(=O)C(CO)c1ccccc1",
    ] {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let quality = mm_layout::Quality::of(&layout(&mol));
        assert_eq!(quality.crossings, 0, "{smiles}: {quality}");
        assert_eq!(quality.atoms_on_bonds, 0, "{smiles}: {quality}");
    }
}

#[test]
fn cubane_is_drawn_as_a_cube() {
    // The drawing shows one square behind another. Two bonds of the back
    // face cross two bonds of the front face. The only other fault is the
    // short bonds between the faces. Substituents go outside the cube.
    for smiles in [
        "C12C3C4C1C5C2C3C45",
        "OC(=O)C12C3C4C1C5C2C3C45",
        "OC(=O)C12C3C4C1C5C4C3C25C(=O)O",
    ] {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let quality = mm_layout::Quality::of(&layout(&mol));
        let cube = mm_layout::Quality {
            crossings: 2,
            uneven_bonds: 4,
            ..mm_layout::Quality::default()
        };
        assert_eq!(quality, cube, "{smiles}: {quality}");
    }
}

#[test]
fn an_atom_is_not_hidden_between_two_bonds_in_a_line() {
    // Bicyclo[2.1.1]hexane can be drawn with a one-atom bridge as a straight
    // line. Then the bridge looks like a bond between the bridgeheads.
    // Adamantane's back bridges must bend enough to show their atoms.
    for smiles in ["C1CC2CC1C2", "C12CC(C1)C2", "C1C2CC3CC1CC(C2)C3", "CCCCCC"] {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let quality = mm_layout::Quality::of(&layout(&mol));
        assert_eq!(quality.hidden_atoms, 0, "{smiles}: {quality}");
    }
    // An alkyne's carbons have their bonds in a line, but they do not count
    // as hidden. A carbon in a chain drawn straight by hand counts as hidden.
    let butyne = mm_parse::smiles::molecule("CC#CC").unwrap();
    assert_eq!(mm_layout::Quality::of(&layout(&butyne)).hidden_atoms, 0);
    let propane = mm_parse::smiles::molecule("CCC").unwrap();
    let straight = Layout::new(&propane, |atom| Point::new(atom.id().index() as f64, 0.0));
    assert_eq!(mm_layout::Quality::of(&straight).hidden_atoms, 1);
}

#[test]
fn untangling_keeps_cis_and_trans() {
    // Crowded molecules with stated double bonds. The untangling step never
    // applies a move that draws a double bond with the wrong geometry.
    for smiles in [
        "CC/C(=C(\\c1ccccc1)/c1ccc(OCCN(C)C)cc1)/c1ccccc1",
        "CC2=C(\\C=C\\C(C)=C\\C=C\\C(C)=C\\C=C\\C=C(C)\\C=C\\C=C(C)\\C=C\\C1=C(C)CCCC1(C)C)C(C)(C)CCC2",
    ] {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let quality = mm_layout::Quality::of(&layout(&mol));
        assert_eq!(quality.wrong_geometry, 0, "{smiles}");
    }
}

#[test]
fn adamantane_is_drawn_as_in_textbooks() {
    // Each flat drawing of adamantane without a crossing hides atoms in the
    // middle of straight lines and looks like a cube. In the textbook drawing,
    // the two back bonds cross, and there is no other fault.
    for smiles in [
        "C1C2CC3CC1CC(C2)C3",
        "NC12CC3CC(CC(C3)C1)C2",
        "CC12CC3CC(C)(C1)CC(N)(C3)C2",
    ] {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let quality = mm_layout::Quality::of(&layout(&mol));
        assert_eq!(quality.crossings, 1, "{smiles}: {quality}");
        assert_eq!(quality.close_atoms, 0, "{smiles}: {quality}");
        assert_eq!(quality.atoms_on_bonds, 0, "{smiles}: {quality}");
        assert_eq!(quality.uneven_bonds, 0, "{smiles}: {quality}");
    }
}

#[test]
fn a_cage_double_bond_is_drawn_in_front() {
    // Norbornene's double bond is on the front bridge, at full length. It is
    // not on the back bridge, which is drawn short.
    for smiles in ["C1=CC2CC1CC2", "C1CC2C=CC1C2", "CC1(C)C2CC=C1C2"] {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let layout = layout(&mol);
        for bond in mol.bonds() {
            if bond.order() == mm_core::BondOrder::Double {
                let (a, b) = bond.atoms();
                let length = layout.position(a).distance(layout.position(b));
                assert!(length > 0.9, "{smiles}: the double bond is {length} long");
            }
        }
    }
}

#[test]
fn a_morphinan_crosses_only_once() {
    // The bridge to the nitrogen must cross one bond if the nitrogen's
    // substituent is outside. No flat drawing avoids this crossing.
    for smiles in [
        "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5",
        "COc1ccc2C[C@H]3N(C)CC[C@@]45[C@@H](Oc1c24)C(=O)CC[C@@]35O",
        "COc1ccc2c(c1)[C@@]13CCCC[C@@H]3[C@H](C2)N(C)CC1",
    ] {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let quality = mm_layout::Quality::of(&layout(&mol));
        assert_eq!(quality.crossings, 1, "{smiles}: {quality}");
        assert_eq!(quality.close_atoms, 0, "{smiles}: {quality}");
        assert_eq!(quality.atoms_on_bonds, 0, "{smiles}: {quality}");
        assert_eq!(quality.wrong_chirality, 0, "{smiles}: {quality}");
    }
}

#[test]
fn a_steroid_is_drawn_with_ring_a_bottom_left_and_ring_d_top_right() {
    // The textbook orientation: ring A at the bottom left, ring D at the top
    // right, and rings A and B side by side.
    let mol = mm_parse::smiles::molecule("C[C@]12CC[C@H]3[C@@H](CCc4cc(O)ccc34)[C@@H]1CC[C@@H]2O")
        .unwrap();
    let layout = layout(&mol);
    let middle = |ring: &mm_core::Ring| {
        ring.atoms()
            .iter()
            .fold(Point::default(), |s, &a| s + layout.position(a))
            * (1.0 / ring.len() as f64)
    };
    let aromatic = mol.rings().iter().find(|r| r.is_stated_aromatic()).unwrap();
    let five = mol.rings().iter().find(|r| r.len() == 5).unwrap();
    let (a, d) = (middle(aromatic), middle(five));
    assert!(d.x > a.x + 3.0 && d.y > a.y + 1.0, "A at {a:?}, D at {d:?}");
    let b = mol
        .rings()
        .iter()
        .filter(|r| r.len() == 6 && !r.is_stated_aromatic())
        .map(middle)
        .min_by(|p, q| p.distance(a).total_cmp(&q.distance(a)))
        .unwrap();
    assert!((b.y - a.y).abs() < 1e-6, "A at {a:?}, B at {b:?}");
}

#[test]
fn trans_double_bonds_in_rings_are_drawn_trans() {
    for smiles in [
        "C1CCCC/C=C/CCC1",
        r"C1CCCC/C=C\CCC1",
        "C1CCC/C=C/CC1",
        r"C1CC/C=C/CC/C=C\CC1",
        r"C/C1=C\CCCCCCC1",
        "O=C1CCCCC/C=C/CCCCC1",
        "C1CCCCCC/C=C/CCCCCC/C=C/C1",
    ] {
        let mol = mm_parse::smiles::molecule(smiles).unwrap();
        let quality = mm_layout::Quality::of(&layout(&mol));
        assert!(quality.is_clean(), "{smiles}: {quality}");
    }
}

#[test]
fn alignment_to_a_mirror_image_reflects_the_layout_and_keeps_the_configuration() {
    let mol = mm_parse::smiles::molecule("C[C@H](N)C(=O)O").unwrap();
    let drawn = layout(&mol);
    let mirrored: Vec<_> = drawn
        .iter()
        .map(|(id, p)| (id, Point::new(3.0 - p.x, p.y + 2.0)))
        .collect();
    let aligned = drawn.aligned_to(mirrored.iter().copied());
    for &(id, target) in &mirrored {
        assert!(aligned.position(id).distance(target) < 1e-9);
    }
    let centre = &mol.stereocentres()[0];
    assert_eq!(aligned.shown_winding(centre), Some(centre.winding()));
}
