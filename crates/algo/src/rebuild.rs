//! Making a molecule over again with some of its atoms changed or left out.

use mm_core::{Atom, AtomId, AtomRef, Molecule, MoleculeBuilder, Neighbour};

/// Builds `mol` again from the atoms `atom` gives, as it gives them, in the
/// same order, with every bond between two atoms that are kept.
///
/// Stereo is kept where everything it is told by is kept. A centre that
/// lost its one hydrogen has a lone pair in its place, and the other way
/// round; one whose neighbours no longer fit is no longer stated.
pub(crate) fn rebuild(mol: &Molecule, atom: impl Fn(AtomRef<'_>) -> Option<Atom>) -> Molecule {
    let mut b = MoleculeBuilder::new();
    let new: Vec<Option<(AtomId, Atom)>> = mol
        .atoms()
        .map(|old| atom(old).map(|atom| (b.add_atom(atom), atom)))
        .collect();
    let id = |old: AtomId| new[old.index()].map(|(id, _)| id);

    for bond in mol.bonds() {
        let (x, y) = bond.atoms();
        let (Some(x), Some(y)) = (id(x), id(y)) else {
            continue;
        };
        let added = if bond.is_aromatic() {
            b.add_aromatic_bond(x, y, Some(bond.order()))
        } else {
            b.add_bond(x, y, bond.order())
        };
        added.expect("the bond was in the molecule, so its atoms are distinct and joined once");
    }

    for centre in mol.stereocentres() {
        let Some((at, atom)) = new[centre.centre().index()] else {
            continue;
        };
        let old = centre.neighbours();
        let has = |n: Neighbour| old.contains(&n);
        let swap = match atom.hydrogens {
            Some(0) if has(Neighbour::Hydrogen) && !has(Neighbour::LonePair) => {
                Some((Neighbour::Hydrogen, Neighbour::LonePair))
            }
            Some(1) if has(Neighbour::LonePair) && !has(Neighbour::Hydrogen) => {
                Some((Neighbour::LonePair, Neighbour::Hydrogen))
            }
            _ => None,
        };
        let mut kept = true;
        let neighbours = old.map(|n| match n {
            Neighbour::Atom(old) => match id(old) {
                Some(to) => Neighbour::Atom(to),
                None => {
                    kept = false;
                    n
                }
            },
            other => match swap {
                Some((from, to)) if other == from => to,
                _ => other,
            },
        });
        if kept {
            // Refused if the neighbours no longer fit the atom.
            let _ = b.set_tetrahedral(at, neighbours, centre.winding());
        }
    }

    for bond in mol.bonds() {
        let Some(stereo) = bond.stereo() else {
            continue;
        };
        let (x, y) = bond.atoms();
        let (beside_x, beside_y) = stereo.references();
        if let (Some(x), Some(y), Some(beside_x), Some(beside_y)) =
            (id(x), id(y), id(beside_x), id(beside_y))
        {
            let _ = b.set_bond_stereo((x, beside_x), (y, beside_y), stereo.geometry());
        }
    }

    b.build()
        .expect("every aromatic bond was given the order it had")
}
