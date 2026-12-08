//! The connected components of a molecule: [`components`].

use mm_core::{AtomId, AtomMap, Molecule};

/// Returns the connected components of `mol`, each as a list of its atoms.
///
/// Two atoms are in the same component if a path of bonds joins them. The
/// atoms of a component are in ascending order. The components are in the
/// order of their first atoms. A salt such as `[Na+].[Cl-]` has two
/// components. An empty molecule has none.
///
/// [`fragment`](crate::fragment) makes a molecule from a component.
pub fn components(mol: &Molecule) -> Vec<Vec<AtomId>> {
    let mut seen = AtomMap::new(mol, false);
    mol.atoms()
        .filter_map(|start| {
            if std::mem::replace(&mut seen[start.id()], true) {
                return None;
            }
            // A depth-first search from `start`.
            let mut found = vec![start.id()];
            let mut stack = vec![start];
            while let Some(atom) = stack.pop() {
                for next in atom.neighbours() {
                    if !std::mem::replace(&mut seen[next.id()], true) {
                        found.push(next.id());
                        stack.push(next);
                    }
                }
            }
            found.sort_unstable();
            Some(found)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use mm_parse::smiles;

    fn sizes(input: &str) -> Vec<usize> {
        let mol = smiles::parse(input).unwrap().into_molecule();
        components(&mol).iter().map(Vec::len).collect()
    }

    #[test]
    fn a_connected_molecule_is_one_component() {
        assert_eq!(sizes("CC(=O)Oc1ccccc1C(=O)O"), [13]);
    }

    #[test]
    fn each_part_of_a_salt_is_a_component() {
        assert_eq!(sizes("[Na+].CC(=O)[O-].O"), [1, 4, 1]);
    }

    #[test]
    fn the_atoms_of_a_component_are_in_ascending_order() {
        // The ring closure joins the first atom to the last.
        let mol = smiles::parse("C1.O.CCC1").unwrap().into_molecule();
        let indices: Vec<Vec<usize>> = components(&mol)
            .iter()
            .map(|atoms| atoms.iter().map(|id| id.index()).collect())
            .collect();
        assert_eq!(indices, [vec![0, 2, 3, 4], vec![1]]);
    }

    #[test]
    fn an_empty_molecule_has_no_components() {
        let mol = mm_core::MoleculeBuilder::new()
            .build(mm_core::Hydrogens::AsStated)
            .unwrap();
        assert!(components(&mol).is_empty());
    }
}
