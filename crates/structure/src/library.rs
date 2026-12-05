//! The components a structure's residues are made from.

use std::collections::HashMap;

use mm_parse::ccd::{self, Component};

/// Components by id: what a file's `ALA` and `HOH` are, atom by atom and
/// bond by bond.
///
/// A structure file gives each atom a name and a place and says nothing
/// of its bonds, so reading one takes the components its residues name.
/// They come from the PDB's Chemical Component Dictionary: the whole of
/// it, or only the ones the file uses.
///
/// ```
/// use mm_structure::Library;
///
/// let water = "data_HOH\n_chem_comp.id HOH\nloop_\n_chem_comp_atom.atom_id\n\
///     _chem_comp_atom.type_symbol\n_chem_comp_atom.charge\nO O 0\nH1 H 0\nH2 H 0\n\
///     loop_\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n\
///     _chem_comp_bond.value_order\nO H1 SING\nO H2 SING\n";
/// let library = Library::parse(water).unwrap();
/// assert_eq!(library.len(), 1);
/// assert_eq!(library.get("HOH").unwrap().molecule().len(), 3);
/// assert!(library.get("ALA").is_none());
/// ```
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Library {
    components: HashMap<String, Component>,
}

impl Library {
    /// A library of nothing.
    pub fn new() -> Library {
        Library::default()
    }

    /// Every component of `input`, a file of the CCD: `components.cif`,
    /// one component's own file, or several of those one after another.
    ///
    /// One component that cannot be read fails the lot. To keep the
    /// rest, read them one at a time with [`mm_parse::ccd::components`]
    /// and [`insert`](Self::insert) each that reads.
    pub fn parse(input: &str) -> Result<Library, ccd::Error> {
        ccd::components(input).collect()
    }

    /// Adds `component` under its id, in place of any already there.
    pub fn insert(&mut self, component: Component) {
        self.components.insert(component.id().to_owned(), component);
    }

    /// The component with this id, exactly as written: `"ALA"`.
    pub fn get(&self, id: &str) -> Option<&Component> {
        self.components.get(id)
    }

    /// How many components there are.
    pub fn len(&self) -> usize {
        self.components.len()
    }

    pub fn is_empty(&self) -> bool {
        self.components.is_empty()
    }
}

impl FromIterator<Component> for Library {
    fn from_iter<I: IntoIterator<Item = Component>>(components: I) -> Library {
        let mut library = Library::new();
        library.extend(components);
        library
    }
}

impl Extend<Component> for Library {
    fn extend<I: IntoIterator<Item = Component>>(&mut self, components: I) {
        for component in components {
            self.insert(component);
        }
    }
}
