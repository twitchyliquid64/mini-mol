//! The chemical components that the residues of a structure are
//! instances of.

use std::collections::HashMap;

use mm_parse::ccd::{self, Component};

/// A set of chemical components, indexed by id. A component defines the
/// atoms and bonds of a residue type such as `ALA` or `HOH`.
///
/// A structure file gives each atom a name and coordinates but no bonds.
/// So the reader needs the components that the residues name. They come
/// from the Chemical Component Dictionary (CCD) of the PDB: all of it, or
/// only the components that the file uses.
///
/// ```
/// use mm_bio::structure::Library;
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
    /// Creates an empty library.
    pub fn new() -> Library {
        Library::default()
    }

    /// Parses every component of `input`, a CCD file: `components.cif`,
    /// the file of one component, or several such files concatenated.
    ///
    /// # Errors
    ///
    /// Returns an error if any component cannot be parsed. No library is
    /// returned in that case. To keep the other components, parse them one
    /// at a time with [`mm_parse::ccd::components`] and
    /// [`insert`](Self::insert) each one that parses.
    pub fn parse(input: &str) -> Result<Library, ccd::Error> {
        ccd::components(input).collect()
    }

    /// Adds `component` under its id. It replaces any component with the
    /// same id.
    pub fn insert(&mut self, component: Component) {
        self.components.insert(component.id().to_owned(), component);
    }

    /// Returns the component with the id `id`, for example `"ALA"`. The
    /// match is exact.
    pub fn get(&self, id: &str) -> Option<&Component> {
        self.components.get(id)
    }

    /// Returns the number of components.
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
