//! Names the compound class of a molecule from its functional groups:
//! [`compound_class`].

use mm_core::{Element, Molecule};

use crate::{FunctionalGroup, GroupKind};

/// Returns the compound class of a molecule from its functional groups,
/// for example "alcohol" or "ketone".
///
/// A molecule has a class if all its groups are of one kind and every atom
/// other than carbon and hydrogen is in a group. Alkene, alkyne and arene
/// groups do not count as a second kind. If the molecule has no other
/// group, they give the class.
///
/// `groups` must be the groups of `mol`, as
/// [`functional_groups`](crate::functional_groups) returns them.
///
/// Returns `None` if the molecule has more than one kind of group, has an
/// atom other than carbon and hydrogen that is in no known group, or has
/// no carbon.
///
/// ```
/// use mm_algo::{compound_class, functional_groups};
///
/// let class = |smiles| {
///     let mol = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
///     compound_class(&mol, &functional_groups(&mol).unwrap())
/// };
/// assert_eq!(class("OCC(O)CO"), Some("triol"));
/// assert_eq!(class("Cc1ccccc1"), Some("aromatic hydrocarbon"));
/// assert_eq!(class("NCCO"), None);
/// ```
pub fn compound_class(mol: &Molecule, groups: &[FunctionalGroup]) -> Option<&'static str> {
    let carbon_only = |kind| {
        matches!(
            kind,
            GroupKind::Alkene | GroupKind::Alkyne | GroupKind::Arene
        )
    };
    let in_group = |id| {
        let mut holding = groups.iter().filter(|group| group.atoms.contains(&id));
        holding.any(|group| !carbon_only(group.kind))
    };
    let known = mol.atoms().all(|atom| {
        matches!(atom.element(), Some(Element::Carbon | Element::Hydrogen)) || in_group(atom.id())
    });
    if !known || !mol.atoms().any(|atom| atom.is(Element::Carbon)) {
        return None;
    }
    let has = |kind| groups.iter().any(|group| group.kind == kind);
    let mut classes: Vec<&str> = groups
        .iter()
        .filter_map(|group| match group.kind {
            kind if carbon_only(kind) => None,
            GroupKind::Alcohol(_) => Some("alcohol"),
            GroupKind::Amine(_) => Some("amine"),
            kind => Some(kind.name()),
        })
        .collect();
    let count = classes.len();
    classes.sort();
    classes.dedup();
    Some(match (&classes[..], count) {
        (&[], _) if has(GroupKind::Arene) => "aromatic hydrocarbon",
        (&[], _) if has(GroupKind::Alkyne) => "alkyne",
        (&[], _) if has(GroupKind::Alkene) => "alkene",
        (&[], _) => "alkane",
        (&["alcohol"], 2) => "diol",
        (&["alcohol"], 3) => "triol",
        (&["alcohol"], 4..) => "polyol",
        (&["nitro group"], _) => "nitro compound",
        (&["organometallic"], _) => "organometallic compound",
        (&[class], _) => class,
        _ => return None,
    })
}
