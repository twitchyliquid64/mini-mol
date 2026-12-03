//! Naming a molecule by its functional groups: [`compound_class`].

use mm_core::{Element, Molecule};

use crate::{FunctionalGroup, GroupKind};

/// The class of compound a molecule's `groups` make it, where it has
/// groups of one kind only and no atom that is in none: an alcohol, a
/// ketone. Double bonds and aromatic rings do not count against that, and
/// with no other group they are the kind.
///
/// `groups` are `mol`'s, as [`functional_groups`](crate::functional_groups)
/// finds them. `None` for a molecule of more than one kind of group, one
/// with an atom in no group known, and one with no carbon.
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
        matches!(atom.element, Element::Carbon | Element::Hydrogen) || in_group(atom.id())
    });
    if !known || !mol.atoms().any(|atom| atom.element == Element::Carbon) {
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
        (&[class], _) => class,
        _ => return None,
    })
}
