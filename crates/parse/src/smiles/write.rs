//! Writes a [`Molecule`] as SMILES: see [`write`].

use std::fmt::Write as _;

use mm_core::{
    AromaticOrder, Atom, AtomId, AtomKind, AtomMap, BondId, BondOrder, BondRef, BuildError,
    CheckedMolecule, Element, Hydrogens, Molecule, MoleculeBuilder, Neighbour, Winding,
};

/// Writes the canonical SMILES of `molecule`.
///
/// Two molecules get the same string if and only if they are the same
/// molecule by [`Molecule::is_same_molecule`], with one limit: the string
/// does not hold the stereo that [`write()`] cannot write (see its docs).
/// Two molecules that differ only in such stereo get the same string.
///
/// The string is [`write()`] of [`CheckedMolecule::canonical_form`]. It is
/// canonical for mini-mol. It is not the canonical SMILES of other
/// toolkits, such as RDKit, and it can change between versions of
/// mini-mol.
///
/// # Examples
///
/// ```
/// use mm_parse::smiles;
///
/// let a = smiles::molecule("OCC")?;
/// let b = smiles::molecule("C(C)O")?;
/// assert_eq!(smiles::write_canonical(&a), smiles::write_canonical(&b));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn write_canonical(molecule: &CheckedMolecule) -> String {
    write(molecule.canonical_form().molecule())
}

/// Writes `molecule` as SMILES.
///
/// The string is one of the many that describe the molecule. It is not
/// canonical: it follows the atom ids of the molecule, so the same molecule
/// with its atoms in a different order gives a different string.
///
/// The writer does a depth-first traversal of each connected component. It
/// starts from the atom with the lowest id and always continues to the
/// unwritten neighbour with the lowest id. A bond back to an atom that is
/// already written becomes a ring-closure digit. Where the traversal
/// forks, every continuation except the last is written as a branch.
///
/// [`parse`](super::parse) reads the string back as the same molecule,
/// with these limits:
///
/// - **Atom ids** follow the order written, so the atoms can be renumbered.
///   A second write of the parsed molecule gives the same string.
/// - **Aromatic rings** are written in lowercase if the parser can read
///   them back. The parser then assigns the single and double bonds again,
///   and can choose the other Kekulé form of the ring. The parser cannot
///   read back an element with no lowercase form, an aromatic bond that is
///   not in a ring, or bonds to which its valence rule gives different
///   orders. Such
///   bonds are written as the single and double bonds that the molecule
///   stores, and the parsed bonds are not flagged aromatic.
/// - **Unknown hydrogen counts** ([`Atom::hydrogens`](mm_core::Atom::hydrogens)
///   is `None`) are left for the parser to infer, if the atom can be written
///   without brackets. A bracket atom must specify a count. The writer uses
///   the inferred count for a neutral atom and zero for a charged atom.
/// - **Stereo** is written with `@`, `@@`, `/` and `\`. A tetrahedral centre
///   that the parser would not read back is written without its mark: a
///   centre with both a hydrogen and a lone pair, or with a lone pair on an
///   element outside the nitrogen and sulfur groups. A double bond that has
///   no single bond to mark at one end is also written without marks.
///   SMILES marks the bonds adjacent to a double bond and not the double
///   bond itself. In a chain of alternating bonds, a double bond with no
///   stereo can therefore get a geometry from the marks of its neighbours.
/// - **More than 99 rings open at the same time** are numbered from
///   `%(100)`, which [`parse`](super::parse) does not accept.
pub fn write(molecule: &Molecule) -> String {
    write_graph(&Graph::new(molecule, None))
}

/// Writes `molecule` as SMILES, with an atom class for each atom that has
/// one in `classes`, as in `[CH3:1]`.
///
/// The string is that of [`write()`], with one difference: an atom with a
/// class is written in brackets, with its class after a colon. In a
/// reaction SMILES, the class of an atom is its atom map.
///
/// ```
/// use mm_core::AtomMap;
/// use mm_parse::smiles;
///
/// let ethanol = smiles::molecule("CCO")?;
/// let classes: AtomMap<Option<u32>> = [None, Some(1), Some(2)].into_iter().collect();
/// assert_eq!(smiles::write_with_classes(&ethanol, &classes), "C[CH2:1][OH:2]");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Panics
///
/// Panics if `classes` does not have one value for each atom of
/// `molecule`.
pub fn write_with_classes(molecule: &Molecule, classes: &AtomMap<Option<u32>>) -> String {
    assert_eq!(
        classes.len(),
        molecule.len(),
        "the classes are for a different molecule"
    );
    write_graph(&Graph::new(molecule, Some(classes)))
}

/// Writes the molecule of `graph` as SMILES.
fn write_graph(graph: &Graph<'_>) -> String {
    let aromatic = written_aromatic(graph);
    let walk = Walk::new(graph);
    let mut marks = Marks::new(graph, &aromatic, &walk);

    let mut out = String::new();
    let mut digits = Digits::default();
    // The ring-closure digit that opened each ring.
    let mut ring_digits = vec![0; walk.rings.len()];
    enum Step {
        Atom(usize),
        Open,
        Close,
    }
    for &root in &walk.roots {
        if !out.is_empty() {
            out.push('.');
        }
        let mut steps = vec![Step::Atom(root)];
        while let Some(step) = steps.pop() {
            let atom = match step {
                Step::Open => {
                    out.push('(');
                    continue;
                }
                Step::Close => {
                    out.push(')');
                    continue;
                }
                Step::Atom(atom) => atom,
            };
            if let Some(parent) = walk.parent[atom] {
                out.push_str(bond_symbol(graph, &aromatic, &mut marks, parent, atom));
            }
            write_atom(&mut out, graph, &aromatic, &walk, atom);
            for &ring in &walk.closes[atom] {
                digits.write(&mut out, ring_digits[ring]);
            }
            for &ring in &walk.opens[atom] {
                let (_, closer) = walk.rings[ring];
                out.push_str(bond_symbol(graph, &aromatic, &mut marks, atom, closer));
                ring_digits[ring] = digits.take();
                digits.write(&mut out, ring_digits[ring]);
            }
            for &ring in &walk.closes[atom] {
                digits.free(ring_digits[ring]);
            }
            let children = &walk.children[atom];
            for (i, &child) in children.iter().enumerate().rev() {
                if i + 1 < children.len() {
                    steps.push(Step::Close);
                    steps.push(Step::Atom(child));
                    steps.push(Step::Open);
                } else {
                    steps.push(Step::Atom(child));
                }
            }
        }
    }
    out
}

/// The molecule with its atoms and bonds as indices.
struct Graph<'m> {
    molecule: &'m Molecule,
    /// The class to write for each atom, if the caller gave classes.
    classes: Option<&'m AtomMap<Option<u32>>>,
    ids: Vec<AtomId>,
    /// For each atom, its neighbours and the bonds to them, in ascending
    /// order of neighbour index.
    neighbours: Vec<Vec<(usize, usize)>>,
}

impl<'m> Graph<'m> {
    fn new(molecule: &'m Molecule, classes: Option<&'m AtomMap<Option<u32>>>) -> Graph<'m> {
        let ids: Vec<AtomId> = molecule.atoms().map(|a| a.id()).collect();
        let mut neighbours = vec![Vec::new(); ids.len()];
        for (i, bond) in molecule.bonds().enumerate() {
            let (a, b) = bond.atoms();
            neighbours[a.index()].push((b.index(), i));
            neighbours[b.index()].push((a.index(), i));
        }
        for list in &mut neighbours {
            list.sort_unstable();
        }
        Graph {
            molecule,
            classes,
            ids,
            neighbours,
        }
    }

    /// Returns the class to write for atom `i`.
    fn class(&self, i: usize) -> Option<u32> {
        self.classes.and_then(|classes| classes[self.ids[i]])
    }

    fn atom(&self, i: usize) -> Atom {
        *self.molecule.atom(self.ids[i])
    }

    fn bond(&self, i: usize) -> BondRef<'m> {
        self.molecule
            .bonds()
            .nth(i)
            .expect("only asked of the molecule's bonds")
    }

    fn bond_between(&self, a: usize, b: usize) -> usize {
        let &(_, bond) = self.neighbours[a]
            .iter()
            .find(|&&(n, _)| n == b)
            .expect("only asked of bonded atoms");
        bond
    }

    fn bond_sum(&self, i: usize) -> u8 {
        self.molecule.atom(self.ids[i]).bond_sum()
    }

    /// Returns the hydrogen count to write for atom `i` in brackets.
    fn hydrogens(&self, i: usize) -> u8 {
        let atom = self.atom(i);
        atom.hydrogens.unwrap_or_else(|| {
            if atom.charge == 0 {
                inferred_hydrogens(&atom, self.bond_sum(i)).unwrap_or(0)
            } else {
                0
            }
        })
    }

    /// Returns `true` if atom `i` must be written in brackets. `lowercase`
    /// is `true` if the atom is written in lowercase. `aromatic_double` is
    /// `true` if one of its aromatic bonds is a double bond.
    fn in_brackets(&self, i: usize, lowercase: bool, aromatic_double: bool) -> bool {
        let atom = self.atom(i);
        let organic = if lowercase {
            matches!(
                atom.kind,
                AtomKind::Wildcard
                    | AtomKind::Element(
                        Element::Boron
                            | Element::Carbon
                            | Element::Nitrogen
                            | Element::Oxygen
                            | Element::Phosphorus
                            | Element::Sulfur
                    )
            )
        } else {
            matches!(
                atom.kind,
                AtomKind::Wildcard
                    | AtomKind::Element(
                        Element::Boron
                            | Element::Carbon
                            | Element::Nitrogen
                            | Element::Oxygen
                            | Element::Phosphorus
                            | Element::Sulfur
                            | Element::Fluorine
                            | Element::Chlorine
                            | Element::Bromine
                            | Element::Iodine
                    )
            )
        };
        let inferred = inferred_hydrogens(&atom, self.bond_sum(i));
        let hydrogens_inferred = atom.hydrogens.is_none() || atom.hydrogens == inferred;
        // A lowercase atom without brackets gets a double bond in its ring
        // before a hydrogen. So pyrrole's nitrogen must be `[nH]`.
        let double_agrees = !lowercase || aromatic_double || self.hydrogens(i) == 0;
        let plain = organic
            && atom.charge == 0
            && atom.isotope.is_none()
            && self.class(i).is_none()
            && self.molecule.atom(self.ids[i]).stereo().is_none()
            && hydrogens_inferred
            && double_agrees;
        !plain
    }
}

/// Returns the implicit hydrogen count that a reader infers for a neutral
/// atom without brackets, or `None` if it infers no count. A wildcard
/// without brackets has no hydrogens.
fn inferred_hydrogens(atom: &Atom, bond_sum: u8) -> Option<u8> {
    atom.element()
        .map_or(Some(0), |element| element.implicit_hydrogens(bond_sum))
}

/// The bonds that are written as aromatic, between lowercase atoms.
struct Aromatic {
    bonds: Vec<bool>,
    /// For each atom, `true` if it is written in lowercase.
    atoms: Vec<bool>,
    /// For each atom, `true` if one of its aromatic bonds is double.
    doubles: Vec<bool>,
}

impl Aromatic {
    fn of(graph: &Graph<'_>, bonds: Vec<bool>) -> Aromatic {
        let mut atoms = vec![false; graph.ids.len()];
        let mut doubles = vec![false; graph.ids.len()];
        for (i, _) in bonds.iter().enumerate().filter(|&(_, &written)| written) {
            let bond = graph.bond(i);
            for end in [bond.atoms().0.index(), bond.atoms().1.index()] {
                atoms[end] = true;
                doubles[end] |= bond.order() == BondOrder::Double;
            }
        }
        Aromatic {
            bonds,
            atoms,
            doubles,
        }
    }

    fn in_brackets(&self, graph: &Graph<'_>, i: usize) -> bool {
        graph.in_brackets(i, self.atoms[i], self.doubles[i])
    }
}

/// Selects the bonds to write as aromatic. A connected group of bonds that
/// the molecule flags aromatic is selected if the parser would read the
/// group back with the same bond-order sum at every atom.
fn written_aromatic(graph: &Graph<'_>) -> Aromatic {
    let molecule = graph.molecule;
    let bonds: Vec<_> = molecule.bonds().collect();

    // Number the groups of aromatic bonds that share atoms.
    let mut group_of_atom: Vec<Option<usize>> = vec![None; graph.ids.len()];
    let mut groups = 0;
    for start in 0..graph.ids.len() {
        let flagged = |&&(_, bond): &&(usize, usize)| bonds[bond].is_stated_aromatic();
        if group_of_atom[start].is_some() || !graph.neighbours[start].iter().any(|n| flagged(&n)) {
            continue;
        }
        group_of_atom[start] = Some(groups);
        let mut stack = vec![start];
        while let Some(atom) = stack.pop() {
            for &(next, _) in graph.neighbours[atom].iter().filter(flagged) {
                if group_of_atom[next].is_none() {
                    group_of_atom[next] = Some(groups);
                    stack.push(next);
                }
            }
        }
        groups += 1;
    }
    let group_of_bond = |i: usize| group_of_atom[bonds[i].atoms().0.index()];

    // A group can be lowercase only if each atom has a lowercase symbol
    // and each bond is in a ring.
    let mut lowercase = vec![true; groups];
    for bond in molecule.bonds().filter(|b| b.is_stated_aromatic()) {
        let (id, (a, b)) = (bond.id(), bond.atoms());
        let has_form = |id: AtomId| {
            matches!(
                molecule.atom(id).kind,
                AtomKind::Wildcard
                    | AtomKind::Element(
                        Element::Boron
                            | Element::Carbon
                            | Element::Nitrogen
                            | Element::Oxygen
                            | Element::Phosphorus
                            | Element::Sulfur
                            | Element::Selenium
                            | Element::Arsenic
                    )
            )
        };
        if !(has_form(a) && has_form(b) && molecule.ring_system_of(id).is_some()) {
            lowercase[group_of_bond(id.index()).expect("an aromatic bond")] = false;
        }
    }

    // Parse the result as the reader does. If the reader rejects a group,
    // or gives different bonds, write that group with single and double.
    loop {
        let written: Vec<bool> = (0..bonds.len())
            .map(|i| {
                bonds[i].is_stated_aromatic() && group_of_bond(i).is_some_and(|g| lowercase[g])
            })
            .collect();
        let aromatic = Aromatic::of(graph, written);
        let mut builder = MoleculeBuilder::new();
        let ids: Vec<AtomId> = (0..graph.ids.len())
            .map(|i| {
                let stated = aromatic.in_brackets(graph, i).then(|| graph.hydrogens(i));
                builder.add_atom(Atom {
                    hydrogens: stated,
                    ..graph.atom(i)
                })
            })
            .collect();
        for (i, bond) in bonds.iter().enumerate() {
            let (a, b) = (ids[bond.atoms().0.index()], ids[bond.atoms().1.index()]);
            if aromatic.bonds[i] {
                builder.add_aromatic_bond(a, b, AromaticOrder::Open)
            } else {
                builder.add_bond(a, b, bond.order())
            }
            .expect("the molecule's own bonds");
        }
        let misread: Vec<usize> = match builder.build(Hydrogens::AsStated) {
            Err(BuildError::Kekule(e)) => vec![e.atom.index()],
            Err(BuildError::Stereo(e)) => unreachable!("no stereo is set: {e}"),
            Ok(read) => (0..graph.ids.len())
                .filter(|&i| read.atom(ids[i]).bond_sum() != graph.bond_sum(i))
                .collect(),
        };
        let mut changed = false;
        for group in misread.into_iter().filter_map(|i| group_of_atom[i]) {
            changed |= std::mem::replace(&mut lowercase[group], false);
        }
        if !changed {
            return aromatic;
        }
    }
}

/// The order in which the atoms are written, and the bonds between them.
struct Walk {
    /// The first atom of each connected component.
    roots: Vec<usize>,
    parent: Vec<Option<usize>>,
    /// For each atom, the atoms that the traversal continues to from it, in
    /// order.
    children: Vec<Vec<usize>>,
    /// The bonds written as ring closures: the atom written first, which
    /// opens the ring, and the atom that closes it.
    rings: Vec<(usize, usize)>,
    /// For each atom, the `rings` that it opens and closes, in the order in
    /// which their digits are written.
    opens: Vec<Vec<usize>>,
    closes: Vec<Vec<usize>>,
    /// The position of each atom in the written order, starting from 1.
    reached: Vec<usize>,
}

impl Walk {
    fn new(graph: &Graph<'_>) -> Walk {
        let n = graph.ids.len();
        let mut walk = Walk {
            roots: Vec::new(),
            parent: vec![None; n],
            children: vec![Vec::new(); n],
            rings: Vec::new(),
            opens: vec![Vec::new(); n],
            closes: vec![Vec::new(); n],
            reached: Vec::new(),
        };
        // The value is 0 for an atom that the walk has not reached.
        let mut reached = vec![0usize; n];
        let mut count = 0;
        for root in 0..n {
            if reached[root] != 0 {
                continue;
            }
            walk.roots.push(root);
            count += 1;
            reached[root] = count;
            // Each atom on the current path, with the number of its
            // neighbours already visited.
            let mut path = vec![(root, 0usize)];
            while let Some((atom, looked)) = path.last_mut() {
                let atom = *atom;
                let Some(&(next, _)) = graph.neighbours[atom].get(*looked) else {
                    path.pop();
                    continue;
                };
                *looked += 1;
                if reached[next] == 0 {
                    count += 1;
                    reached[next] = count;
                    walk.parent[next] = Some(atom);
                    walk.children[atom].push(next);
                    path.push((next, 0));
                } else if walk.parent[atom] != Some(next) && reached[next] < reached[atom] {
                    let ring = walk.rings.len();
                    walk.rings.push((next, atom));
                    walk.opens[next].push(ring);
                    walk.closes[atom].push(ring);
                }
            }
        }
        // An atom that closes several rings closes them in the order they
        // were opened. The ids of its neighbours do not affect this.
        for closes in &mut walk.closes {
            closes.sort_by_key(|&ring| reached[walk.rings[ring].0]);
        }
        walk.reached = reached;
        walk
    }

    /// Returns the neighbours of `atom` in the order in which they are
    /// written. `@` and `@@` are relative to this order.
    fn written_neighbours(&self, atom: usize) -> impl Iterator<Item = usize> {
        self.parent[atom]
            .into_iter()
            .chain(self.closes[atom].iter().map(|&ring| self.rings[ring].0))
            .chain(self.opens[atom].iter().map(|&ring| self.rings[ring].1))
            .chain(self.children[atom].iter().copied())
    }
}

/// Allocates ring-closure digits: the lowest digit not in use, from 1.
#[derive(Default)]
struct Digits {
    in_use: Vec<bool>,
}

impl Digits {
    fn take(&mut self) -> usize {
        let free = self.in_use.iter().position(|&used| !used);
        let i = free.unwrap_or(self.in_use.len());
        if free.is_none() {
            self.in_use.push(false);
        }
        self.in_use[i] = true;
        i + 1
    }

    fn free(&mut self, digit: usize) {
        self.in_use[digit - 1] = false;
    }

    fn write(&self, out: &mut String, digit: usize) {
        let _ = match digit {
            0..=9 => write!(out, "{digit}"),
            10..=99 => write!(out, "%{digit}"),
            _ => write!(out, "%({digit})"),
        };
    }
}

fn write_atom(out: &mut String, graph: &Graph<'_>, aromatic: &Aromatic, walk: &Walk, i: usize) {
    let atom = graph.atom(i);
    let symbol = atom.symbol();
    let lowercase = aromatic.atoms[i];
    let write_symbol = |out: &mut String| {
        if lowercase {
            out.push_str(&symbol.to_ascii_lowercase());
        } else {
            out.push_str(symbol);
        }
    };
    if !aromatic.in_brackets(graph, i) {
        write_symbol(out);
        return;
    }
    out.push('[');
    if let Some(isotope) = atom.isotope {
        let _ = write!(out, "{isotope}");
    }
    write_symbol(out);
    let hydrogens = graph.hydrogens(i);
    match chirality(graph, walk, i, hydrogens) {
        Some(Winding::Anticlockwise) => out.push('@'),
        Some(Winding::Clockwise) => out.push_str("@@"),
        None => {}
    }
    match hydrogens {
        0 => {}
        1 => out.push('H'),
        n => {
            let _ = write!(out, "H{n}");
        }
    }
    match atom.charge {
        0 => {}
        1 => out.push('+'),
        -1 => out.push('-'),
        n => {
            let _ = write!(out, "{n:+}");
        }
    }
    if let Some(class) = graph.class(i) {
        let _ = write!(out, ":{class}");
    }
    out.push(']');
}

/// Returns the winding of the neighbours of atom `i` in the order in which
/// they are written. Returns `None` if the atom is not a tetrahedral centre
/// that the parser would read back.
fn chirality(graph: &Graph<'_>, walk: &Walk, i: usize, hydrogens: u8) -> Option<Winding> {
    let centre = graph.molecule.atom(graph.ids[i]).stereo()?;
    let mut order: Vec<Neighbour> = walk
        .written_neighbours(i)
        .map(|n| Neighbour::Atom(graph.ids[n]))
        .collect();
    let has_lone_pair = graph
        .atom(i)
        .element()
        .is_some_and(|element| matches!(element.group().number(), 15 | 16));
    let unwritten = match (order.len(), hydrogens) {
        (4, 0) => None,
        (3, 1) => Some(Neighbour::Hydrogen),
        (3, 0) if has_lone_pair => Some(Neighbour::LonePair),
        _ => return None,
    };
    if let Some(unwritten) = unwritten {
        // The implicit neighbour takes the position of the atom itself.
        order.insert(usize::from(walk.parent[i].is_some()), unwritten);
    }
    centre.winding_of(order.try_into().ok()?)
}

/// Returns the symbol for the bond written from atom `from` to atom `to`.
/// The symbol is empty for a single bond, and for an aromatic bond between
/// lowercase atoms.
fn bond_symbol(
    graph: &Graph<'_>,
    aromatic: &Aromatic,
    marks: &mut Marks,
    from: usize,
    to: usize,
) -> &'static str {
    let i = graph.bond_between(from, to);
    if aromatic.bonds[i] {
        return "";
    }
    match graph.bond(i).order() {
        BondOrder::Double => "=",
        BondOrder::Triple => "#",
        BondOrder::Single => match marks.above(graph, i, from) {
            Some(true) => "/",
            Some(false) => "\\",
            // A bond with no symbol between lowercase atoms is aromatic.
            None if aromatic.atoms[from] && aromatic.atoms[to] => "-",
            None => "",
        },
    }
}

/// The `/` and `\` marks: the single bonds that have a mark, and the
/// direction of each mark.
///
/// A mark specifies whether the atom that a bond is written to is above or
/// below the atom that it is written from. Two atoms on opposite ends of a
/// double bond are cis if both are above their end or both are below. Each
/// double bond constrains the relative direction of one bond at each of
/// its ends. The constrained bonds form sets ([`Ties`]). The first bond
/// written of each set gets `/`.
struct Marks {
    marked: Vec<bool>,
    ties: Ties,
    /// For the head of each set, the direction of the head. It is set when
    /// the first bond of the set is written.
    up: Vec<Option<bool>>,
}

impl Marks {
    fn new(graph: &Graph<'_>, aromatic: &Aromatic, walk: &Walk) -> Marks {
        let molecule = graph.molecule;
        let bonds: Vec<_> = molecule.bonds().collect();
        let mut marks = Marks {
            marked: vec![false; bonds.len()],
            ties: Ties::new(bonds.len()),
            up: vec![None; bonds.len()],
        };
        let is_double = |i: usize| !aromatic.bonds[i] && bonds[i].order() == BondOrder::Double;
        // A single bond that can have a mark. A mark between lowercase atoms
        // would be read as an aromatic bond.
        let markable = |i: usize| {
            let (a, b) = bonds[i].atoms();
            bonds[i].order() == BondOrder::Single
                && !aromatic.bonds[i]
                && !(aromatic.atoms[a.index()] && aromatic.atoms[b.index()])
        };

        // Sort the double bonds that have a geometry into the order in which
        // they are written. As a result, the chosen marks depend on the
        // written order and not on the atom ids.
        let written = |i: usize| {
            let (a, b) = bonds[i].atoms();
            let (a, b) = (walk.reached[a.index()], walk.reached[b.index()]);
            (a.max(b), a.min(b))
        };
        let mut doubles: Vec<BondId> = molecule
            .bonds()
            .filter(|bond| is_double(bond.id().index()) && bond.stereo().is_some())
            .map(|bond| bond.id())
            .collect();
        doubles.sort_by_key(|id| written(id.index()));

        for id in doubles {
            let bond = &bonds[id.index()];
            let (a, b) = (bond.atoms().0.index(), bond.atoms().1.index());
            // The bond to mark at `end`. Use a bond that already has a
            // mark. Otherwise use the bond to the first-written neighbour.
            let choose = |marks: &Marks, end: usize, other: usize| {
                let off = || {
                    graph.neighbours[end]
                        .iter()
                        .filter(move |&&(n, i)| n != other && markable(i))
                };
                off()
                    .find(|&&(_, i)| marks.marked[i])
                    .or_else(|| off().min_by_key(|&&(n, _)| walk.reached[n]))
                    .copied()
            };
            let (Some((beside_a, bond_a)), Some((beside_b, bond_b))) =
                (choose(&marks, a, b), choose(&marks, b, a))
            else {
                continue;
            };
            let Some(geometry) = molecule.geometry(id, graph.ids[beside_a], graph.ids[beside_b])
            else {
                continue;
            };

            let before = (marks.marked.clone(), marks.ties.clone());
            let newly: Vec<usize> = [bond_a, bond_b]
                .into_iter()
                .filter(|&i| !std::mem::replace(&mut marks.marked[i], true))
                .collect();
            let trans = geometry == mm_core::Geometry::Trans;
            let mut fits = marks.ties.tie(
                bond_a,
                bond_b,
                trans ^ flipped(graph, bond_a, a) ^ flipped(graph, bond_b, b),
            );
            // The reader rejects two marked neighbours on the same side of
            // one end of a double bond. A new mark must therefore be on the
            // opposite side from each mark at the same end.
            for &new in &newly {
                let (x, y) = bonds[new].atoms();
                for end in [x.index(), y.index()] {
                    for &(other, _) in graph.neighbours[end].iter().filter(|&&(_, i)| is_double(i))
                    {
                        let beside: Vec<usize> = graph.neighbours[end]
                            .iter()
                            .filter(|&&(n, i)| n != other && marks.marked[i])
                            .map(|&(_, i)| i)
                            .collect();
                        for (k, &first) in beside.iter().enumerate() {
                            for &second in &beside[k + 1..] {
                                fits &= marks.ties.tie(
                                    first,
                                    second,
                                    !(flipped(graph, first, end) ^ flipped(graph, second, end)),
                                );
                            }
                        }
                    }
                }
            }
            if !fits {
                (marks.marked, marks.ties) = before;
            }
        }
        marks
    }

    /// Returns `true` if the far end of bond `i` is above atom `from`, or
    /// `None` if the bond has no mark. The first bond of a set that is
    /// queried is returned as above.
    fn above(&mut self, graph: &Graph<'_>, i: usize, from: usize) -> Option<bool> {
        if !self.marked[i] {
            return None;
        }
        let (head, differs) = self.ties.head(i);
        let flip = differs ^ flipped(graph, i, from);
        let up = *self.up[head].get_or_insert(!flip);
        Some(up ^ flip)
    }
}

/// Returns `true` if bond `i` is read in reverse from atom `from`. The
/// direction of a bond is stored as its second atom being above its first.
fn flipped(graph: &Graph<'_>, i: usize, from: usize) -> bool {
    graph.bond(i).atoms().0.index() != from
}

/// Sets of bonds, where each bond has either the same direction as the head
/// of its set or the opposite direction.
#[derive(Clone)]
struct Ties {
    /// For each bond, a bond nearer the head of its set (itself, for the
    /// head), and `true` if its direction is opposite to that bond.
    link: Vec<(usize, bool)>,
}

impl Ties {
    fn new(n: usize) -> Ties {
        Ties {
            link: (0..n).map(|i| (i, false)).collect(),
        }
    }

    /// Returns the head of the set that bond `i` is in, and `true` if the
    /// direction of `i` is opposite to the head.
    fn head(&self, mut i: usize) -> (usize, bool) {
        let mut differs = false;
        while self.link[i].0 != i {
            differs ^= self.link[i].1;
            i = self.link[i].0;
        }
        (i, differs)
    }

    /// Constrains bonds `a` and `b` to have opposite directions (`differ` is
    /// `true`) or the same direction. Returns `false` if an earlier
    /// constraint contradicts this one.
    fn tie(&mut self, a: usize, b: usize, differ: bool) -> bool {
        let (head_a, a_differs) = self.head(a);
        let (head_b, b_differs) = self.head(b);
        if head_a == head_b {
            return (a_differs ^ b_differs) == differ;
        }
        self.link[head_a] = (head_b, a_differs ^ b_differs ^ differ);
        true
    }
}
