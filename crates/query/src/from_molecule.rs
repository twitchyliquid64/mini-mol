//! [`Query::from_molecule`]: a query that finds a molecule inside other
//! molecules.

use mm_core::{Aromaticity, AtomMap, AtomRef, BondOrder, Molecule, Neighbour};

use crate::target::aromatic_bonds;
use crate::{AtomPrimitive, BondPrimitive, Expr, Query, QueryAtomId, QueryBuilder, QueryNeighbour};

impl Query {
    /// Returns a query that finds `molecule` as a part of other molecules,
    /// as RDKit does for a molecule used as a query.
    ///
    /// - **Atoms** must have the same element. A charge or an isotope must
    ///   agree only if the query atom has one, so a neutral oxygen matches
    ///   an oxide. Hydrogen counts are not compared, so `CO` matches the
    ///   `CO` of `CCOC`.
    /// - **Wildcard atoms** match each atom, as `*` does in SMARTS. The
    ///   isotope of a wildcard is a label and is not compared, so the `[1*]`
    ///   of `[1*]c1ccccc1` matches the methyl carbon of toluene. A charge
    ///   on a wildcard must agree. RDKit differs: there, a wildcard of a
    ///   molecule matches only a wildcard of the target. Use `[#0]` in
    ///   SMARTS to find only the wildcards.
    /// - **Bonds** must have the same order, or be aromatic in both. The
    ///   aromaticity of each bond comes from [`Aromaticity::default`], which
    ///   is Hückel's rule only, as for [`Target::new`](crate::Target::new).
    ///   A Kekulé form of benzene therefore matches every benzene ring.
    /// - **Hydrogen atoms.** A plain hydrogen atom with a single bond to
    ///   an atom that is not hydrogen is left out, as RDKit's
    ///   `MolFromSmiles` leaves it out.
    /// - **Stereo.** The centres and double bond configurations of the
    ///   molecule become those of the query. They have an effect only with
    ///   [`Stereo::Checked`](crate::Stereo::Checked).
    ///
    /// The aromaticity of a ring with an atom that has an unknown hydrogen
    /// count is unknown, and its bonds are not aromatic. Build the molecule
    /// with [`Hydrogens::Infer`](mm_core::Hydrogens::Infer) to make the
    /// counts known.
    pub fn from_molecule(molecule: &Molecule) -> Query {
        let aromatic = aromatic_bonds(molecule, Aromaticity::default());
        let left_out: AtomMap<bool> = molecule.atoms().map(AtomRef::is_plain_hydrogen).collect();
        let mut builder = QueryBuilder::new();
        let ids: AtomMap<Option<QueryAtomId>> = molecule
            .atoms()
            .map(|atom| (!left_out[atom.id()]).then(|| builder.add_atom(atom_expr(atom))))
            .collect();
        for bond in molecule.bonds() {
            let (a, b) = bond.atoms();
            let (Some(a), Some(b)) = (ids[a], ids[b]) else {
                continue;
            };
            let primitive = match bond.order() {
                _ if aromatic[bond.id()] => BondPrimitive::Aromatic,
                BondOrder::Single => BondPrimitive::Single,
                BondOrder::Double => BondPrimitive::Double,
                BondOrder::Triple => BondPrimitive::Triple,
            };
            builder
                .add_bond(a, b, primitive)
                .expect("the bonds of a molecule join distinct atoms once");
        }

        for centre in molecule.stereocentres() {
            let Some(id) = ids[centre.centre()] else {
                continue;
            };
            let neighbours = centre.neighbours().map(|n| match n {
                Neighbour::Atom(atom) => {
                    ids[atom].map_or(QueryNeighbour::Other, QueryNeighbour::Atom)
                }
                Neighbour::Hydrogen | Neighbour::LonePair => QueryNeighbour::Other,
            });
            // A centre with two neighbours that are not query atoms is not
            // chiral, and a query cannot express it. Skip it.
            let others = neighbours
                .iter()
                .filter(|&&n| n == QueryNeighbour::Other)
                .count();
            if others > 1 {
                continue;
            }
            builder
                .set_chirality(id, neighbours, centre.winding())
                .expect("the neighbours of a centre are its bonded atoms");
        }

        for bond in molecule.bonds() {
            let Some(stereo) = bond.stereo() else {
                continue;
            };
            let (a, b) = bond.atoms();
            let (ref_a, ref_b) = stereo.references();
            let mut geometry = stereo.geometry();
            // Replace a reference that is left out with the other neighbour
            // of the same end. That neighbour is on the opposite side, so
            // reverse the geometry.
            let mut kept = |end, other, reference| {
                if let Some(id) = ids[reference] {
                    return Some(id);
                }
                geometry = geometry.reversed();
                molecule
                    .atom(end)
                    .neighbours()
                    .map(|n| n.id())
                    .filter(|&n| n != other && n != reference)
                    .find_map(|n| ids[n])
            };
            let (Some(ref_a), Some(ref_b)) = (kept(a, b, ref_a), kept(b, a, ref_b)) else {
                continue;
            };
            let (Some(qa), Some(qb)) = (ids[a], ids[b]) else {
                continue;
            };
            builder
                .set_double_bond((qa, ref_a), (qb, ref_b), geometry)
                .expect("the references are neighbours of the ends");
        }
        builder.build()
    }
}

fn atom_expr(atom: AtomRef<'_>) -> Expr<AtomPrimitive> {
    // A wildcard of the molecule matches any atom.
    let element = Some(
        atom.element()
            .map_or(AtomPrimitive::Any, AtomPrimitive::Element),
    );
    let charge = (atom.charge != 0).then_some(AtomPrimitive::Charge(atom.charge));
    // The isotope of a wildcard is a label, not a mass.
    let isotope = atom
        .isotope
        .filter(|_| !atom.is_wildcard())
        .map(AtomPrimitive::Isotope);
    let tests: Vec<Expr<AtomPrimitive>> = [element, charge, isotope]
        .into_iter()
        .flatten()
        .map(Expr::Primitive)
        .collect();
    match <[Expr<AtomPrimitive>; 1]>::try_from(tests) {
        Ok([only]) => only,
        Err(tests) => Expr::And(tests),
    }
}
