//! Sugars: monosaccharides in open-chain or ring form, and the
//! saccharides that glycosidic bonds form from them.

use mm_core::{AtomId, AtomRef, BondOrder, Element, Molecule, Neighbour, Ring, Winding};

use crate::Chirality;
use crate::RecogniseError;

/// The sugars that this crate has names for.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum SugarName {
    Glyceraldehyde,
    Dihydroxyacetone,
    Erythrose,
    Threose,
    Erythrulose,
    Ribose,
    Arabinose,
    Xylose,
    Lyxose,
    Ribulose,
    Xylulose,
    Allose,
    Altrose,
    Glucose,
    Mannose,
    Gulose,
    Idose,
    Galactose,
    Talose,
    Psicose,
    Fructose,
    Sorbose,
    Tagatose,
    /// 2-Deoxyribose.
    Deoxyribose,
    /// 6-Deoxygalactose.
    Fucose,
    /// 6-Deoxymannose.
    Rhamnose,
}

use SugarName::*;

/// Each aldose with the side of each oxygen in the Fischer projection of
/// its D form (`R` for right, `L` for left), from carbon 2 down to the
/// penultimate carbon.
const ALDOSES: [(SugarName, &str); 15] = [
    (Glyceraldehyde, "R"),
    (Erythrose, "RR"),
    (Threose, "LR"),
    (Ribose, "RRR"),
    (Arabinose, "LRR"),
    (Xylose, "RLR"),
    (Lyxose, "LLR"),
    (Allose, "RRRR"),
    (Altrose, "LRRR"),
    (Glucose, "RLRR"),
    (Mannose, "LLRR"),
    (Gulose, "RRLR"),
    (Idose, "LRLR"),
    (Galactose, "RLLR"),
    (Talose, "LLLR"),
];

/// Each ketose in the same way, from carbon 3.
const KETOSES: [(SugarName, &str); 8] = [
    (Dihydroxyacetone, ""),
    (Erythrulose, "R"),
    (Ribulose, "RR"),
    (Xylulose, "LR"),
    (Psicose, "RRR"),
    (Fructose, "LRR"),
    (Sorbose, "RLR"),
    (Tagatose, "LLR"),
];

impl SugarName {
    /// Returns the name of the sugar, for example `glucose`.
    pub const fn name(self) -> &'static str {
        match self {
            Glyceraldehyde => "glyceraldehyde",
            Dihydroxyacetone => "dihydroxyacetone",
            Erythrose => "erythrose",
            Threose => "threose",
            Erythrulose => "erythrulose",
            Ribose => "ribose",
            Arabinose => "arabinose",
            Xylose => "xylose",
            Lyxose => "lyxose",
            Ribulose => "ribulose",
            Xylulose => "xylulose",
            Allose => "allose",
            Altrose => "altrose",
            Glucose => "glucose",
            Mannose => "mannose",
            Gulose => "gulose",
            Idose => "idose",
            Galactose => "galactose",
            Talose => "talose",
            Psicose => "psicose",
            Fructose => "fructose",
            Sorbose => "sorbose",
            Tagatose => "tagatose",
            Deoxyribose => "deoxyribose",
            Fucose => "fucose",
            Rhamnose => "rhamnose",
        }
    }
}

/// The position of the C=O of a sugar, or its position before ring
/// closure.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Carbonyl {
    /// On carbon 1, an aldehyde.
    Aldose,
    /// On carbon 2, a ketone.
    Ketose,
}

/// Whether a sugar is an open chain or a ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RingForm {
    Open,
    /// A five-membered ring: four carbons and an oxygen.
    Furanose,
    /// A six-membered ring: five carbons and an oxygen.
    Pyranose,
}

/// The direction of the oxygen on the anomeric carbon of a ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Anomer {
    /// On the same side, in the Fischer projection, as the oxygen that
    /// makes the sugar D or L.
    Alpha,
    /// On the opposite side.
    Beta,
}

/// One monosaccharide: a chain of three to six carbons. One carbon is a
/// C=O or the anomeric carbon of a ring. Each of the others has one
/// oxygen, except that at most one can be a deoxy carbon.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Monosaccharide {
    /// The carbons of the chain, starting from carbon 1.
    pub carbons: Vec<AtomId>,
    /// The oxygen on each of [`carbons`](Self::carbons), or `None` on a
    /// deoxy carbon. On the anomeric carbon of a ring, it is the oxygen
    /// outside the ring. On the carbon that closes the ring, it is the
    /// ring oxygen.
    pub oxygens: Vec<Option<AtomId>>,
    pub carbonyl: Carbonyl,
    pub form: RingForm,
    /// The identity of the sugar. `None` if its stereochemistry is not
    /// fully specified, or if it is a deoxy sugar that this crate has no
    /// name for.
    pub sugar: Option<SugarName>,
    /// D or L, from the oxygen on the last carbon that is a stereocentre.
    pub chirality: Chirality,
    /// `None` for an open chain, and where the stereochemistry is not
    /// specified.
    pub anomer: Option<Anomer>,
}

impl Monosaccharide {
    /// Returns the carbon of the C=O, or the anomeric carbon of a ring.
    pub fn anomeric(&self) -> AtomId {
        self.carbons[self.anomeric_index()]
    }

    fn anomeric_index(&self) -> usize {
        match self.carbonyl {
            Carbonyl::Aldose => 0,
            Carbonyl::Ketose => 1,
        }
    }

    /// Returns the numbers of the carbons that have no oxygen, counted
    /// from 1.
    pub fn deoxy(&self) -> Vec<usize> {
        let missing = |(i, o): (usize, &Option<AtomId>)| o.is_none().then_some(i + 1);
        self.oxygens
            .iter()
            .enumerate()
            .filter_map(missing)
            .collect()
    }

    /// Returns the class of the sugar from its C=O and its number of
    /// carbons: `aldohexose`.
    pub fn class(&self) -> String {
        let carbonyl = match self.carbonyl {
            Carbonyl::Aldose => "aldo",
            Carbonyl::Ketose => "keto",
        };
        let size = ["triose", "tetrose", "pentose", "hexose"][self.carbons.len() - 3];
        format!("{carbonyl}{size}")
    }

    /// Returns the name of the sugar with its anomer, D or L, and ring
    /// form: `α-D-glucopyranose`. A sugar with no name is given by its
    /// [`class`](Self::class): `2-deoxyaldohexopyranose`.
    pub fn name(&self) -> String {
        let anomer = match self.anomer {
            Some(Anomer::Alpha) => "α-",
            Some(Anomer::Beta) => "β-",
            None => "",
        };
        let hand = match self.chirality {
            Chirality::D => "D-",
            Chirality::L => "L-",
            Chirality::Unstated | Chirality::Achiral => "",
        };
        let name = match self.sugar {
            Some(sugar) => sugar.name().to_owned(),
            None => {
                let deoxy: String = self.deoxy().iter().map(|n| format!("{n}-deoxy")).collect();
                format!("{deoxy}{}", self.class())
            }
        };
        let ring = match self.form {
            RingForm::Open => return format!("{hand}{name}"),
            RingForm::Furanose => "furanose",
            RingForm::Pyranose => "pyranose",
        };
        // For example, glucose gives glucopyranose.
        let stem = name.strip_suffix("se").unwrap_or(&name);
        format!("{anomer}{hand}{stem}{ring}")
    }

    /// Returns the carbons of the sugar and the oxygens on them, in id
    /// order.
    pub fn atoms(&self) -> Vec<AtomId> {
        let mut atoms = self.carbons.clone();
        atoms.extend(self.oxygens.iter().flatten());
        atoms.sort();
        atoms.dedup();
        atoms
    }
}

/// A glycosidic bond: the anomeric carbon of one sugar joined through an
/// oxygen to a carbon of another sugar.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Glycosidic {
    /// The sugar that provides the anomeric carbon, as an index into
    /// [`Saccharide::units`].
    pub from: usize,
    /// The sugar that it is joined to, as an index into
    /// [`Saccharide::units`].
    pub to: usize,
    /// The number of the carbon of `to` that the bond is at, counted
    /// from 1. If that carbon is the anomeric carbon of `to`, as in
    /// sucrose, the bond is listed once, from the earlier unit.
    pub position: usize,
    pub oxygen: AtomId,
}

/// One or more monosaccharides joined by glycosidic bonds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Saccharide {
    /// The monosaccharides, ordered by carbon 1.
    pub units: Vec<Monosaccharide>,
    pub links: Vec<Glycosidic>,
}

impl Saccharide {
    /// Returns the atoms of every unit, in id order.
    pub fn atoms(&self) -> Vec<AtomId> {
        let mut atoms: Vec<AtomId> = self.units.iter().flat_map(|unit| unit.atoms()).collect();
        atoms.sort();
        atoms.dedup();
        atoms
    }
}

/// Returns every sugar in `mol`. Monosaccharides joined by glycosidic
/// bonds are grouped into one [`Saccharide`].
///
/// A monosaccharide is found in two forms:
///
/// - open: an unbranched chain of carbons with a C=O at carbon 1 or 2;
/// - a ring of four or five carbons and an oxygen, with single bonds only,
///   where one carbon next to the ring oxygen (the anomeric carbon) has a
///   second oxygen.
///
/// In both forms the chain has three to six carbons, each with one oxygen
/// and no other substituent. One carbon of a chain of five or six can
/// have no oxygen (a deoxy sugar). The substituents on the oxygens are
/// not checked, so a sugar is found in a glycoside or a sugar phosphate.
/// [`classify`](crate::classify) is stricter.
///
/// This function does not find amino sugars, uronic acids, sugar
/// alcohols, ketoses with the C=O beyond carbon 2, or the sugar of a
/// nucleoside, whose anomeric carbon has a nitrogen.
///
/// # Errors
///
/// - Returns [`RecogniseError::UnknownHydrogens`] if the hydrogen count
///   of any atom is unknown ([`Molecule::check_hydrogens`]).
/// - Returns [`RecogniseError::Wildcard`] if `mol` has a wildcard atom.
pub fn saccharides(mol: &Molecule) -> Result<Vec<Saccharide>, RecogniseError> {
    crate::check(mol)?;
    Ok(find_saccharides(mol))
}

/// Implements [`saccharides`] for a molecule whose hydrogen counts are
/// known.
pub(crate) fn find_saccharides(mol: &Molecule) -> Vec<Saccharide> {
    let mut units: Vec<Monosaccharide> = mol
        .rings()
        .iter()
        .filter_map(|ring| cyclic(mol, ring))
        .chain(mol.atoms().filter_map(open))
        .filter_map(|found| monosaccharide(mol, found))
        .collect();
    units.sort_by_key(|unit| unit.carbons[0]);

    let mut links = Vec::new();
    for (from, unit) in units.iter().enumerate() {
        let at = unit.anomeric_index();
        let (Some(oxygen), true) = (unit.oxygens[at], unit.form != RingForm::Open) else {
            continue;
        };
        for (to, other) in units.iter().enumerate() {
            let Some(i) = other.oxygens.iter().position(|&o| o == Some(oxygen)) else {
                continue;
            };
            let both_anomeric = i == other.anomeric_index() && other.form != RingForm::Open;
            if to != from && !(both_anomeric && to < from) {
                links.push((from, to, i + 1, oxygen));
            }
        }
    }

    // Units that are joined, directly or through other units, get the same
    // group. The group is the lowest unit index in it.
    let mut group: Vec<usize> = (0..units.len()).collect();
    for _ in 0..units.len() {
        for &(from, to, ..) in &links {
            let low = group[from].min(group[to]);
            (group[from], group[to]) = (low, low);
        }
    }
    let mut found = Vec::new();
    for first in 0..units.len() {
        let members: Vec<usize> = (0..units.len()).filter(|&i| group[i] == first).collect();
        if members.is_empty() {
            continue;
        }
        let index = |unit: usize| members.iter().position(|&i| i == unit);
        found.push(Saccharide {
            units: members.iter().map(|&i| units[i].clone()).collect(),
            links: links
                .iter()
                .filter_map(|&(from, to, position, oxygen)| {
                    Some(Glycosidic {
                        from: index(from)?,
                        to: index(to)?,
                        position,
                        oxygen,
                    })
                })
                .collect(),
        });
    }
    found
}

/// The carbon chain of a candidate sugar, before its carbons are checked.
struct Found {
    carbons: Vec<AtomId>,
    /// The index of the carbon of the C=O, or the anomeric carbon.
    carbonyl: usize,
    /// The ring oxygen, and the index of the carbon that closes the ring
    /// on it.
    ring: Option<(AtomId, usize)>,
}

fn is_carbon(atom: &AtomRef<'_>) -> bool {
    atom.is(Element::Carbon)
}

/// Returns the carbons from `start` to the end of the chain, in the
/// direction away from `from`. Returns `None` if the chain branches,
/// meets a ring, or has more than six carbons after `from`.
fn walk(mol: &Molecule, from: AtomId, start: AtomId) -> Option<Vec<AtomId>> {
    let mut chain = vec![start];
    let mut before = from;
    loop {
        let at = mol.atom(*chain.last()?);
        let mut onward = at
            .heavy_neighbours()
            .filter(|to| is_carbon(to) && to.id() != before);
        let next = onward.next();
        if at.is_in_ring() || onward.next().is_some() || chain.len() > 6 {
            return None;
        }
        let Some(next) = next else {
            return Some(chain);
        };
        before = at.id();
        chain.push(next.id());
    }
}

/// Returns the carbon chain of a sugar in ring form.
fn cyclic(mol: &Molecule, ring: &Ring) -> Option<Found> {
    let atoms = ring.atoms();
    let size = atoms.len();
    let alone = atoms.iter().all(|&id| mol.atom(id).rings().count() == 1);
    let is = |id: AtomId, element| mol.atom(id).is(element);
    let carbons = atoms.iter().filter(|&&id| is(id, Element::Carbon)).count();
    if !matches!(size, 5 | 6) || carbons != size - 1 || !alone {
        return None;
    }
    let oxygen = atoms.iter().position(|&id| is(id, Element::Oxygen))?;
    // Returns the atoms of `element` that are bonded to `id` and are not in
    // the ring.
    let off = |id: AtomId, element: Element| {
        mol.atom(id)
            .heavy_neighbours()
            .filter(move |to| to.is(element) && !ring.contains(to.id()))
    };

    // Try both directions from the ring oxygen. The anomeric carbon is first.
    let forward: Vec<AtomId> = (1..size)
        .map(|step| atoms[(oxygen + step) % size])
        .collect();
    let backward: Vec<AtomId> = forward.iter().rev().copied().collect();
    [forward, backward].into_iter().find_map(|in_ring| {
        let (first, last) = (in_ring[0], *in_ring.last()?);
        if off(first, Element::Oxygen).count() != 1 || off(last, Element::Oxygen).count() != 0 {
            return None;
        }
        // In a ketose, carbon 1 is bonded to the anomeric carbon.
        let mut before = off(first, Element::Carbon);
        let mut carbons: Vec<AtomId> = before.next().map(|c| c.id()).into_iter().collect();
        if before.next().is_some() {
            return None;
        }
        let carbonyl = carbons.len();
        carbons.extend(&in_ring);
        let closes = carbons.len() - 1;
        let mut tail = off(last, Element::Carbon);
        if let Some(next) = tail.next() {
            carbons.extend(walk(mol, last, next.id())?);
        }
        Some(Found {
            carbons,
            carbonyl,
            ring: Some((atoms[oxygen], closes)),
        })
    })
}

/// Returns the carbon chain of an open-chain sugar whose C=O is on `c`.
fn open(c: AtomRef<'_>) -> Option<Found> {
    let mol = c.molecule();
    let double = c
        .bonds()
        .any(|(bond, to)| to.is(Element::Oxygen) && bond.order() == BondOrder::Double);
    if !is_carbon(&c) || !double || c.is_in_ring() {
        return None;
    }
    let beside: Vec<AtomRef<'_>> = c.heavy_neighbours().filter(is_carbon).collect();
    let ends = |atom: &AtomRef<'_>| atom.heavy_neighbours().filter(is_carbon).count() == 1;
    let (mut carbons, next) = match beside[..] {
        [next] if c.hydrogen_count() == 1 => (vec![c.id()], next),
        // Carbon 1 is the carbon at the end of the chain.
        [a, b] if ends(&a) => (vec![a.id(), c.id()], b),
        [a, b] if ends(&b) => (vec![b.id(), c.id()], a),
        _ => return None,
    };
    let carbonyl = carbons.len() - 1;
    carbons.extend(walk(mol, c.id(), next.id())?);
    Some(Found {
        carbons,
        carbonyl,
        ring: None,
    })
}

/// Returns the monosaccharide of a chain, if every carbon has the
/// substituents of a sugar.
fn monosaccharide(mol: &Molecule, found: Found) -> Option<Monosaccharide> {
    let Found {
        carbons,
        carbonyl,
        ring,
    } = found;
    let n = carbons.len();
    let mut oxygens = Vec::new();
    for (i, &id) in carbons.iter().enumerate() {
        let c = mol.atom(id);
        let in_chain = usize::from(i > 0) + usize::from(i + 1 < n);
        let on: Vec<AtomRef<'_>> = c.heavy_neighbours().filter(|to| !is_carbon(to)).collect();
        let all_oxygen = on.iter().all(|to| to.is(Element::Oxygen));
        if c.heavy_neighbours().count() != in_chain + on.len() || !all_oxygen {
            return None;
        }
        let double = c
            .bonds()
            .filter(|(bond, _)| bond.order() != BondOrder::Single)
            .count();
        let is_ring_oxygen = |o: &AtomRef<'_>| ring.is_some_and(|(oxygen, _)| o.id() == oxygen);
        let expected = match ring {
            None if i == carbonyl => (1, 1),
            Some(_) if i == carbonyl => (2, 0),
            _ => (on.len().min(1), 0),
        };
        if (on.len(), double) != expected {
            return None;
        }
        let closes = ring.is_some_and(|(_, closes)| i == closes);
        if on.iter().any(is_ring_oxygen) != (closes || (ring.is_some() && i == carbonyl)) {
            return None;
        }
        // On the anomeric carbon, use the oxygen that is not in the ring.
        let oxygen = on.iter().find(|o| closes || !is_ring_oxygen(o));
        oxygens.push(oxygen.map(|o| o.id()));
    }
    let deoxy = oxygens.iter().filter(|o| o.is_none()).count();
    if !(3..=6).contains(&n) || deoxy > 1 || (deoxy == 1 && n < 5) {
        return None;
    }

    // Find the side, in the Fischer projection, of the oxygen on each chiral
    // carbon of the chain.
    let sides: Vec<Option<Side>> = (carbonyl + 1..n - 1)
        .filter_map(|i| {
            Some(side(
                mol,
                carbons[i],
                carbons[i - 1],
                carbons[i + 1],
                oxygens[i]?,
            ))
        })
        .collect();
    let last = sides.last().copied();
    let chirality = match last {
        None => Chirality::Achiral,
        Some(None) => Chirality::Unstated,
        Some(Some(Side::Right)) => Chirality::D,
        Some(Some(Side::Left)) => Chirality::L,
    };
    let kind = match carbonyl {
        0 => Carbonyl::Aldose,
        _ => Carbonyl::Ketose,
    };
    let form = match ring {
        None => RingForm::Open,
        // The number of carbons in the ring gives the form.
        Some((_, closes)) if closes - carbonyl == 3 => RingForm::Furanose,
        Some(_) => RingForm::Pyranose,
    };
    let anomer = ring.and_then(|(ring_oxygen, _)| {
        // In the Fischer projection of a ring, the ring oxygen is above the
        // anomeric carbon. In a ketose, carbon 1 is a horizontal substituent
        // of the anomeric carbon.
        let at = side(
            mol,
            carbons[carbonyl],
            ring_oxygen,
            carbons[carbonyl + 1],
            oxygens[carbonyl]?,
        )?;
        Some(if at == last?? {
            Anomer::Alpha
        } else {
            Anomer::Beta
        })
    });
    let deoxy_at = oxygens.iter().position(|o| o.is_none()).map(|i| i + 1);
    let sugar = name(kind, n, deoxy_at, &sides);
    Some(Monosaccharide {
        carbons,
        oxygens,
        carbonyl: kind,
        form,
        sugar,
        chirality,
        anomer,
    })
}

/// A side of the chain in a Fischer projection.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    Left,
    Right,
}

/// Returns the side of `x` at `centre` in a Fischer projection. The chain
/// is drawn vertically, with `above` over `centre` and `below` under it,
/// both pointing away from the viewer.
fn side(mol: &Molecule, centre: AtomId, above: AtomId, below: AtomId, x: AtomId) -> Option<Side> {
    let stated = mol.atom(centre).stereo()?;
    let known = [above, below, x].map(Neighbour::Atom);
    let fourth = stated
        .neighbours()
        .into_iter()
        .find(|neighbour| !known.contains(neighbour))?;
    // If `below`, `x` and the fourth neighbour are clockwise when viewed
    // from `above`, `x` is on the right.
    Some(
        match stated.winding_of([known[0], known[1], known[2], fourth])? {
            Winding::Clockwise => Side::Right,
            Winding::Anticlockwise => Side::Left,
        },
    )
}

/// Returns the sugar with oxygens on these `sides`, if every side is
/// specified. The L form of each sugar is the D form with every side
/// reversed.
fn name(
    carbonyl: Carbonyl,
    carbons: usize,
    deoxy: Option<usize>,
    sides: &[Option<Side>],
) -> Option<SugarName> {
    let sides: Vec<Side> = sides.iter().copied().collect::<Option<_>>()?;
    let mirrored = sides.last() == Some(&Side::Left);
    let pattern: String = sides
        .iter()
        .map(|&side| {
            if (side == Side::Right) != mirrored {
                'R'
            } else {
                'L'
            }
        })
        .collect();
    let table: &[(SugarName, &str)] = match carbonyl {
        Carbonyl::Aldose => &ALDOSES,
        Carbonyl::Ketose => &KETOSES,
    };
    let named = || {
        let found = table.iter().find(|(_, known)| *known == pattern);
        found.map(|&(sugar, _)| sugar)
    };
    match (deoxy, carbonyl) {
        (None, _) => named(),
        // The last carbon is not a stereocentre, so a deoxy sugar at that
        // carbon has the same pattern as its parent sugar.
        (Some(at), _) if at == carbons => match named()? {
            Galactose => Some(Fucose),
            Mannose => Some(Rhamnose),
            _ => None,
        },
        (Some(2), Carbonyl::Aldose) if pattern == "RR" => Some(Deoxyribose),
        _ => None,
    }
}
