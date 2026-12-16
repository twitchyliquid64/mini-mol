//! Everything the other crates can calculate about a molecule, as one
//! [`Json`] value: [`describe`].
//!
//! Atoms, bonds, rings and ring systems are identified by a zero-based
//! index, in the order of the SMILES string. Each part of the report that
//! refers to particular atoms lists them in a member named `atoms`, so that
//! a viewer can highlight them in the drawing.

use mm_algo::{
    RingNumbering, cip_labels, compound_class, functional_groups, is_meso, oxidation_states,
    partial_charges, ring_numberings,
};
use mm_bio::sequence::{CodonTable, NucleicKind};
use mm_bio::{
    Anomer, CCap, Carbonyl, Chain, Chirality, Classification, End, FattyAcid, HeadGroup, Lipid,
    Monosaccharide, NCap, Nucleotide, Residue, RingForm, Saccharide, SideChain, Sugar, Unit,
};
use mm_core::{
    AtomId, AtomMap, BondId, BondOrder, CheckedMolecule, Geometry, Huckel, Molecule, Neighbour,
    Ring, Winding,
};
use mm_descriptors::{Descriptors, Value};
use mm_draw::SvgStyle;
use mm_layout::{Layout, WedgeStyle};
use mm_parse::smiles::{self, Direction, Smiles};
use mm_react::{
    LeavingGroup, Reactant, ReactiveSite, acidity, alkenes, carbons, dienes, leaving_groups,
    reactive_sites, ring_closures, substituents,
};

use crate::Json;

/// Parses `input`, a SMILES string with an optional title after it, and
/// returns a full description of the molecule.
///
/// `input` can also be a V2000 Molfile. The report then describes the
/// SMILES that mini-mol writes for the molecule of the file, with the
/// title of the file, and `input` in the report is that SMILES. The atoms
/// are in the order of that SMILES, not the order of the file.
///
/// The return value is a JSON object. If `ok` is `true`, the other members
/// are the report. If `ok` is `false`, `error` gives the reason that
/// `input` could not be parsed, and the position of the error: for a
/// Molfile, its `line`.
///
/// `input` can also be a peptide, DNA or RNA sequence after the prefix
/// `peptide:`, `cyclo:`, `dna:` or `rna:`, such as `peptide:GSAK`. A title
/// can follow the sequence. The report then describes the SMILES of the
/// built molecule, in the same way as for a Molfile. An error in the
/// sequence has the same form as an error in SMILES, and its position
/// refers to the input.
///
/// `js/mini-mol.d.ts` declares the type of the report for JavaScript.
///
/// ```
/// let report = mm_wasm::describe("CCO ethanol").to_string();
/// assert!(report.starts_with(r#"{"ok":true,"input":"CCO ethanol","name":"ethanol","#));
///
/// let report = mm_wasm::describe("CC(C").to_string();
/// assert!(report.contains(r#""message":"branch not closed""#));
/// ```
pub fn describe(input: &str) -> Json {
    if crate::files::is_molfile(input) {
        return match crate::files::molfile_smiles(input) {
            Ok(written) => describe(&written),
            Err(report) => report,
        };
    }
    if let Some(sequence) = crate::sequence::Sequence::find(input) {
        return match sequence.smiles() {
            Ok(written) => describe(&written),
            Err(report) => report,
        };
    }
    let input = input.trim();
    match smiles::parse(input) {
        Ok(parsed) => report(input, &parsed),
        Err(e) => smiles_error(input, &e),
    }
}

/// Returns the report for `input` that could not be parsed as SMILES: `ok`
/// is `false`, and `error` gives the reason and the position of the error.
pub(crate) fn smiles_error(input: &str, e: &smiles::Error) -> Json {
    parse_error(input, e.kind.to_string(), e.offset, e.pointed(input))
}

/// Parses the first word of each line of `input` that is not empty as
/// SMILES. Text after the SMILES on a line, such as a name, is ignored.
///
/// # Errors
///
/// Returns the report of [`smiles_error`] for the first SMILES that
/// cannot be parsed, with the member `part` set to `part`.
pub(crate) fn smiles_lines(input: &str, part: &'static str) -> Result<Vec<CheckedMolecule>, Json> {
    input
        .lines()
        .filter_map(|line| line.split_whitespace().next())
        .map(|text| {
            smiles::molecule(text).map_err(|e| {
                let mut report = smiles_error(text, &e);
                report.push("part", part);
                report
            })
        })
        .collect()
}

/// Returns the report for an error that has no position in `input`: `ok`
/// is `false`, `error` has only a `message`, and `part` is `part`.
pub(crate) fn plain_error(input: &str, message: String, part: &'static str) -> Json {
    Json::object([
        ("ok", false.into()),
        ("input", input.into()),
        ("error", Json::object([("message", message.into())])),
        ("part", part.into()),
    ])
}

/// Returns the report for `input` that could not be parsed: `ok` is
/// `false`, and `error` gives the `message`, the position of the error as
/// a byte `offset` and as a column in characters, and the `pointed` form
/// of the error.
pub(crate) fn parse_error(input: &str, message: String, offset: usize, pointed: String) -> Json {
    let before = input.get(..offset).unwrap_or(input);
    Json::object([
        ("ok", false.into()),
        ("input", input.into()),
        (
            "error",
            Json::object([
                ("message", message.into()),
                ("offset", offset.into()),
                ("column", before.chars().count().into()),
                ("pointed", pointed.into()),
            ]),
        ),
    ])
}

/// Returns the indices of `atoms`.
fn ids<'a>(atoms: impl IntoIterator<Item = &'a AtomId>) -> Json {
    Json::array(atoms.into_iter().map(|id| id.index()))
}

/// Returns a label for an atom: its element symbol and its one-based
/// position in the SMILES, in the format that `mm` prints.
fn label(mol: &Molecule, id: AtomId) -> String {
    format!("{}#{}", mol.atom(id).symbol(), id.index() + 1)
}

fn report(input: &str, parsed: &Smiles) -> Json {
    let mol = parsed.molecule();
    let layout = mm_layout::layout(mol);
    // The drawing has no background, so the page background is visible
    // behind it.
    let style = SvgStyle {
        background: None,
        ..SvgStyle::default()
    };
    let class = mm_bio::classify(mol).expect("SMILES states or infers every hydrogen count");
    let numberings = ring_numberings(mol).expect("SMILES states or infers every hydrogen count");
    let named = Named::new(mol, &class, &numberings);
    let formula = mol.formula();
    let parts = parts(mol);
    let implicit: u32 = mol
        .atoms()
        .map(|a| u32::from(a.hydrogens.unwrap_or(0)))
        .sum();

    Json::object([
        ("ok", true.into()),
        ("input", input.into()),
        ("name", parsed.name().into()),
        ("smiles", smiles::write(mol).into()),
        (
            "canonical",
            smiles::write_canonical(
                mol.as_checked()
                    .expect("SMILES states or infers every hydrogen count"),
            )
            .into(),
        ),
        (
            "formula",
            Json::object([
                ("text", formula.to_string().into()),
                ("weight", formula.weight().into()),
                ("charge", formula.charge().into()),
                (
                    "elements",
                    Json::array(formula.iter().map(|(element, count)| {
                        Json::object([
                            ("symbol", element.symbol().into()),
                            ("name", element.name().into()),
                            ("count", count.into()),
                        ])
                    })),
                ),
            ]),
        ),
        (
            "counts",
            Json::object([
                ("atoms", mol.len().into()),
                ("implicitHydrogens", implicit.into()),
                ("bonds", mol.bonds().len().into()),
                ("rings", mol.rings().len().into()),
                ("ringSystems", mol.ring_systems().len().into()),
                (
                    "parts",
                    parts.values().iter().max().map_or(0, |n| n + 1).into(),
                ),
            ]),
        ),
        ("descriptors", descriptors(mol)),
        ("classification", classification(mol, &class)),
        ("groups", groups(mol)),
        ("reactivity", reactivity(mol)),
        ("atoms", atoms(parsed, &layout, &style, &parts, &named)),
        ("bonds", bonds(parsed, &layout)),
        ("stereo", stereo(parsed)),
        ("possibleStereo", possible_stereo(mol)),
        ("rings", Json::array(mol.rings().iter().map(ring))),
        ("ringSystems", ring_systems(mol, &named)),
        ("locants", named.json(mol)),
        (
            "drawing",
            Json::object([
                ("svg", mm_draw::svg_with(&layout, &style).into()),
                ("bondLength", style.bond_length.into()),
            ]),
        ),
    ])
}

/// Returns every descriptor of `mol` as one object, with the names that
/// [`Descriptors::entries`] gives them, in the same order. An unknown value
/// is `null`.
fn descriptors(mol: &Molecule) -> Json {
    let descriptors = Descriptors::new(mol).expect("SMILES states or infers every hydrogen count");
    let members = descriptors.entries().into_iter().map(|entry| {
        let value = match entry.value {
            Value::Integer(n) => Json::Int(n),
            Value::Real(x) => Json::Number(x),
            Value::Unknown => Json::Null,
        };
        (entry.name, value)
    });
    Json::Object(members.collect())
}

/// Returns the index of the connected component that contains each atom.
/// Components are numbered from 0 in the order of their first atoms.
fn parts(mol: &Molecule) -> AtomMap<usize> {
    let mut part = AtomMap::new(mol, usize::MAX);
    let mut next = 0;
    for start in mol.atoms() {
        if part[start.id()] != usize::MAX {
            continue;
        }
        part[start.id()] = next;
        let mut stack = vec![start];
        while let Some(atom) = stack.pop() {
            for beside in atom.neighbours() {
                if part[beside.id()] == usize::MAX {
                    part[beside.id()] = next;
                    stack.push(beside);
                }
            }
        }
        next += 1;
    }
    part
}

/// One set of names for some of the atoms of the molecule: the numbering of
/// a ring system from its parent ring, or the atom names of a residue or
/// nucleotide.
struct Numbering {
    /// `ring`, `residue` or `nucleotide`.
    kind: &'static str,
    /// The label that distinguishes this set from the others: `purine`,
    /// `pyridine(2)`, `S2`.
    name: String,
    /// The index of the ring system, if the set is the numbering of a ring.
    system: Option<usize>,
    /// Each atom with its short locant (`9` or `OG`) and its full locant
    /// (`purine.N9` or `S2.OG`).
    entries: Vec<(String, String, AtomId)>,
}

/// All the names of the atoms of a molecule.
struct Named {
    numberings: Vec<Numbering>,
}

impl Named {
    fn new(mol: &Molecule, class: &Classification, rings: &[RingNumbering]) -> Named {
        let mut numberings = match class {
            Classification::AminoAcid(residue) | Classification::AminoAcidResidue(residue) => {
                units("residue", std::slice::from_ref(residue))
            }
            Classification::Peptide(peptide) => units("residue", &peptide.units),
            Classification::NucleicAcid(found) => units("nucleotide", &found.units),
            Classification::Saccharide(_) | Classification::Lipid(_) | Classification::Other => {
                Vec::new()
            }
        };
        for (i, numbering) in rings.iter().enumerate() {
            // Rings with the same parent get a number to distinguish
            // them, as in `mm locate`: `pyridine(2)`.
            let alike = |other: &&RingNumbering| other.parent == numbering.parent;
            let name = if rings.iter().filter(alike).count() > 1 {
                let nth = rings[..=i].iter().filter(alike).count();
                format!("{}({nth})", numbering.parent)
            } else {
                numbering.parent.to_owned()
            };
            let entries = numbering.locants.iter().map(|(locant, id)| {
                let symbol = mol.atom(id).symbol();
                (locant.to_owned(), format!("{name}.{symbol}{locant}"), id)
            });
            numberings.push(Numbering {
                kind: "ring",
                entries: entries.collect(),
                name,
                system: Some(numbering.system.index()),
            });
        }
        Named { numberings }
    }

    /// Returns the full names of atom `id`.
    fn of(&self, id: AtomId) -> Vec<&str> {
        let entries = self.numberings.iter().flat_map(|n| &n.entries);
        entries
            .filter(|&&(_, _, atom)| atom == id)
            .map(|(_, full, _)| full.as_str())
            .collect()
    }

    fn json(&self, mol: &Molecule) -> Json {
        Json::array(self.numberings.iter().map(|numbering| {
            let entries = numbering.entries.iter().map(|(locant, full, id)| {
                Json::object([
                    ("locant", locant.as_str().into()),
                    ("name", full.as_str().into()),
                    ("atom", id.index().into()),
                    ("label", label(mol, *id).into()),
                ])
            });
            Json::object([
                ("kind", numbering.kind.into()),
                ("name", numbering.name.as_str().into()),
                ("ringSystem", numbering.system.into()),
                ("atoms", ids(numbering.entries.iter().map(|(_, _, id)| id))),
                ("entries", Json::array(entries)),
            ])
        }))
    }
}

/// Returns the atom names of each unit of a chain. The label of each set is
/// the letter and position of the unit: `S2`.
fn units<U: Unit>(kind: &'static str, units: &[U]) -> Vec<Numbering> {
    let numbered = units.iter().enumerate().map(|(i, unit)| {
        let name = format!("{}{}", unit.letter(), i + 1);
        let entries = unit.names().iter().map(|(atom, id)| {
            let atom = atom.to_string();
            let full = format!("{name}.{atom}");
            (atom, full, id)
        });
        Numbering {
            kind,
            entries: entries.collect(),
            name,
            system: None,
        }
    });
    numbered.collect()
}

fn atoms(
    parsed: &Smiles,
    layout: &Layout<'_>,
    style: &SvgStyle,
    parts: &AtomMap<usize>,
    named: &Named,
) -> Json {
    let mol = parsed.molecule();
    let charges = partial_charges(mol).expect("SMILES states or infers every hydrogen count");
    let oxidation = oxidation_states(mol).expect("SMILES states or infers every hydrogen count");
    let labels = cip_labels(mol).expect("SMILES states or infers every hydrogen count");
    let ranking = mol.canonical_ranking();
    Json::array(mol.atoms().map(|atom| {
        let id = atom.id();
        let element = atom.element();
        // The position in the layout. The `x` and `y` members below scale
        // it by the bond length and invert y, so y increases downwards.
        let at = layout.position(id);
        let chirality = parsed.chirality(id).map(|written| match written {
            smiles::Chirality::Anticlockwise => "@".to_owned(),
            smiles::Chirality::Clockwise => "@@".to_owned(),
            smiles::Chirality::Extended(text) => text.clone(),
        });
        Json::object([
            ("index", id.index().into()),
            ("label", label(mol, id).into()),
            ("symbol", atom.symbol().into()),
            ("element", element.map(mm_core::Element::name).into()),
            ("atomicNumber", atom.atomic_number().into()),
            (
                "atomicWeight",
                element.map(mm_core::Element::atomic_weight).into(),
            ),
            (
                "electronegativity",
                element.and_then(mm_core::Element::electronegativity).into(),
            ),
            ("charge", atom.charge.into()),
            ("partialCharge", hundredths(charges[id]).into()),
            ("oxidationState", oxidation[id].into()),
            ("isotope", atom.isotope.into()),
            ("hydrogens", atom.hydrogens.into()),
            ("degree", atom.degree().into()),
            ("bondSum", atom.bond_sum().into()),
            (
                "hybridisation",
                atom.hybridisation().map(|h| h.to_string()).into(),
            ),
            ("lonePairs", atom.lone_pairs().into()),
            (
                "orbitals",
                atom.valence_orbitals().map(|o| o.to_string()).into(),
            ),
            (
                "configuration",
                atom.electron_configuration().map(|c| c.to_string()).into(),
            ),
            ("aromatic", atom.is_stated_aromatic().into()),
            ("inRing", atom.is_in_ring().into()),
            ("rings", Json::array(atom.rings().map(|r| r.id().index()))),
            ("part", parts[id].into()),
            (
                "neighbours",
                Json::array(atom.neighbours().map(|n| n.id().index())),
            ),
            ("stereocentre", atom.stereo().is_some().into()),
            ("cip", labels.centre(id).map(|l| l.to_string()).into()),
            ("symmetryClass", ranking.class(id).into()),
            ("names", Json::array(named.of(id))),
            (
                "written",
                Json::object([
                    ("offset", parsed.offset(id).into()),
                    ("class", parsed.atom_class(id).into()),
                    ("chirality", chirality.into()),
                ]),
            ),
            ("x", (at.x * style.bond_length).into()),
            ("y", (-at.y * style.bond_length).into()),
        ])
    }))
}

fn bonds(parsed: &Smiles, layout: &Layout<'_>) -> Json {
    let mol = parsed.molecule();
    let labels = cip_labels(mol).expect("SMILES states or infers every hydrogen count");
    Json::array(mol.bonds().map(|bond| {
        let (a, b) = bond.atoms();
        let stereo = bond.stereo().map(|stereo| {
            let (beside_a, beside_b) = stereo.references();
            Json::object([
                ("geometry", geometry(stereo.geometry()).into()),
                ("cip", labels.bond(bond.id()).map(|l| l.to_string()).into()),
                ("references", ids([&beside_a, &beside_b])),
            ])
        });
        let wedge = layout.wedge(bond.id()).map(|wedge| {
            let style = match wedge.style {
                WedgeStyle::Solid => "solid",
                WedgeStyle::Hashed => "hashed",
            };
            Json::object([
                ("style", style.into()),
                ("narrow", wedge.narrow.index().into()),
            ])
        });
        let direction = parsed
            .direction(bond.id())
            .map(|direction| match direction {
                Direction::Up => "/",
                Direction::Down => "\\",
            });
        let closures = parsed.ring_closures().iter();
        let closure = closures.clone().find(|c| c.bond == bond.id());
        Json::object([
            ("index", bond.id().index().into()),
            ("atoms", ids([&a, &b])),
            (
                "label",
                format!(
                    "{}{}{}",
                    label(mol, a),
                    order_mark(bond.order()),
                    label(mol, b)
                )
                .into(),
            ),
            ("order", bond.order().valence().into()),
            ("aromatic", bond.is_stated_aromatic().into()),
            ("inRing", bond.is_in_ring().into()),
            (
                "ringSystem",
                bond.ring_system().map(|s| s.id().index()).into(),
            ),
            ("stereo", stereo.into()),
            ("wedge", wedge.into()),
            (
                "written",
                Json::object([
                    ("direction", direction.into()),
                    ("ringClosure", closure.map(|c| c.number).into()),
                ]),
            ),
        ])
    }))
}

fn order_mark(order: BondOrder) -> char {
    match order {
        BondOrder::Single => '–',
        BondOrder::Double => '=',
        BondOrder::Triple => '≡',
    }
}

fn geometry(geometry: Geometry) -> &'static str {
    match geometry {
        Geometry::Cis => "cis",
        Geometry::Trans => "trans",
    }
}

/// Returns the stereochemistry of the molecule: each tetrahedral centre,
/// each double bond with a cis or trans configuration, the number of stereo
/// marks in the SMILES that apply to neither, and whether the molecule is a
/// meso compound.
fn stereo(parsed: &Smiles) -> Json {
    let mol = parsed.molecule();
    let name = |id: AtomId| label(mol, id);
    let doubles: Vec<_> = mol.bonds().filter(|b| b.stereo().is_some()).collect();

    let centres = mol.stereocentres().iter().map(|centre| {
        let neighbours = centre.neighbours();
        let [from, rest @ ..] = neighbours.map(|n| match n {
            Neighbour::Atom(id) => name(id),
            Neighbour::Hydrogen => "H".to_owned(),
            Neighbour::LonePair => "lone pair".to_owned(),
        });
        let winding = match centre.winding() {
            Winding::Clockwise => "clockwise",
            Winding::Anticlockwise => "anticlockwise",
        };
        let mut atoms = vec![centre.centre()];
        atoms.extend(neighbours.iter().filter_map(|n| match n {
            Neighbour::Atom(id) => Some(*id),
            Neighbour::Hydrogen | Neighbour::LonePair => None,
        }));
        Json::object([
            ("centre", centre.centre().index().into()),
            ("label", name(centre.centre()).into()),
            // Each entry is an atom index, `H` for an implicit hydrogen, or
            // `lone pair`.
            (
                "neighbours",
                Json::array(neighbours.map(|n| match n {
                    Neighbour::Atom(id) => id.index().into(),
                    Neighbour::Hydrogen => Json::from("H"),
                    Neighbour::LonePair => Json::from("lone pair"),
                })),
            ),
            ("winding", winding.into()),
            (
                "text",
                format!("seen from {from}: {} run {winding}", rest.join(", ")).into(),
            ),
            ("atoms", ids(&atoms)),
        ])
    });

    let double_bonds = doubles.iter().map(|bond| {
        let (a, b) = bond.atoms();
        let stereo = bond.stereo().expect("kept for having one");
        let (beside_a, beside_b) = stereo.references();
        let geometry = geometry(stereo.geometry());
        Json::object([
            ("bond", bond.id().index().into()),
            ("label", format!("{}={}", name(a), name(b)).into()),
            ("references", ids([&beside_a, &beside_b])),
            ("geometry", geometry.into()),
            (
                "text",
                format!("{} and {} are {geometry}", name(beside_a), name(beside_b)).into(),
            ),
            ("atoms", ids([&beside_a, &a, &b, &beside_b])),
        ])
    });

    // Count the `@` marks on atoms that are not stereocentres, and the `/`
    // and `\` marks on bonds that are not next to a double bond with a
    // geometry.
    let on_stereo_bond = |id: AtomId| {
        doubles
            .iter()
            .any(|b| b.atoms().0 == id || b.atoms().1 == id)
    };
    let unused_atoms = mol
        .atoms()
        .filter(|a| parsed.chirality(a.id()).is_some() && a.stereo().is_none())
        .count();
    let unused_bonds = mol
        .bonds()
        .filter(|bond| {
            let (a, b) = bond.atoms();
            parsed.direction(bond.id()).is_some() && !on_stereo_bond(a) && !on_stereo_bond(b)
        })
        .count();

    Json::object([
        ("centres", Json::array(centres)),
        ("doubleBonds", Json::array(double_bonds)),
        ("marksNotInterpreted", (unused_atoms + unused_bonds).into()),
        (
            "meso",
            is_meso(mol)
                .expect("SMILES states or infers every hydrogen count")
                .into(),
        ),
    ])
}

/// Returns the atoms and double bonds that can have a configuration, each
/// with whether the SMILES states it. `atoms` lists the centres and the
/// ends of the double bonds that have no stated configuration.
fn possible_stereo(mol: &CheckedMolecule) -> Json {
    let possible = mol.possible_stereo();
    let centre_stated = |&centre: &AtomId| mol.atom(centre).stereo().is_some();
    let bond_stated = |&id: &BondId| mol.bond(id).stereo().is_some();
    let centres = possible.centres().iter().map(|centre| {
        Json::object([
            ("atom", centre.index().into()),
            ("label", label(mol, *centre).into()),
            ("stated", centre_stated(centre).into()),
        ])
    });
    let doubles = possible.bonds().iter().map(|id| {
        let (a, b) = mol.bond(*id).atoms();
        Json::object([
            ("bond", id.index().into()),
            (
                "label",
                format!("{}={}", label(mol, a), label(mol, b)).into(),
            ),
            ("stated", bond_stated(id).into()),
        ])
    });
    let mut unstated: Vec<AtomId> = possible
        .centres()
        .iter()
        .filter(|centre| !centre_stated(centre))
        .copied()
        .chain(
            possible
                .bonds()
                .iter()
                .filter(|id| !bond_stated(id))
                .flat_map(|id| <[AtomId; 2]>::from(mol.bond(*id).atoms())),
        )
        .collect();
    unstated.sort_unstable();
    Json::object([
        ("centres", Json::array(centres)),
        ("doubleBonds", Json::array(doubles)),
        ("atoms", ids(&unstated)),
    ])
}

fn huckel(huckel: Huckel) -> &'static str {
    match huckel {
        Huckel::Aromatic => "aromatic",
        Huckel::NotAromatic => "not aromatic",
        Huckel::Unknown => "unknown",
    }
}

fn ring(ring: &Ring) -> Json {
    Json::object([
        ("index", ring.id().index().into()),
        ("size", ring.len().into()),
        ("atoms", ids(ring.atoms())),
        ("bonds", Json::array(ring.bonds().iter().map(|b| b.index()))),
        ("ringSystem", ring.system().index().into()),
        ("writtenAromatic", ring.is_stated_aromatic().into()),
        ("huckel", huckel(ring.huckel()).into()),
        ("piElectrons", ring.pi_electrons().into()),
        ("aromaticity", ring.aromaticity_description().into()),
    ])
}

fn ring_systems(mol: &Molecule, named: &Named) -> Json {
    Json::array(mol.ring_systems().iter().map(|system| {
        let index = system.id().index();
        let numbered = named.numberings.iter().find(|n| n.system == Some(index));
        Json::object([
            ("index", index.into()),
            ("atoms", ids(system.atoms())),
            (
                "bonds",
                Json::array(system.bonds().iter().map(|b| b.index())),
            ),
            (
                "rings",
                Json::array(system.rings().iter().map(|r| r.index())),
            ),
            ("huckel", huckel(system.huckel()).into()),
            ("piElectrons", system.pi_electrons().into()),
            // The parent that gives the numbering, if there is one.
            ("numberedAs", numbered.map(|n| n.name.as_str()).into()),
        ])
    }))
}

/// Returns the facts about the molecule that the rules of reactions use:
/// the atoms that are likely to react as nucleophiles and as electrophiles,
/// the acids and bases, the leaving groups, the environment of each carbon,
/// the π bonds, the substituents of aromatic rings and the rings that the
/// molecule can close.
fn reactivity(mol: &CheckedMolecule) -> Json {
    let reactant = Reactant::new(mol);
    let found = reactive_sites(&reactant);
    let sites = |sites: &[ReactiveSite]| {
        Json::array(sites.iter().map(|site| {
            Json::object([
                ("atom", site.atom.index().into()),
                ("kind", site.kind.name().into()),
                ("score", hundredths(site.score).into()),
                ("hardness", site.hardness.name().into()),
            ])
        }))
    };
    let acidity = acidity(&reactant);
    let acids = acidity.acids().iter().map(|acid| {
        Json::object([
            ("atom", acid.atom().index().into()),
            ("class", acid.class().name().into()),
            ("pka", acid.pka().value().into()),
            ("source", acid.source().into()),
        ])
    });
    let bases = acidity.bases().iter().map(|base| {
        Json::object([
            ("atom", base.atom().index().into()),
            ("class", base.class().name().into()),
            ("conjugateAcid", base.conjugate_acid().value().into()),
            ("source", base.source().into()),
        ])
    });
    let carbons = carbons(&reactant);
    let carbons = mol.atoms().filter_map(|atom| {
        carbons[atom.id()].map(|carbon| {
            let saturated = carbon.saturated();
            Json::object([
                ("atom", atom.id().index().into()),
                ("class", carbon.name().into()),
                (
                    "substitution",
                    saturated.map(|s| s.substitution.name()).into(),
                ),
                (
                    "adjacent",
                    Json::array(saturated.into_iter().flat_map(|s| s.adjacent.names())),
                ),
                ("bridgehead", saturated.is_some_and(|s| s.bridgehead).into()),
            ])
        })
    });
    Json::object([
        ("nucleophiles", sites(&found.nucleophiles)),
        ("electrophiles", sites(&found.electrophiles)),
        ("unscored", ids(&found.unscored)),
        ("acids", Json::array(acids)),
        ("bases", Json::array(bases)),
        (
            "leavingGroups",
            Json::array(leaving_groups(&reactant).iter().map(leaving_group)),
        ),
        ("carbons", Json::array(carbons)),
        ("piBonds", pi_bonds(mol, &reactant)),
        (
            "aromaticSubstituents",
            Json::array(substituents(&reactant).iter().map(|found| {
                Json::object([
                    ("ringAtom", found.ring_atom.index().into()),
                    ("atom", found.atom.index().into()),
                    ("atoms", ids([&found.ring_atom, &found.atom])),
                    ("effect", found.effect.name().into()),
                    ("directs", found.directs.name().into()),
                ])
            })),
        ),
        (
            "ringClosures",
            Json::array(ring_closures(&reactant, &found).iter().map(|closure| {
                Json::object([
                    ("nucleophile", closure.nucleophile.index().into()),
                    ("electrophile", closure.electrophile.index().into()),
                    ("atoms", ids([&closure.nucleophile, &closure.electrophile])),
                    ("size", closure.size.into()),
                    ("mode", closure.to_string().into()),
                    ("favoured", closure.favoured.into()),
                ])
            })),
        ),
    ])
}

/// Returns the C=C bonds that are not in an aromatic ring, and the
/// conjugated dienes.
fn pi_bonds(mol: &Molecule, reactant: &Reactant) -> Json {
    let alkenes = alkenes(reactant).into_iter().map(|alkene| {
        let (a, b) = mol.bond(alkene.bond).atoms();
        Json::object([
            ("bond", alkene.bond.index().into()),
            ("atoms", ids([&a, &b])),
            (
                "label",
                format!("{}={}", label(mol, a), label(mol, b)).into(),
            ),
            ("substitution", alkene.substitution.name().into()),
            ("polarity", alkene.polarity.name().into()),
        ])
    });
    let dienes = dienes(reactant).into_iter().map(|diene| {
        Json::object([
            ("atoms", ids(&diene.atoms)),
            ("sCis", diene.s_cis.name().into()),
        ])
    });
    Json::object([
        ("alkenes", Json::array(alkenes)),
        ("dienes", Json::array(dienes)),
    ])
}

/// Returns a leaving group with its β carbons.
fn leaving_group(group: &LeavingGroup) -> Json {
    let beta = group.beta.iter().map(|beta| {
        Json::object([
            ("atom", beta.atom.index().into()),
            ("hydrogens", beta.hydrogens.get().into()),
            ("alkene", beta.alkene.name().into()),
            ("antiHydrogen", beta.anti_hydrogen.name().into()),
        ])
    });
    Json::object([
        ("atom", group.atom.index().into()),
        ("carbon", group.carbon.index().into()),
        ("bond", group.bond.index().into()),
        ("kind", group.kind.name().into()),
        ("activation", group.activation.name().into()),
        ("conjugateAcid", group.conjugate_acid.value().into()),
        ("beta", Json::array(beta)),
    ])
}

/// Rounds `value` to two decimal places. More decimal places have no
/// meaning for a score or a partial charge.
fn hundredths(value: f64) -> f64 {
    (value * 100.0).round() / 100.0
}

fn groups(mol: &Molecule) -> Json {
    Json::array(
        functional_groups(mol)
            .expect("SMILES states or infers every hydrogen count")
            .iter()
            .map(|group| {
                Json::object([
                    ("kind", group.kind.name().into()),
                    ("atoms", ids(&group.atoms)),
                ])
            }),
    )
}

/// Returns the classification of the molecule. `kind` is one of a fixed set
/// of strings for code to match on. `summary` is a description for a
/// person. The other members depend on the kind.
fn classification(mol: &Molecule, class: &Classification) -> Json {
    let of = |kind: &str, summary: String| {
        Json::object([("kind", kind.into()), ("summary", summary.into())])
    };
    match class {
        Classification::AminoAcid(found) => {
            let mut out = of("amino acid", "amino acid".to_owned());
            out.push("is", residue_name(found));
            out.push("residue", residue(found));
            out.push("atoms", ids(&residue_atoms(found)));
            out
        }
        Classification::AminoAcidResidue(found) => {
            let mut out = of("amino acid residue", "amino acid residue".to_owned());
            out.push("is", residue_name(found));
            out.push("residue", residue(found));
            out.push("atoms", ids(&residue_atoms(found)));
            out
        }
        Classification::Peptide(peptide) => {
            let ring = if peptide.cyclic { "cyclic " } else { "" };
            let mut out = of(
                "peptide",
                format!("{ring}peptide, {} residues", peptide.len()),
            );
            out.push("sequence", peptide.sequence().to_string());
            out.push("helm", peptide.helm());
            out.push("cyclic", peptide.cyclic);
            out.push("residues", Json::array(peptide.units.iter().map(residue)));
            let atoms: Vec<AtomId> = peptide.units.iter().flat_map(residue_atoms).collect();
            out.push("atoms", ids(&atoms));
            out
        }
        Classification::NucleicAcid(found) => nucleic_acid(found),
        Classification::Saccharide(sugar) => saccharide(sugar),
        Classification::Lipid(Lipid::FattyAcid(acid)) => {
            let mut out = of("fatty acid", "fatty acid".to_owned());
            out.push("is", chain_name(acid));
            out.push("chains", Json::array([fatty_acid(acid)]));
            out.push("atoms", ids(&acid.carbons));
            out
        }
        Classification::Lipid(Lipid::Glyceride(found)) => {
            let mut out = of("glyceride", found.name().to_owned());
            out.push("glycerol", ids(&found.glycerol));
            out.push("chains", Json::array(found.chains.iter().map(fatty_acid)));
            out.push("atoms", ids(&found.glycerol));
            out
        }
        Classification::Lipid(Lipid::Phospholipid(found)) => {
            let head = match found.head {
                HeadGroup::None => "none",
                HeadGroup::Choline => "choline",
                HeadGroup::Ethanolamine => "ethanolamine",
                HeadGroup::Serine => "serine",
                HeadGroup::Glycerol => "glycerol",
                HeadGroup::Inositol => "inositol",
                HeadGroup::Other => "other",
            };
            let mut out = of("phospholipid", "phospholipid".to_owned());
            out.push("is", found.name());
            out.push("head", head);
            out.push("glycerol", ids(&found.glycerol));
            out.push("phosphorus", found.phosphorus.index());
            out.push("chains", Json::array(found.chains.iter().map(fatty_acid)));
            let mut atoms = found.glycerol.to_vec();
            atoms.push(found.phosphorus);
            out.push("atoms", ids(&atoms));
            out
        }
        Classification::Lipid(Lipid::Steroid(found)) => {
            let mut out = of("steroid", "steroid".to_owned());
            out.push("atoms", ids(&found.nucleus));
            out
        }
        Classification::Other => {
            let class = compound_class(
                mol,
                &functional_groups(mol).expect("SMILES states or infers every hydrogen count"),
            );
            let mut out = of("other", class.unwrap_or("other").to_owned());
            // The class from the functional groups (for example alcohol).
            out.push("class", class);
            out
        }
    }
}

fn hand(chirality: Chirality) -> &'static str {
    match chirality {
        Chirality::L => "L",
        Chirality::D => "D",
        Chirality::Unstated => "unstated",
        Chirality::Achiral => "achiral",
    }
}

fn end(end: End<&'static str>) -> &'static str {
    match end {
        End::Free => "free",
        End::Open => "open",
        End::Peptide => "peptide bond",
        End::Capped(cap) => cap,
        End::Other => "other",
    }
}

/// Returns the name of the modified form of a residue: `N-methylalanine`,
/// `phosphoserine`.
fn form(residue: &Residue) -> String {
    let methyl = if residue.n_methyl { "N-methyl" } else { "" };
    let name = residue.kind.map_or("residue", SideChain::name);
    format!("{methyl}{name}")
}

/// Returns the full name of a residue, in the format that `mm classify`
/// prints: `D-phosphoserine, a form of serine (Ser, S)`.
fn residue_name(residue: &Residue) -> String {
    let hand = match residue.chirality {
        Chirality::L => "L-",
        Chirality::D => "D-",
        Chirality::Unstated | Chirality::Achiral => "",
    };
    if let Some(SideChain::Noncanonical(noncanonical)) = residue.kind {
        return format!(
            "{hand}{} ({}), not one of the twenty",
            form(residue),
            noncanonical.code()
        );
    }
    match residue.amino_acid() {
        Some(acid) if residue.variant().is_some() || residue.n_methyl => format!(
            "{hand}{}, a form of {} ({}, {})",
            form(residue),
            acid.name(),
            acid.code(),
            acid.letter()
        ),
        Some(acid) => format!("{hand}{} ({}, {})", acid.name(), acid.code(), acid.letter()),
        None => "not one of the twenty".to_owned(),
    }
}

/// Returns the backbone, the named atoms and the side chain of a residue.
fn residue_atoms(residue: &Residue) -> Vec<AtomId> {
    let mut atoms = vec![residue.nitrogen, residue.alpha, residue.carbonyl];
    atoms.extend(residue.names().iter().map(|(_, id)| id));
    atoms.extend(&residue.side_chain);
    atoms.sort();
    atoms.dedup();
    atoms
}

fn residue(residue: &Residue) -> Json {
    let amino_acid = residue.amino_acid().map(|acid| {
        Json::object([
            ("name", acid.name().into()),
            ("code", acid.code().into()),
            ("letter", acid.letter().into()),
        ])
    });
    let noncanonical = match residue.kind {
        Some(SideChain::Noncanonical(noncanonical)) => Some(Json::object([
            ("name", noncanonical.name().into()),
            ("code", noncanonical.code().into()),
            (
                "parent",
                noncanonical.parent().map(|acid| acid.name()).into(),
            ),
        ])),
        _ => None,
    };
    Json::object([
        ("letter", residue.letter().into()),
        ("name", residue_name(residue).into()),
        ("form", form(residue).into()),
        ("aminoAcid", amino_acid.into()),
        ("variant", residue.variant().map(|v| v.name()).into()),
        ("noncanonical", noncanonical.into()),
        ("chirality", hand(residue.chirality).into()),
        ("nEnd", end(residue.n_end.map(NCap::name)).into()),
        ("cEnd", end(residue.c_end.map(CCap::name)).into()),
        ("nMethyl", residue.n_methyl.into()),
        ("modified", residue.is_modified().into()),
        ("capped", residue.is_capped().into()),
        ("sideChainCharge", residue.side_chain_charge.into()),
        ("nitrogen", residue.nitrogen.index().into()),
        ("alpha", residue.alpha.index().into()),
        ("carbonyl", residue.carbonyl.index().into()),
        ("sideChain", ids(&residue.side_chain)),
        ("atoms", ids(&residue_atoms(residue))),
    ])
}

fn nucleotide(nucleotide: &Nucleotide) -> Json {
    let sugar = match nucleotide.sugar {
        Sugar::Ribose => "ribose",
        Sugar::Deoxyribose => "deoxyribose",
    };
    let mut atoms: Vec<AtomId> = nucleotide.names().iter().map(|(_, id)| id).collect();
    atoms.extend(&nucleotide.base_atoms);
    atoms.sort();
    atoms.dedup();
    Json::object([
        ("letter", nucleotide.letter().into()),
        ("base", nucleotide.base.map(|base| base.name()).into()),
        ("sugar", sugar.into()),
        ("anomeric", nucleotide.anomeric.index().into()),
        ("baseAtoms", ids(&nucleotide.base_atoms)),
        ("atoms", ids(&atoms)),
    ])
}

fn nucleic_acid(found: &Chain<Nucleotide>) -> Json {
    let kind = match found.kind() {
        NucleicKind::Dna => "DNA",
        NucleicKind::Rna => "RNA",
    };
    let n = found.len();
    let ring = if found.cyclic { "cyclic " } else { "" };
    let s = if n == 1 { "" } else { "s" };
    let sequence = found.sequence();
    let units: Vec<Json> = found.units.iter().map(nucleotide).collect();
    let atoms: Vec<AtomId> = found
        .units
        .iter()
        .flat_map(|unit| unit.names().iter().map(|(_, id)| id))
        .collect();
    // The translation with the standard genetic code, from the first base.
    let translation = (n >= 3).then(|| sequence.translate(&CodonTable::STANDARD).to_string());
    Json::object([
        ("kind", "nucleic acid".into()),
        ("summary", format!("{ring}{kind}, {n} nucleotide{s}").into()),
        ("type", kind.into()),
        ("sequence", sequence.to_string().into()),
        ("cyclic", found.cyclic.into()),
        ("complement", sequence.complement().to_string().into()),
        (
            "reverseComplement",
            sequence.reverse_complement().to_string().into(),
        ),
        ("rna", sequence.to_rna().to_string().into()),
        ("translation", translation.into()),
        ("nucleotides", units.into()),
        ("atoms", ids(&atoms)),
    ])
}

fn monosaccharide(unit: &Monosaccharide) -> Json {
    let carbonyl = match unit.carbonyl {
        Carbonyl::Aldose => "aldose",
        Carbonyl::Ketose => "ketose",
    };
    let form = match unit.form {
        RingForm::Open => "open",
        RingForm::Furanose => "furanose",
        RingForm::Pyranose => "pyranose",
    };
    let anomer = unit.anomer.map(|anomer| match anomer {
        Anomer::Alpha => "α",
        Anomer::Beta => "β",
    });
    Json::object([
        ("name", unit.name().into()),
        ("class", unit.class().into()),
        ("sugar", unit.sugar.map(|sugar| sugar.name()).into()),
        ("carbonyl", carbonyl.into()),
        ("form", form.into()),
        ("chirality", hand(unit.chirality).into()),
        ("anomer", anomer.into()),
        ("deoxy", unit.deoxy().into()),
        ("carbons", ids(&unit.carbons)),
        (
            "oxygens",
            Json::array(unit.oxygens.iter().map(|o| o.map(|id| id.index()))),
        ),
        ("anomeric", unit.anomeric().index().into()),
        ("atoms", ids(&unit.atoms())),
    ])
}

fn saccharide(sugar: &Saccharide) -> Json {
    let summary = match sugar.units.len() {
        1 => "monosaccharide".to_owned(),
        2 => "disaccharide".to_owned(),
        3 => "trisaccharide".to_owned(),
        n => format!("oligosaccharide, {n} units"),
    };
    let links = sugar.links.iter().map(|link| {
        let from = &sugar.units[link.from];
        let anomeric = from.anomeric();
        let carbon = from.carbons.iter().take_while(|&&c| c != anomeric).count() + 1;
        let to = sugar.units[link.to].carbons[link.position - 1];
        Json::object([
            ("from", link.from.into()),
            ("fromCarbon", carbon.into()),
            ("to", link.to.into()),
            ("toCarbon", link.position.into()),
            ("oxygen", link.oxygen.index().into()),
            (
                "text",
                format!(
                    "{} C{carbon} to {} C{}",
                    link.from + 1,
                    link.to + 1,
                    link.position
                )
                .into(),
            ),
            ("atoms", ids([&anomeric, &link.oxygen, &to])),
        ])
    });
    let mut out = Json::object([("kind", "saccharide".into()), ("summary", summary.into())]);
    if let [unit] = &sugar.units[..] {
        let class = match unit.sugar {
            Some(_) => format!(" ({})", unit.class()),
            None => String::new(),
        };
        out.push("is", format!("{}{class}", unit.name()));
    }
    out.push("units", Json::array(sugar.units.iter().map(monosaccharide)));
    out.push("links", Json::array(links));
    out.push("atoms", ids(&sugar.atoms()));
    out
}

/// Returns the name and the shorthand of a fatty acid: `oleic acid, 18:1
/// (9Z)`.
fn chain_name(acid: &FattyAcid) -> String {
    match acid.name() {
        Some(name) => format!("{name}, {}", acid.shorthand()),
        None => acid.shorthand(),
    }
}

fn fatty_acid(acid: &FattyAcid) -> Json {
    let double_bonds = acid.double_bonds.iter().map(|double| {
        Json::object([
            ("position", double.position.into()),
            ("geometry", double.geometry.map(geometry).into()),
        ])
    });
    Json::object([
        ("name", acid.name().into()),
        ("shorthand", acid.shorthand().into()),
        ("text", chain_name(acid).into()),
        ("carbons", ids(&acid.carbons)),
        ("doubleBonds", Json::array(double_bonds)),
        ("atoms", ids(&acid.carbons)),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Asserts that the report for `input` contains `piece`.
    fn has(input: &str, piece: &str) {
        let report = describe(input).to_string();
        assert!(report.contains(piece), "{input}: no {piece} in\n{report}");
    }

    #[test]
    fn the_report_gives_the_input_name_formula_and_counts() {
        let input = "Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine";
        has(
            input,
            r#""name":"caffeine","smiles":"Cn1cnc2c1c(=O)n(C)c(=O)n2C""#,
        );
        has(input, r#""text":"C8H10N4O2""#);
        has(
            input,
            r#""counts":{"atoms":14,"implicitHydrogens":10,"bonds":15,"rings":2,"ringSystems":1,"parts":1}"#,
        );
        has("[Na+].[Cl-]", r#""parts":2"#);
        has("[NH4+]", r#""charge":1,"elements""#);
        has("  CCO  ", r#""input":"CCO","name":null"#);
    }

    #[test]
    fn descriptors_are_one_object() {
        has(
            "CCO",
            r#""descriptors":{"molecular_weight":46.069,"exact_mass":46.041864812,"heavy_atoms":3,"#,
        );
        has("CCO", r#""hbond_donors":1,"#);
        has("[2000C]", r#""molecular_weight":null,"#);
    }

    #[test]
    fn atoms_have_their_names_and_places() {
        // Caffeine's N7 is the second atom written.
        let input = "Cn1cnc2c1c(=O)n(C)c(=O)n2C";
        has(
            input,
            r#""index":1,"label":"N#2","symbol":"N","element":"nitrogen""#,
        );
        has(input, r#""names":["purine.N7"]"#);
        has(input, r#""numberedAs":"purine""#);
        has(
            input,
            r#"{"locant":"7","name":"purine.N7","atom":1,"label":"N#2"}"#,
        );
        // In Gly-Ser, the oxygen of the serine side chain has the name
        // S2.OG.
        has(
            "NCC(=O)N[C@@H](CO)C(=O)O",
            r#"{"locant":"OG","name":"S2.OG","atom":7,"label":"O#8"}"#,
        );
        // Two identical rings get different names.
        has("n1ccccc1c1ccccn1", r#""name":"pyridine(2).N1""#);
        // Tryptophan has residue names and ring names.
        has(
            "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O",
            r#""names":["W1.NE1","indole.N1"]"#,
        );
    }

    #[test]
    fn stereo_has_the_text_that_mm_prints() {
        let input = "C/C=C/[C@@H](O)Cl";
        has(
            input,
            r#""text":"seen from C#3: O#5, Cl#6, H run clockwise""#,
        );
        has(input, r#""neighbours":[2,4,5,"H"],"winding":"clockwise""#);
        has(input, r#""text":"C#1 and C#4 are trans""#);
        has(input, r#""chirality":"@@""#);
        has("F/C=CF", r#""marksNotInterpreted":1"#);
    }

    #[test]
    fn gives_the_canonical_smiles_and_the_symmetry() {
        has("OCC", r#""smiles":"OCC","canonical":"CCO""#);
        // The two methyls of isopropanol are one class.
        let report = describe("CC(C)O").to_string();
        assert_eq!(report.matches(r#""symmetryClass":0,"#).count(), 2);
    }

    #[test]
    fn the_report_lists_possible_stereo() {
        has(
            "CC(O)CC",
            r#""possibleStereo":{"centres":[{"atom":1,"label":"C#2","stated":false}],"doubleBonds":[],"atoms":[1]}"#,
        );
        has(
            "C/C=C/C",
            r#""doubleBonds":[{"bond":1,"label":"C#2=C#3","stated":true}],"atoms":[]"#,
        );
    }

    #[test]
    fn classifies_each_kind() {
        has(
            "N[C@@H](C)C(=O)O",
            r#""kind":"amino acid","summary":"amino acid","is":"L-alanine (Ala, A)""#,
        );
        has(
            "CC(=O)NCC(=O)N[C@@H](COP(=O)(O)O)C(=O)N(C)[C@@H](C)C(=O)N",
            r#""kind":"peptide","summary":"peptide, 3 residues","sequence":"GSA","helm":"PEPTIDE1{[ac].G.[Ser_PO3H2].[meA].[am]}$$$$V2.0","cyclic":false"#,
        );
        has(
            "OCC1OC(n2cc(C)c(=O)[nH]c2=O)CC1OP(=O)(O)OCC1OC(n2cnc3c(N)ncnc23)CC1O",
            r#""summary":"DNA, 2 nucleotides","type":"DNA","sequence":"TA","cyclic":false,"complement":"AT","reverseComplement":"TA","rna":"UA","translation":null"#,
        );
        has(
            "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)O",
            r#""summary":"monosaccharide","is":"α-D-glucopyranose (aldohexose)""#,
        );
        has(
            "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@]2([C@H]([C@@H]([C@H](O2)CO)O)O)CO)O)O)O)O",
            r#""text":"1 C1 to 2 C2""#,
        );
        has(
            r"CCCCCCCC/C=C\CCCCCCCC(=O)O",
            r#""kind":"fatty acid","summary":"fatty acid","is":"oleic acid, 18:1 (9Z)""#,
        );
        has(
            "CCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCC",
            r#""kind":"phospholipid","summary":"phospholipid","is":"phosphatidylcholine","head":"choline""#,
        );
        has(
            "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C",
            r#""kind":"steroid""#,
        );
        has(
            "OCC(O)CO",
            r#""classification":{"kind":"other","summary":"triol","class":"triol"}"#,
        );
        has("O", r#""kind":"other","summary":"other","class":null"#);
        has(
            "CC(C)O",
            r#""groups":[{"kind":"secondary alcohol","atoms":[1,3]}]"#,
        );
        has("CCBr", r#""partialCharge":-0.09"#);
    }

    #[test]
    fn the_report_gives_the_reactivity() {
        has(
            "CCBr",
            r#""reactivity":{"nucleophiles":[],"electrophiles":[{"atom":1,"kind":"leaving group","score":0.5,"hardness":"soft"}],"unscored":[],"#,
        );
        has(
            "CCBr",
            r#""leavingGroups":[{"atom":2,"carbon":1,"bond":1,"kind":"bromide","activation":"as written","conjugateAcid":-9,"beta":[{"atom":0,"hydrogens":3,"alkene":"unsubstituted","antiHydrogen":"present"}]}]"#,
        );
        has(
            "CCBr",
            r#""carbons":[{"atom":0,"class":"saturated","substitution":"primary","adjacent":[],"bridgehead":false},{"atom":1,"class":"saturated","substitution":"primary","adjacent":["α to a heteroatom"],"bridgehead":false}]"#,
        );
        has(
            "CC(=O)O",
            r#"{"atom":3,"class":"carboxylic acid","pka":4.76,"source":"#,
        );
        has(
            "CC(=O)O",
            r#""bases":[{"atom":2,"class":"carboxylic acid C=O","conjugateAcid":"#,
        );
        has(
            "C=CC",
            r#"{"atom":0,"class":"vinylic","substitution":null,"adjacent":[],"bridgehead":false}"#,
        );
    }

    #[test]
    fn the_report_gives_the_pi_bonds() {
        has(
            "C=CC(C)=O",
            r#""alkenes":[{"bond":0,"atoms":[0,1],"label":"C#1=C#2","substitution":"monosubstituted","polarity":"electron-poor"}]"#,
        );
        // Isoprene can turn to s-cis, and cyclopentadiene is held s-cis.
        has(
            "CC(=C)C=C",
            r#""dienes":[{"atoms":[2,1,3,4],"sCis":"can turn to s-cis"}]"#,
        );
        has(
            "C1=CCC=C1",
            r#""dienes":[{"atoms":[1,0,4,3],"sCis":"locked s-cis"}]"#,
        );
        has("CCO", r#""piBonds":{"alkenes":[],"dienes":[]}"#);
    }

    #[test]
    fn the_report_gives_the_aromatic_substituents() {
        has(
            "COc1ccccc1",
            r#""aromaticSubstituents":[{"ringAtom":2,"atom":1,"atoms":[2,1],"effect":"moderately activating","directs":"ortho, para"}]"#,
        );
        has(
            "c1ccccc1[N+](=O)[O-]",
            r#""effect":"strongly deactivating","directs":"meta""#,
        );
    }

    #[test]
    fn the_report_gives_the_ring_closures() {
        has(
            "OCCCCBr",
            r#""ringClosures":[{"nucleophile":0,"electrophile":4,"atoms":[0,4],"size":5,"mode":"5-exo-tet","favoured":true}]"#,
        );
        // The oxygen of an enone does not close a ring onto its own β
        // carbon. An alcohol three atoms away closes a 5-endo-trig ring.
        has("C=CC(C)=O", r#""ringClosures":[]"#);
        has(
            "OCCC(=C)C(C)=O",
            r#"{"nucleophile":0,"electrophile":4,"atoms":[0,4],"size":5,"mode":"5-endo-trig","favoured":false}"#,
        );
    }

    #[test]
    fn atoms_have_an_oxidation_state() {
        let report = describe("CC(=O)O").to_string();
        let states: Vec<&str> = report
            .match_indices(r#""oxidationState":"#)
            .map(|(at, key)| {
                let rest = &report[at + key.len()..];
                &rest[..rest.find(',').unwrap()]
            })
            .collect();
        assert_eq!(states, ["-3", "3", "-2", "-2"]);
    }

    #[test]
    fn the_stereo_says_whether_the_molecule_is_meso() {
        has(
            "O=C(O)[C@H](O)[C@H](O)C(=O)O",
            r#""marksNotInterpreted":0,"meso":true"#,
        );
        has("O=C(O)[C@H](O)[C@@H](O)C(=O)O", r#""meso":false"#);
        has("O=C(O)C(O)C(O)C(=O)O", r#""meso":false"#);
    }

    #[test]
    fn draws_the_molecule_with_its_atoms_where_they_are_listed() {
        let report = describe("CCO").to_string();
        assert!(report.contains(r#""svg":"<svg "#), "{report}");
        // There is no background, and the bond length is in image units.
        assert!(!report.contains("<rect"), "{report}");
        assert!(report.contains(r#""bondLength":36"#), "{report}");
    }

    #[test]
    fn describes_a_molfile_as_its_smiles_with_its_title() {
        let alanine = mm_parse::smiles::parse("C[C@H](N)C(=O)O")
            .unwrap()
            .into_molecule();
        let header = mm_parse::molfile::Header {
            title: "alanine",
            comment: "",
        };
        let text = mm_parse::molfile::write(&alanine, header).unwrap();
        let report = describe(&text).to_string();
        assert!(report.starts_with(r#"{"ok":true,"input":""#), "{report}");
        assert!(report.contains(r#" alanine","name":"alanine""#), "{report}");
    }

    #[test]
    fn a_molfile_error_gives_the_line() {
        let alanine = mm_parse::smiles::parse("CC(N)C(=O)O")
            .unwrap()
            .into_molecule();
        let header = mm_parse::molfile::Header {
            title: "alanine",
            comment: "",
        };
        let text = mm_parse::molfile::write(&alanine, header)
            .unwrap()
            .replace("V2000", "V3000");
        let report = describe(&text).to_string();
        assert!(report.starts_with(r#"{"ok":false"#), "{report}");
        assert!(report.contains(r#""line":"#), "{report}");
    }

    #[test]
    fn a_smiles_error_gives_the_offset_and_a_pointer() {
        assert_eq!(
            describe("CC(C").to_string(),
            r#"{"ok":false,"input":"CC(C","error":{"message":"branch not closed","offset":2,"column":2,"pointed":"branch not closed\n  CC(C\n    ^"}}"#
        );
    }
}
