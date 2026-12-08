// What mini-mol.js gives, and the shape of a report.
//
// Atoms, bonds, rings and ring systems are named by index, from 0: an
// atom's is its place in the order the SMILES writes them. An atom's
// `label` is how `mm` writes it, its element and its place from 1: `N#2`.
// Wherever part of a report is about some atoms it lists them as `atoms`.

export function load(
  source?: string | URL | Response | Promise<Response> | BufferSource | WebAssembly.Module,
): Promise<MiniMol>;

export class MiniMol {
  /**
   * Everything about the molecule `input` writes: `CCO ethanol`. The
   * input can also be the text of a V2000 Molfile.
   */
  describe(input: string): Report;
  /**
   * A V2000 Molfile of the molecule `input` writes, in 2D, with the
   * coordinates of the drawing of `describe`.
   */
  molfile(input: string): string;
  /**
   * The matches of the SMARTS `pattern` in the molecule of `input`. With `all`, every map from the pattern's atoms to the
   * molecule's, not one for each set of atoms. With `stereo`, the
   * chirality and double bond geometry of the pattern are tested.
   */
  find(pattern: string, input: string, options?: { all?: boolean; stereo?: boolean }): Found;
  /**
   * The standard forms and the tautomers of the molecule that `input`
   * writes, with RDKit's rules.
   */
  standardise(input: string): Standardised;
  /**
   * The molecule in the text of `cif`, a component of the PDB's Chemical
   * Component Dictionary, in three dimensions.
   */
  shape(cif: string): Shape;
  /**
   * Starts an energy minimisation of the molecule that `input` writes, by
   * the Universal Force Field, from a guess made from its 2D drawing. It
   * converges when the largest force on any atom is at or below
   * `tolerance`, in kcal/mol/Å (0.01 by default).
   */
  relax(input: string, options?: { tolerance?: number }): Relaxation;
}

/** Why a molecule could not be relaxed, when its SMILES could be read. */
export class RelaxError extends Error {
  /** The SMILES, trimmed. */
  input: string;
}

/**
 * An energy minimisation in progress. Call `free` at the end: the
 * relaxation holds memory in the module until then.
 */
export class Relaxation implements RelaxReport {
  input: string;
  name: string | null;
  formula: string;
  atoms: RelaxAtom[];
  bonds: { a: number; b: number; order: 1 | 2 | 3; aromatic: boolean }[];
  /** The latest frame. */
  frame: Frame;
  /** Takes up to `steps` steps (100 by default) and returns the new frame. */
  step(steps?: number): Frame;
  /**
   * Changes the tolerance, in kcal/mol/Å, and returns the frame with the
   * state for it. A relaxation that has converged runs again if the
   * largest force is above the new tolerance.
   */
  setTolerance(tolerance: number): Frame;
  /**
   * The current positions as the text of a file: an SDF record with the
   * bonds, or an XYZ frame.
   */
  export(format: "sdf" | "xyz"): string;
  /** Frees the relaxation's memory. A second call does nothing. */
  free(): void;
  [Symbol.dispose](): void;
}

/**
 * A molecule for energy minimisation, with every hydrogen as an atom.
 * Lengths are in ångströms and energies in kcal/mol.
 */
export interface RelaxReport {
  /** The SMILES, trimmed. */
  input: string;
  /** The title after the SMILES, if there was one. */
  name: string | null;
  /** With every hydrogen: `C6H12`. */
  formula: string;
  /** The atoms of the SMILES in order, then the hydrogens added. */
  atoms: RelaxAtom[];
  bonds: { a: number; b: number; order: 1 | 2 | 3; aromatic: boolean }[];
  /** Frame 0: the guess, before any step. */
  frame: Frame;
}

export interface RelaxAtom {
  index: number;
  symbol: string;
  /** The atom's van der Waals radius. */
  radius: number;
  /** The colour models give its element, as CSS. */
  colour: string;
  /** Its atom type in the Universal Force Field: `C_3`, `O_R`. */
  type: string;
  /** True for a hydrogen that the SMILES did not write as an atom. */
  added: boolean;
}

/** The state of a relaxation after a number of steps. */
export interface Frame {
  steps: number;
  /** The energy, in kcal/mol; null if it is not finite. */
  energy: number | null;
  /** The largest force on any atom, in kcal/mol/Å. */
  force: number | null;
  /** The tolerance, in kcal/mol/Å. */
  tolerance: number;
  /**
   * `converged` when the largest force is at most `tolerance`.
   * `diverged` when the energy or a position is not finite. In either
   * state, a step changes nothing.
   */
  state: "running" | "converged" | "diverged";
  /**
   * False if a stereocentre or a double bond no longer has the
   * configuration that the SMILES specifies.
   */
  stereoKept: boolean;
  /**
   * x, y and z of each atom in turn. A Float64Array when the frame comes
   * from the worker.
   */
  positions: number[] | Float64Array;
}

export class ShapeError extends Error {}

/** The default convergence tolerance of a relaxation, in kcal/mol/Å. */
export const DEFAULT_TOLERANCE: 0.01;

/**
 * A molecule in three dimensions. Lengths are in ångströms. The atoms are
 * turned to show as much of the molecule as can be seen from one side: x
 * runs across, y up, and z towards whoever is looking.
 */
export interface Shape {
  ok: true;
  /** The component's id: `ATP`. */
  id: string;
  name: string | null;
  /** `C10H16N5O13P3` */
  formula: string;
  /**
   * Which of the component's two sets of coordinates these are: worked
   * out from ideal bond lengths, or as it was in one structure.
   */
  coordinates: "ideal" | "model";
  /** How many hydrogens were only counted, and were given places here. */
  hydrogensAdded: number;
  atoms: {
    index: number;
    /** As the component names it, `CA`; null for a hydrogen added. */
    name: string | null;
    symbol: string;
    x: number;
    y: number;
    z: number;
    /** The atom's van der Waals radius. */
    radius: number;
    /** The colour models give its element, as CSS. */
    colour: string;
    formalCharge: number;
    /**
     * Its partial charge by Gasteiger's method, in elementary charges;
     * null if not every hydrogen's place is known.
     */
    charge: number | null;
    /** Red for a negative charge, blue for a positive, white for none. */
    chargeColour: string | null;
  }[];
  bonds: { a: number; b: number; order: 1 | 2 | 3; aromatic: boolean }[];
  /** How far apart the furthest atoms are along x, y and z. */
  size: [number, number, number];
  /** The area water can reach, in Å². */
  surfaceArea: number;
  /** The molecule's charge. */
  charge: number;
  /**
   * The dipole the partial charges make, in debye, measured from the
   * middle of the atoms; null if there are no partial charges.
   */
  dipole: number | null;
  /** By the Universal Force Field, in kcal/mol; null if it has no parameters. */
  energy: number | null;
  /** The field of the partial charges; null where `charge` is. */
  field: {
    /** How far outside the atoms' own radii the dots are. */
    probe: number;
    /** The largest potential at any dot, less its sign. */
    strongest: number;
    dots: {
      x: number;
      y: number;
      z: number;
      /** The atom whose surface the dot is on. */
      atom: number;
      /**
       * The energy a unit of positive charge would have here, in
       * kcal/mol: negative where it is drawn in.
       */
      potential: number;
      /** Red where negative, blue where positive, against `strongest`. */
      colour: string;
    }[];
  } | null;
}

/** The matches of a SMARTS pattern in a molecule. */
export interface Found {
  /**
   * Each match: the molecule's atoms in the order of the pattern's atoms,
   * and its bonds in the order of the pattern's bonds. At most 1000.
   */
  matches: { atoms: number[]; bonds: number[] }[];
  /** Whether there are more than 1000 matches. Only the first 1000 are listed. */
  truncated: boolean;
}

/** The standard forms and the tautomers of a molecule. */
export interface Standardised {
  /** The SMILES, trimmed. */
  input: string;
  /** The canonical SMILES of the super parent. */
  standardised: string;
  /**
   * The molecule after each operation that gives the super parent, as
   * canonical SMILES. The first step is `input` and the last is
   * `super_parent`.
   */
  steps: { name: string; smiles: string }[];
  /** The tautomers of the input molecule. */
  tautomers: {
    /** The number of tautomers found. */
    count: number;
    /** Whether the search finished. If not, it stopped at a limit. */
    complete: boolean;
    /**
     * At most 50 tautomers. The canonical tautomer is first. The others
     * follow, highest score first.
     */
    list: { smiles: string; score: number; svg: string }[];
  };
}

/** The error when a SMARTS pattern cannot be read. */
export class SmartsError extends Error {
  /** The pattern, trimmed. */
  input: string;
  /** Where the problem was found, in bytes of UTF-8. */
  offset: number;
  /** The same, in characters. */
  column: number;
  /** The message with the pattern under it and a mark under the place. */
  pointed: string;
}

/** Why a Molfile could not be read. */
export class MolfileError extends Error {
  /** The Molfile that could not be read. */
  input: string;
  /** The line of `input` with the problem, counted from 1. */
  line: number;
}

export class SmilesError extends Error {
  /** The SMILES that could not be read, trimmed. */
  input: string;
  /** Where in `input` the problem was found, in bytes of UTF-8. */
  offset: number;
  /** The same, in characters. */
  column: number;
  /** The message with the SMILES under it and a mark under the place. */
  pointed: string;
}

export interface Report {
  ok: true;
  /** What was read, trimmed. */
  input: string;
  /** The title after the SMILES, if there was one. */
  name: string | null;
  /** The molecule written back as SMILES. */
  smiles: string;
  /**
   * The canonical SMILES: one string for each molecule, for every way the
   * input writes it. It is mini-mol's own, not RDKit's.
   */
  canonical: string;
  formula: {
    /** `C8H10N4O2` */
    text: string;
    /** In g/mol. */
    weight: number;
    charge: number;
    elements: { symbol: string; name: string; count: number }[];
  };
  counts: {
    atoms: number;
    implicitHydrogens: number;
    bonds: number;
    rings: number;
    ringSystems: number;
    /** Disconnected parts, as `.` separates them. */
    parts: number;
  };
  /**
   * The descriptors of mm-descriptors, with the definitions and values of
   * RDKit. Each key is the name of the function that calculates the value,
   * in the order of `Descriptors::entries`. TPSA counts nitrogen and oxygen
   * only. QED uses the mean weights.
   */
  descriptors: Descriptors;
  classification: Classification;
  /** Functional groups, in order of the first atom of each. */
  groups: { kind: string; atoms: number[] }[];
  /**
   * The atoms likely to react: those that give a pair of electrons to a new
   * bond, and those that take one, each in order of atom. The two are
   * scored on scales of their own, so a score orders the sites of one list
   * and says nothing against the other. It is no rate.
   */
  reactivity: {
    nucleophiles: ReactiveSite[];
    electrophiles: ReactiveSite[];
    /** Atoms of a π system too large to score as part of it. */
    unscored: number[];
  };
  atoms: Atom[];
  bonds: Bond[];
  stereo: {
    centres: {
      centre: number;
      label: string;
      /** In order: each an atom, or what is there in place of one. */
      neighbours: (number | "H" | "lone pair")[];
      /** How the last three run, seen from the first. */
      winding: "clockwise" | "anticlockwise";
      /** `seen from C#3: O#5, Cl#6, H run clockwise` */
      text: string;
      atoms: number[];
    }[];
    doubleBonds: {
      bond: number;
      label: string;
      /** An atom beside each end, which `geometry` is about. */
      references: [number, number];
      geometry: "cis" | "trans";
      text: string;
      atoms: number[];
    }[];
    /** `@`, `/` and `\` written where they say nothing. */
    marksNotInterpreted: number;
  };
  /**
   * The atoms and double bonds that can have a configuration, whether or
   * not the SMILES states one.
   */
  possibleStereo: {
    centres: { atom: number; label: string; stated: boolean }[];
    doubleBonds: { bond: number; label: string; stated: boolean }[];
    /** The centres, and the ends of the double bonds, with none stated. */
    atoms: number[];
  };
  rings: {
    index: number;
    size: number;
    atoms: number[];
    bonds: number[];
    ringSystem: number;
    writtenAromatic: boolean;
    huckel: Huckel;
    piElectrons: number | null;
    /** The two together, for a person to read. */
    aromaticity: string;
  }[];
  ringSystems: {
    index: number;
    atoms: number[];
    bonds: number[];
    rings: number[];
    huckel: Huckel;
    piElectrons: number | null;
    /** The parent it is numbered as, if it has a numbering: `purine`. */
    numberedAs: string | null;
  }[];
  /** Every set of names laid over the molecule's atoms. */
  locants: Numbering[];
  drawing: {
    /** A skeletal formula, with nothing behind it. */
    svg: string;
    /** The length of a bond in the SVG, in its units. */
    bondLength: number;
  };
}

export type Huckel = "aromatic" | "not aromatic" | "unknown";

export interface Descriptors {
  /** In g/mol, from RDKit's average atomic weights. `null` if the molecule has an isotope with no known mass. */
  molecular_weight: number | null;
  /** The monoisotopic mass, less the mass of the electrons that a charge removes. `null` as for `molecular_weight`. */
  exact_mass: number | null;
  heavy_atoms: number;
  /** Atoms that are not carbon or hydrogen. */
  heteroatoms: number;
  formal_charge: number;
  hbond_donors: number;
  hbond_acceptors: number;
  /** Nitrogen and oxygen atoms with hydrogens, as in Lipinski's rule of five. */
  lipinski_donors: number;
  /** Nitrogen and oxygen atoms, as in Lipinski's rule of five. */
  lipinski_acceptors: number;
  /** The number of rules of five that the molecule breaks, from 0 to 4. */
  lipinski_violations: number;
  rotatable_bonds: number;
  /** The topological polar surface area, in Å². */
  tpsa: number;
  /** The Wildman-Crippen log P. */
  crippen_log_p: number;
  /** The Wildman-Crippen molar refractivity. */
  crippen_mr: number;
  /** The fraction of carbon atoms that are sp3. */
  fraction_sp3: number;
  /** The relevant cycles. */
  rings: number;
  aromatic_rings: number;
  aromatic_heterocycles: number;
  aromatic_carbocycles: number;
  aliphatic_rings: number;
  aliphatic_heterocycles: number;
  aliphatic_carbocycles: number;
  saturated_rings: number;
  saturated_heterocycles: number;
  saturated_carbocycles: number;
  heterocycles: number;
  /** Tetrahedral atoms that can be stereocentres, stated or not. */
  stereocentres: number;
  unspecified_stereocentres: number;
  /** The quantitative estimate of drug-likeness, from 0 to 1. `null` if the molecular weight is unknown. */
  qed: number | null;
}

export interface ReactiveSite {
  atom: number;
  /** Why: `lone pair`, `carbonyl carbon`, `conjugate acceptor`. */
  kind: string;
  /** From 0 to 1. */
  score: number;
}

export interface Atom {
  index: number;
  /** `N#2` */
  label: string;
  symbol: string;
  /** The element's name: `nitrogen`. */
  element: string;
  atomicNumber: number;
  atomicWeight: number;
  electronegativity: number | null;
  charge: number;
  /** Its Gasteiger partial charge, from the pull of its neighbours. */
  partialCharge: number;
  /** A mass number, if one is stated. */
  isotope: number | null;
  /** Hydrogens on it that are not atoms of their own. */
  hydrogens: number | null;
  /** How many atoms it is bonded to. */
  degree: number;
  /** The orders of its bonds added up, hydrogens included. */
  bondSum: number;
  hybridisation: "s" | "sp" | "sp2" | "sp3" | null;
  lonePairs: number | null;
  /** `sp2 (σ, σ, lone pair) p (π)` */
  orbitals: string | null;
  /** Its electron configuration, with its charge taken off. */
  configuration: string | null;
  aromatic: boolean;
  inRing: boolean;
  rings: number[];
  /** Which disconnected part it is in. */
  part: number;
  neighbours: number[];
  stereocentre: boolean;
  /**
   * Atoms with the same class are exchanged by a symmetry of the molecule,
   * stereo included. The class is the lowest canonical rank in it.
   */
  symmetryClass: number;
  /** The names it goes by, in full: `purine.N9`, `S2.OG`. */
  names: string[];
  /** How the SMILES wrote it. */
  written: {
    /** Where, in bytes of UTF-8 from the start of `input`. */
    offset: number;
    /** Its class, as in `[CH3:1]`. */
    class: number | null;
    /** `@`, `@@` or an extended form. */
    chirality: string | null;
  };
  /** Where it is in the SVG, in the SVG's units. */
  x: number;
  y: number;
}

export interface Bond {
  index: number;
  atoms: [number, number];
  /** `C#1=O#2` */
  label: string;
  order: 1 | 2 | 3;
  aromatic: boolean;
  inRing: boolean;
  ringSystem: number | null;
  stereo: { geometry: "cis" | "trans"; references: [number, number] } | null;
  /** How the drawing shows a tetrahedral centre on it. */
  wedge: { style: "solid" | "hashed"; narrow: number } | null;
  written: {
    direction: "/" | "\\" | null;
    ringClosure: number | null;
  };
}

export interface Numbering {
  /** A ring numbered as its parent, or the atom names of a unit of a chain. */
  kind: "ring" | "residue" | "nucleotide";
  /** `purine`, `pyridine(2)`, `S2` */
  name: string;
  ringSystem: number | null;
  atoms: number[];
  entries: {
    /** `9`, `OG` */
    locant: string;
    /** `purine.N9`, `S2.OG`: what `mm locate` calls it. */
    name: string;
    atom: number;
    label: string;
  }[];
}

export type Classification =
  | (Classified<"amino acid" | "amino acid residue"> & { is: string; residue: Residue })
  | (Classified<"peptide"> & { sequence: string; cyclic: boolean; residues: Residue[] })
  | (Classified<"nucleic acid"> & {
      type: "DNA" | "RNA";
      sequence: string;
      cyclic: boolean;
      complement: string;
      reverseComplement: string;
      rna: string;
      /** By the standard genetic code, from the first base, if it has three. */
      translation: string | null;
      nucleotides: Nucleotide[];
    })
  | (Classified<"saccharide"> & {
      /** The sugar's name, if there is one of it. */
      is?: string;
      units: Monosaccharide[];
      links: {
        /** Indices into `units`. */
        from: number;
        fromCarbon: number;
        to: number;
        toCarbon: number;
        oxygen: number;
        text: string;
        atoms: number[];
      }[];
    })
  | (Classified<"fatty acid"> & { is: string; chains: [FattyAcid] })
  | (Classified<"glyceride"> & { glycerol: number[]; chains: FattyAcid[] })
  | (Classified<"phospholipid"> & {
      is: string | null;
      head: string;
      glycerol: number[];
      phosphorus: number;
      chains: FattyAcid[];
    })
  | Classified<"steroid">
  | {
      kind: "other";
      summary: string;
      /** What its functional groups make it, if anything: `alcohol`. */
      class: string | null;
    };

interface Classified<Kind> {
  kind: Kind;
  /** For a person to read: `cyclic peptide, 5 residues`. */
  summary: string;
  atoms: number[];
}

export interface Residue {
  /** `X` if it is not one of the twenty. */
  letter: string;
  /** `D-phosphoserine, a form of serine (Ser, S)` */
  name: string;
  /** `phosphoserine` */
  form: string;
  aminoAcid: { name: string; code: string; letter: string } | null;
  variant: string | null;
  chirality: Hand;
  nEnd: string;
  cEnd: string;
  nMethyl: boolean;
  modified: boolean;
  capped: boolean;
  sideChainCharge: number;
  nitrogen: number;
  alpha: number;
  carbonyl: number;
  sideChain: number[];
  atoms: number[];
}

export interface Nucleotide {
  /** `N` if its base is not one of the five. */
  letter: string;
  base: string | null;
  sugar: "ribose" | "deoxyribose";
  anomeric: number;
  baseAtoms: number[];
  atoms: number[];
}

export interface Monosaccharide {
  /** `α-D-glucopyranose` */
  name: string;
  /** `aldohexose` */
  class: string;
  sugar: string | null;
  carbonyl: "aldose" | "ketose";
  form: "open" | "furanose" | "pyranose";
  chirality: Hand;
  anomer: "α" | "β" | null;
  /** The numbers of the carbons with no oxygen. */
  deoxy: number[];
  /** From carbon 1. */
  carbons: number[];
  oxygens: (number | null)[];
  anomeric: number;
  atoms: number[];
}

export interface FattyAcid {
  name: string | null;
  /** `18:1 (9Z)` */
  shorthand: string;
  text: string;
  /** From the acid's. */
  carbons: number[];
  doubleBonds: { position: number; geometry: "cis" | "trans" | null }[];
  atoms: number[];
}

export type Hand = "L" | "D" | "unstated" | "achiral";
