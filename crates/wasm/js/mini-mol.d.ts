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
  /** Everything about the molecule `input` writes: `CCO ethanol`. */
  describe(input: string): Report;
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
