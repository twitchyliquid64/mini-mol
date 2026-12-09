//! The rules of [`normalise`](crate::normalise).
//!
//! Copied from
//! `Code/GraphMol/MolStandardize/TransformCatalog/normalizations.in` of
//! RDKit 2026.09.3 (tag `Release_2026_09_3`,
//! <https://github.com/rdkit/rdkit>). The order and the names are those of
//! RDKit.
//!
//! Copyright (C) 2021 Greg Landrum. This file is part of the RDKit.
//! BSD 3-Clause licence.
//!
//! RDKit writes each rule as reaction SMARTS: the pattern, then `>>`, then
//! the product. mini-mol has no reaction engine. Each rule here has the
//! reaction of RDKit, and the changes that its product makes, written by
//! hand:
//!
//! - A charge that the product states (`+1`, `-0`) is in `charges`.
//! - A hydrogen count that the product states (`H`, `H0`) is in
//!   `hydrogens`.
//! - A bond that the product writes with a symbol is in `bonds`. A bond
//!   that the product writes with no symbol is in `bonds` as single if
//!   the pattern writes it with a symbol. If the pattern also writes it
//!   with no symbol, the bond does not change, and it is not in `bonds`.
//!
//! An atom of the product has the number (`:1`) of its atom in the
//! pattern.

use crate::rules::{Order, Rule};

use Order::{Aromatic, Double, Single, Triple};

/// The rules, in the order in which they are applied.
pub(crate) const NORMALISATIONS: &[Rule] = &[
    Rule {
        name: "Nitro to N+(O-)=O",
        reaction: "[N,P,As,Sb;X3:1](=[O,S,Se,Te:2])=[O,S,Se,Te:3]>>[*+1:1]([*-1:2])=[*:3]",
        charges: &[(1, 1), (2, -1)],
        hydrogens: &[],
        bonds: &[(1, 2, Single), (1, 3, Double)],
    },
    Rule {
        name: "Sulfone to S(=O)(=O)",
        reaction: "[S+2:1]([O-:2])([O-:3])>>[S+0:1](=[O-0:2])(=[O-0:3])",
        charges: &[(1, 0), (2, 0), (3, 0)],
        hydrogens: &[],
        bonds: &[(1, 2, Double), (1, 3, Double)],
    },
    Rule {
        name: "Pyridine oxide to n+O-",
        reaction: "[nH0+0:1]=[OH0+0:2]>>[n+:1][O-:2]",
        charges: &[(1, 1), (2, -1)],
        hydrogens: &[],
        bonds: &[(1, 2, Single)],
    },
    Rule {
        name: "Azide to N=N+=N-",
        reaction: "[*:1][N:2]=[N:3]#[N:4]>>[*:1][N:2]=[N+:3]=[N-:4]",
        charges: &[(3, 1), (4, -1)],
        hydrogens: &[],
        bonds: &[(2, 3, Double), (3, 4, Double)],
    },
    Rule {
        name: "Diazo/azo to =N+=N-",
        reaction: "[*:1]=[N:2]#[N:3]>>[*:1]=[N+:2]=[N-:3]",
        charges: &[(2, 1), (3, -1)],
        hydrogens: &[],
        bonds: &[(1, 2, Double), (2, 3, Double)],
    },
    Rule {
        name: "Sulfoxide to -S+(O-)-",
        reaction: "[!O:1][S+0;X3:2](=[O:3])[!O:4]>>[*:1][S+1:2]([O-:3])[*:4]",
        charges: &[(2, 1), (3, -1)],
        hydrogens: &[],
        bonds: &[(2, 3, Single)],
    },
    // This rule is equivalent to rule 1.5 of the InChI technical manual.
    Rule {
        name: "Phosphate to P(O-)=O",
        reaction: "[O,S,Se,Te;-1:1][P+;D4:2][O,S,Se,Te;-1:3]>>[*+0:1]=[P+0;D5:2][*-1:3]",
        charges: &[(1, 0), (2, 0), (3, -1)],
        hydrogens: &[],
        bonds: &[(1, 2, Double)],
    },
    // This rule is equivalent to rule 1.8 of the InChI technical manual.
    Rule {
        name: "C/S+N to C/S=N+",
        reaction: "[C,S&!$([S+]-[O-]);X3+1:1]([NX3:2])[NX3!H0:3]>>[*+0:1]([N:2])=[N+:3]",
        charges: &[(1, 0), (3, 1)],
        hydrogens: &[],
        bonds: &[(1, 3, Double)],
    },
    // This rule is equivalent to rule 1.8 of the InChI technical manual.
    Rule {
        name: "P+N to P=N+",
        reaction: "[P;X4+1:1]([NX3:2])[NX3!H0:3]>>[*+0:1]([N:2])=[N+:3]",
        charges: &[(1, 0), (3, 1)],
        hydrogens: &[],
        bonds: &[(1, 3, Double)],
    },
    Rule {
        name: "Normalize hydrazine-diazonium",
        reaction: "[CX4:1][NX3H:2]-[NX3H:3][CX4:4][NX2+:5]#[NX1:6]>>\
                   [CX4:1][NH0:2]=[NH+:3][C:4][N+0:5]=[NH:6]",
        charges: &[(3, 1), (5, 0)],
        hydrogens: &[(2, 0), (3, 1), (6, 1)],
        bonds: &[(2, 3, Double), (5, 6, Double)],
    },
    // This rule is equivalent to rule 1.3 of the InChI technical manual.
    Rule {
        name: "Recombine 1,3-separated charges",
        reaction: "[N,P,As,Sb,O,S,Se,Te;-1:1]-[A+0:2]=[N,P,As,Sb,O,S,Se,Te;+1:3]>>\
                   [*-0:1]=[*:2]-[*+0:3]",
        charges: &[(1, 0), (3, 0)],
        hydrogens: &[],
        bonds: &[(1, 2, Double), (2, 3, Single)],
    },
    Rule {
        name: "Recombine 1,3-separated charges",
        reaction: "[n,o,p,s;-1:1]:[a:2]=[N,O,P,S;+1:3]>>[*-0:1]:[*:2]-[*+0:3]",
        charges: &[(1, 0), (3, 0)],
        hydrogens: &[],
        bonds: &[(1, 2, Aromatic), (2, 3, Single)],
    },
    Rule {
        name: "Recombine 1,3-separated charges",
        reaction: "[N,O,P,S;-1:1]-[a+0:2]:[n,o,p,s;+1:3]>>[*-0:1]=[*:2]:[*+0:3]",
        charges: &[(1, 0), (3, 0)],
        hydrogens: &[],
        bonds: &[(1, 2, Double), (2, 3, Aromatic)],
    },
    Rule {
        name: "Recombine 1,5-separated charges",
        reaction: "[N,P,As,Sb,O,S,Se,Te;-1:1]-[A+0:2]=[A:3]-[A:4]=[N,P,As,Sb,O,S,Se,Te;+1:5]>>\
                   [*-0:1]=[*:2]-[*:3]=[*:4]-[*+0:5]",
        charges: &[(1, 0), (5, 0)],
        hydrogens: &[],
        bonds: &[
            (1, 2, Double),
            (2, 3, Single),
            (3, 4, Double),
            (4, 5, Single),
        ],
    },
    Rule {
        name: "Recombine 1,5-separated charges",
        reaction: "[n,o,p,s;-1:1]:[a:2]:[a:3]:[c:4]=[N,O,P,S;+1:5]>>\
                   [*-0:1]:[*:2]:[*:3]:[c:4]-[*+0:5]",
        charges: &[(1, 0), (5, 0)],
        hydrogens: &[],
        bonds: &[
            (1, 2, Aromatic),
            (2, 3, Aromatic),
            (3, 4, Aromatic),
            (4, 5, Single),
        ],
    },
    Rule {
        name: "Recombine 1,5-separated charges",
        reaction: "[N,O,P,S;-1:1]-[c:2]:[a:3]:[a:4]:[n,o,p,s;+1:5]>>\
                   [*-0:1]=[c:2]:[*:3]:[*:4]:[*+0:5]",
        charges: &[(1, 0), (5, 0)],
        hydrogens: &[],
        bonds: &[
            (1, 2, Double),
            (2, 3, Aromatic),
            (3, 4, Aromatic),
            (4, 5, Aromatic),
        ],
    },
    // The conjugated cation rules are from the standardiser of Francis
    // Atkinson. The rules that can reduce aromaticity are not included.
    Rule {
        name: "Normalize 1,3 conjugated cation",
        reaction: "[N,O!$(*N);+0!H0:1]-[A:2]=[N!$(*~[N,O,P,S;-1]),O;+1H0:3]>>\
                   [*+1:1]=[*:2]-[*+0:3]",
        charges: &[(1, 1), (3, 0)],
        hydrogens: &[],
        bonds: &[(1, 2, Double), (2, 3, Single)],
    },
    Rule {
        name: "Normalize 1,3 conjugated cation",
        reaction: "[n;+0!H0:1]:[c:2]=[N!$(*~[N,O,P,S;-1]),O;+1H0:3]>>[*+1:1]:[*:2]-[*+0:3]",
        charges: &[(1, 1), (3, 0)],
        hydrogens: &[],
        bonds: &[(1, 2, Aromatic), (2, 3, Single)],
    },
    Rule {
        name: "Normalize 1,5 conjugated cation",
        reaction: "[N,O!$(*N);+0!H0:1]-[A:2]=[A:3]-[A:4]=[N!$(*~[N,O,P,S;-1]),O;+1H0:5]>>\
                   [*+1:1]=[*:2]-[*:3]=[*:4]-[*+0:5]",
        charges: &[(1, 1), (5, 0)],
        hydrogens: &[],
        bonds: &[
            (1, 2, Double),
            (2, 3, Single),
            (3, 4, Double),
            (4, 5, Single),
        ],
    },
    Rule {
        name: "Normalize 1,5 conjugated cation",
        reaction: "[n;+0!H0:1]:[a:2]:[a:3]:[c:4]=[N!$(*~[N,O,P,S;-1]),O;+1H0:5]>>\
                   [n+1:1]:[*:2]:[*:3]:[*:4]-[*+0:5]",
        charges: &[(1, 1), (5, 0)],
        hydrogens: &[],
        bonds: &[
            (1, 2, Aromatic),
            (2, 3, Aromatic),
            (3, 4, Aromatic),
            (4, 5, Single),
        ],
    },
    // This rule is equivalent to rule 1.6 of the InChI technical manual.
    // The sanitisation of RDKit makes this change for perchlorate.
    Rule {
        name: "Charge normalization",
        reaction: "[F,Cl,Br,I,At;-1:1]=[O:2]>>[*-0:1][O-:2]",
        charges: &[(1, 0), (2, -1)],
        hydrogens: &[],
        bonds: &[(1, 2, Single)],
    },
    Rule {
        name: "Charge recombination",
        reaction: "[N,P,As,Sb;-1:1]=[C+;v3:2]>>[*+0:1]#[C+0:2]",
        charges: &[(1, 0), (2, 0)],
        hydrogens: &[],
        bonds: &[(1, 2, Triple)],
    },
];
