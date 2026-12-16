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
//! Each rule is the reaction SMARTS of RDKit. A
//! [`Transform`](mm_rxn::Transform) reads it and makes the product.
//!
//! Two rules state `H0` in the product, and RDKit's text does not. RDKit
//! keeps the hydrogen count of a bracket atom when a rule changes its
//! charge. A `Transform` calculates the count again (decision D10 in
//! `docs/reactions.md`), and without `H0` the sulfur of a sulfone and the
//! halogen of `O=[I-](=O)=O` get one hydrogen. The comment at each rule
//! states the change.

use crate::normalise::Rule;

/// The rules, in the order in which they are applied.
pub(crate) const NORMALISATIONS: &[Rule] = &[
    Rule {
        name: "Nitro to N+(O-)=O",
        reaction: "[N,P,As,Sb;X3:1](=[O,S,Se,Te:2])=[O,S,Se,Te:3]>>[*+1:1]([*-1:2])=[*:3]",
    },
    Rule {
        name: "Sulfone to S(=O)(=O)",
        // RDKit writes `[S+0:1]`. See the module documentation.
        reaction: "[S+2:1]([O-:2])([O-:3])>>[S+0H0:1](=[O-0:2])(=[O-0:3])",
    },
    Rule {
        name: "Pyridine oxide to n+O-",
        reaction: "[nH0+0:1]=[OH0+0:2]>>[n+:1][O-:2]",
    },
    Rule {
        name: "Azide to N=N+=N-",
        reaction: "[*:1][N:2]=[N:3]#[N:4]>>[*:1][N:2]=[N+:3]=[N-:4]",
    },
    Rule {
        name: "Diazo/azo to =N+=N-",
        reaction: "[*:1]=[N:2]#[N:3]>>[*:1]=[N+:2]=[N-:3]",
    },
    Rule {
        name: "Sulfoxide to -S+(O-)-",
        reaction: "[!O:1][S+0;X3:2](=[O:3])[!O:4]>>[*:1][S+1:2]([O-:3])[*:4]",
    },
    // This rule is equivalent to rule 1.5 of the InChI technical manual.
    Rule {
        name: "Phosphate to P(O-)=O",
        reaction: "[O,S,Se,Te;-1:1][P+;D4:2][O,S,Se,Te;-1:3]>>[*+0:1]=[P+0;D5:2][*-1:3]",
    },
    // This rule is equivalent to rule 1.8 of the InChI technical manual.
    Rule {
        name: "C/S+N to C/S=N+",
        reaction: "[C,S&!$([S+]-[O-]);X3+1:1]([NX3:2])[NX3!H0:3]>>[*+0:1]([N:2])=[N+:3]",
    },
    // This rule is equivalent to rule 1.8 of the InChI technical manual.
    Rule {
        name: "P+N to P=N+",
        reaction: "[P;X4+1:1]([NX3:2])[NX3!H0:3]>>[*+0:1]([N:2])=[N+:3]",
    },
    Rule {
        name: "Normalize hydrazine-diazonium",
        reaction: "[CX4:1][NX3H:2]-[NX3H:3][CX4:4][NX2+:5]#[NX1:6]>>\
                   [CX4:1][NH0:2]=[NH+:3][C:4][N+0:5]=[NH:6]",
    },
    // This rule is equivalent to rule 1.3 of the InChI technical manual.
    Rule {
        name: "Recombine 1,3-separated charges",
        reaction: "[N,P,As,Sb,O,S,Se,Te;-1:1]-[A+0:2]=[N,P,As,Sb,O,S,Se,Te;+1:3]>>\
                   [*-0:1]=[*:2]-[*+0:3]",
    },
    Rule {
        name: "Recombine 1,3-separated charges",
        reaction: "[n,o,p,s;-1:1]:[a:2]=[N,O,P,S;+1:3]>>[*-0:1]:[*:2]-[*+0:3]",
    },
    Rule {
        name: "Recombine 1,3-separated charges",
        reaction: "[N,O,P,S;-1:1]-[a+0:2]:[n,o,p,s;+1:3]>>[*-0:1]=[*:2]:[*+0:3]",
    },
    Rule {
        name: "Recombine 1,5-separated charges",
        reaction: "[N,P,As,Sb,O,S,Se,Te;-1:1]-[A+0:2]=[A:3]-[A:4]=[N,P,As,Sb,O,S,Se,Te;+1:5]>>\
                   [*-0:1]=[*:2]-[*:3]=[*:4]-[*+0:5]",
    },
    Rule {
        name: "Recombine 1,5-separated charges",
        reaction: "[n,o,p,s;-1:1]:[a:2]:[a:3]:[c:4]=[N,O,P,S;+1:5]>>\
                   [*-0:1]:[*:2]:[*:3]:[c:4]-[*+0:5]",
    },
    Rule {
        name: "Recombine 1,5-separated charges",
        reaction: "[N,O,P,S;-1:1]-[c:2]:[a:3]:[a:4]:[n,o,p,s;+1:5]>>\
                   [*-0:1]=[c:2]:[*:3]:[*:4]:[*+0:5]",
    },
    // The conjugated cation rules are from the standardiser of Francis
    // Atkinson. The rules that can reduce aromaticity are not included.
    Rule {
        name: "Normalize 1,3 conjugated cation",
        reaction: "[N,O!$(*N);+0!H0:1]-[A:2]=[N!$(*~[N,O,P,S;-1]),O;+1H0:3]>>\
                   [*+1:1]=[*:2]-[*+0:3]",
    },
    Rule {
        name: "Normalize 1,3 conjugated cation",
        reaction: "[n;+0!H0:1]:[c:2]=[N!$(*~[N,O,P,S;-1]),O;+1H0:3]>>[*+1:1]:[*:2]-[*+0:3]",
    },
    Rule {
        name: "Normalize 1,5 conjugated cation",
        reaction: "[N,O!$(*N);+0!H0:1]-[A:2]=[A:3]-[A:4]=[N!$(*~[N,O,P,S;-1]),O;+1H0:5]>>\
                   [*+1:1]=[*:2]-[*:3]=[*:4]-[*+0:5]",
    },
    Rule {
        name: "Normalize 1,5 conjugated cation",
        reaction: "[n;+0!H0:1]:[a:2]:[a:3]:[c:4]=[N!$(*~[N,O,P,S;-1]),O;+1H0:5]>>\
                   [n+1:1]:[*:2]:[*:3]:[*:4]-[*+0:5]",
    },
    // This rule is equivalent to rule 1.6 of the InChI technical manual.
    // The sanitisation of RDKit makes this change for perchlorate.
    Rule {
        name: "Charge normalization",
        // RDKit writes `[*-0:1]`. See the module documentation.
        reaction: "[F,Cl,Br,I,At;-1:1]=[O:2]>>[*-0H0:1][O-:2]",
    },
    Rule {
        name: "Charge recombination",
        reaction: "[N,P,As,Sb;-1:1]=[C+;v3:2]>>[*+0:1]#[C+0:2]",
    },
];
