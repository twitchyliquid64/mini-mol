//! The rules of [`recap`](crate::recap).
//!
//! Copied from `rdkit/Chem/Recap.py` of RDKit 2026.09.3 (tag
//! `Release_2026_09_3`, <https://github.com/rdkit/rdkit>). The order and
//! the text of the rules are those of RDKit. The names are the comments
//! of RDKit.
//!
//! Copyright (c) 2007, Novartis Institutes for BioMedical Research Inc.
//! All rights reserved. BSD 3-Clause licence:
//!
//! Redistribution and use in source and binary forms, with or without
//! modification, are permitted provided that the following conditions are
//! met:
//!
//! - Redistributions of source code must retain the above copyright
//!   notice, this list of conditions and the following disclaimer.
//! - Redistributions in binary form must reproduce the above copyright
//!   notice, this list of conditions and the following disclaimer in the
//!   documentation and/or other materials provided with the distribution.
//! - Neither the name of Novartis Institutes for BioMedical Research Inc.
//!   nor the names of its contributors may be used to endorse or promote
//!   products derived from this software without specific prior written
//!   permission.
//!
//! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
//! "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
//! LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
//! A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
//! OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
//! SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
//! LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
//! DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
//! THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
//! (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
//! OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//!
//! Each rule is the reaction SMARTS of RDKit. A
//! [`Transform`](mm_rxn::Transform) reads it and makes the two fragments.
//! The rule "aromatic nitrogen - aromatic carbon" is not in the RECAP
//! publication. RDKit adds it.

use crate::recap::Rule;

/// The rules, in the order in which they are applied.
pub(crate) const RECAP_RULES: &[Rule] = &[
    Rule {
        name: "urea",
        reaction: "[#7;+0;D2,D3:1]!@C(!@=O)!@[#7;+0;D2,D3:2]>>*[#7:1].[#7:2]*",
    },
    Rule {
        name: "amide",
        reaction: "[C;!$(C([#7])[#7]):1](=!@[O:2])!@[#7;+0;!D1:3]>>*[C:1]=[O:2].*[#7:3]",
    },
    Rule {
        name: "ester",
        reaction: "[C:1](=!@[O:2])!@[O;+0:3]>>*[C:1]=[O:2].[O:3]*",
    },
    Rule {
        name: "amines",
        reaction: "[N;!D1;+0;!$(N-C=[#7,#8,#15,#16])](-!@[*:1])-!@[*:2]>>*[*:1].[*:2]*",
    },
    Rule {
        name: "cyclic amines",
        reaction: "[#7;R;D3;+0:1]-!@[*:2]>>*[#7:1].[*:2]*",
    },
    Rule {
        name: "ether",
        reaction: "[#6:1]-!@[O;+0]-!@[#6:2]>>[#6:1]*.*[#6:2]",
    },
    Rule {
        name: "olefin",
        reaction: "[C:1]=!@[C:2]>>[C:1]*.*[C:2]",
    },
    Rule {
        name: "aromatic nitrogen - aliphatic carbon",
        reaction: "[n;+0:1]-!@[C:2]>>[n:1]*.[C:2]*",
    },
    Rule {
        name: "lactam nitrogen - aliphatic carbon",
        reaction: "[O:3]=[C:4]-@[N;+0:1]-!@[C:2]>>[O:3]=[C:4]-[N:1]*.[C:2]*",
    },
    Rule {
        name: "aromatic carbon - aromatic carbon",
        reaction: "[c:1]-!@[c:2]>>[c:1]*.*[c:2]",
    },
    Rule {
        name: "aromatic nitrogen - aromatic carbon",
        reaction: "[n;+0:1]-!@[c:2]>>[n:1]*.*[c:2]",
    },
    Rule {
        name: "sulphonamide",
        reaction: "[#7;+0;D2,D3:1]-!@[S:2](=[O:3])=[O:4]>>[#7:1]*.*[S:2](=[O:3])=[O:4]",
    },
];
