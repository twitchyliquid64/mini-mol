//! The environments and the bond types of [`brics`](crate::brics).
//!
//! Copied from `rdkit/Chem/BRICS.py` of RDKit 2026.09.3 (tag
//! `Release_2026_09_3`, <https://github.com/rdkit/rdkit>). The order and
//! the text are those of RDKit. RDKit has two more entries, `#L8` and the
//! definitions in comments, which it does not use. They are not here.
//!
//! Copyright (c) 2009, Novartis Institutes for BioMedical Research Inc.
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
//! RDKit changed the environments of the BRICS publication. The amide
//! nitrogen `L2` is part of the amine `L5`, and the bond types that the
//! comments mark are not in the publication.

/// An environment: its name and the SMARTS of the atom at one end of a
/// bond that BRICS cuts. The digits of the name are the label of the
/// wildcard atom that replaces the atom at the other end.
pub(crate) const ENVIRONMENTS: &[(&str, &str)] = &[
    ("1", "[C;D3]([#0,#6,#7,#8])(=O)"),
    ("3", "[O;D2]-;!@[#0,#6,#1]"),
    ("4", "[C;!D1;!$(C=*)]-;!@[#6]"),
    (
        "5",
        "[N;!D1;!$(N=*);!$(N-[!#6;!#16;!#0;!#1]);!$([N;R]@[C;R]=O)]",
    ),
    ("6", "[C;D3;!R](=O)-;!@[#0,#6,#7,#8]"),
    ("7a", "[C;D2,D3]-[#6]"),
    ("7b", "[C;D2,D3]-[#6]"),
    ("8", "[C;!R;!D1;!$(C!-*)]"),
    ("9", "[n;+0;$(n(:[c,n,o,s]):[c,n,o,s])]"),
    ("10", "[N;R;$(N(@C(=O))@[C,N,O,S])]"),
    ("11", "[S;D2](-;!@[#0,#6])"),
    ("12", "[S;D4]([#6,#0])(=O)(=O)"),
    ("13", "[C;$(C(-;@[C,N,O,S])-;@[N,O,S])]"),
    ("14", "[c;$(c(:[c,n,o,s]):[n,o,s])]"),
    ("14b", "[c;$(c(:[c,n,o,s]):[n,o,s])]"),
    ("15", "[C;$(C(-;@C)-;@C)]"),
    ("16", "[c;$(c(:c):c)]"),
    ("16b", "[c;$(c(:c):c)]"),
];

/// The bond types, in the groups and the order of RDKit: the names of the
/// two environments and the SMARTS of the bond between them.
pub(crate) const BOND_TYPES: &[&[(&str, &str, &str)]] = &[
    // L1
    &[("1", "3", "-"), ("1", "5", "-"), ("1", "10", "-")],
    // L3
    &[
        ("3", "4", "-"),
        ("3", "13", "-"),
        ("3", "14", "-"),
        ("3", "15", "-"),
        ("3", "16", "-"),
    ],
    // L4
    &[("4", "5", "-"), ("4", "11", "-")],
    // L5
    &[
        ("5", "12", "-"),
        ("5", "14", "-"),
        ("5", "16", "-"),
        ("5", "13", "-"),
        ("5", "15", "-"),
    ],
    // L6
    &[
        ("6", "13", "-"),
        ("6", "14", "-"),
        ("6", "15", "-"),
        ("6", "16", "-"),
    ],
    // L7
    &[("7a", "7b", "=")],
    // L8
    &[
        ("8", "9", "-"),
        ("8", "10", "-"),
        ("8", "13", "-"),
        ("8", "14", "-"),
        ("8", "15", "-"),
        ("8", "16", "-"),
    ],
    // L9
    &[
        // Not in the publication.
        ("9", "13", "-"),
        // Not in the publication.
        ("9", "14", "-"),
        ("9", "15", "-"),
        ("9", "16", "-"),
    ],
    // L10
    &[
        ("10", "13", "-"),
        ("10", "14", "-"),
        ("10", "15", "-"),
        ("10", "16", "-"),
    ],
    // L11
    &[
        ("11", "13", "-"),
        ("11", "14", "-"),
        ("11", "15", "-"),
        ("11", "16", "-"),
    ],
    // L13
    &[("13", "14", "-"), ("13", "15", "-"), ("13", "16", "-")],
    // L14
    &[
        // Not in the publication.
        ("14", "14", "-"),
        ("14", "15", "-"),
        ("14", "16", "-"),
    ],
    // L15
    &[("15", "16", "-")],
    // L16
    &[
        // Not in the publication.
        ("16", "16", "-"),
    ],
];
