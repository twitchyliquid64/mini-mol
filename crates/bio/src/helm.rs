//! Writes peptides in HELM, a notation for peptides that can contain
//! monomers other than the twenty standard amino acids:
//! `PEPTIDE1{[dR].[Tyr_26diMe].K.F.[am]}$$$$V2.0`.
//!
//! Each residue is written as a monomer of the HELM core monomer library.
//! Three properties of the residue select the monomer: its [`SideChain`],
//! whether it is the D form, and whether its nitrogen is methylated. If
//! the library has no monomer for a combination, the residue is written
//! `X`, the HELM symbol for an unknown monomer. Caps are monomers at the
//! ends of the chain: `[ac]` and `[am]`.

use crate::amino::{
    CCap, Chirality, End, NCap, Noncanonical, Peptide, Residue, SideChain, Variant,
};

impl Peptide {
    /// Returns the peptide in HELM notation, as one simple polymer named
    /// `PEPTIDE1`. A cyclic peptide has a head-to-tail connection from its
    /// last residue to its first.
    ///
    /// Returns `None` if the peptide has no residues. Also returns `None`
    /// if an end of a linear peptide has a group that this function cannot
    /// write: a cap with no monomer in the library (such as formyl), or a
    /// bond to the side chain of another residue. A residue with no
    /// monomer in the library is written `X`, so an unrecognised residue
    /// does not prevent the output of the other residues.
    ///
    /// If the α carbon of a residue is a stereocentre with an unspecified
    /// configuration, the residue is written as the L form. HELM has no
    /// monomer for an amino acid of unspecified configuration.
    pub fn helm(&self) -> Option<String> {
        let first = self.units.first()?;
        let last = self.units.last()?;
        let mut monomers = Vec::with_capacity(self.units.len() + 2);
        if !self.cyclic {
            monomers.extend(end(first.n_end.map(n_cap_symbol))?);
        }
        monomers.extend(
            self.units
                .iter()
                .map(|residue| monomer(residue).unwrap_or("X".into())),
        );
        if !self.cyclic {
            monomers.extend(end(last.c_end.map(c_cap_symbol))?);
        }
        let monomers: Vec<String> = monomers
            .into_iter()
            .map(|symbol| match symbol.len() {
                1 => symbol,
                _ => format!("[{symbol}]"),
            })
            .collect();
        let connection = match self.cyclic {
            true => format!("PEPTIDE1,PEPTIDE1,{}:R2-1:R1", self.units.len()),
            false => String::new(),
        };
        Some(format!(
            "PEPTIDE1{{{}}}${connection}$$$V2.0",
            monomers.join(".")
        ))
    }
}

/// Returns the monomer to write for one end of the chain. The cap of
/// `end` is already mapped to its library symbol. Returns `Some(None)` if
/// there is nothing to write, and `None` if the end cannot be written.
fn end(end: End<Option<&'static str>>) -> Option<Option<String>> {
    match end {
        End::Free | End::Open => Some(None),
        End::Capped(symbol) => Some(Some(symbol?.to_owned())),
        End::Peptide | End::Other => None,
    }
}

/// Returns the library symbol for an N-terminal cap, or `None` if the
/// library has none.
fn n_cap_symbol(cap: NCap) -> Option<&'static str> {
    match cap {
        NCap::Acetyl => Some("ac"),
        NCap::Formyl => None,
    }
}

/// Returns the library symbol for a C-terminal cap, or `None` if the
/// library has none.
fn c_cap_symbol(cap: CCap) -> Option<&'static str> {
    match cap {
        CCap::Amide => Some("am"),
        CCap::MethylAmide => Some("NHMe"),
        CCap::MethylEster => Some("-OMe"),
    }
}

/// Returns the library symbol for a residue, or `None` if the library has
/// none.
fn monomer(residue: &Residue) -> Option<String> {
    let d = residue.chirality == Chirality::D;
    let kind = match residue.kind? {
        // The library writes tautomers and disulfide bridges as the plain
        // amino acid.
        SideChain::Variant(
            Variant::HisDelta
            | Variant::HisEpsilon
            | Variant::HisProtonated
            | Variant::CysDisulfide,
        ) => SideChain::Standard(residue.amino_acid()?),
        kind => kind,
    };
    match (kind, residue.n_methyl, d) {
        (SideChain::Standard(acid), false, false) => Some(acid.letter().to_string()),
        (SideChain::Standard(acid), false, true) => Some(format!("d{}", acid.letter())),
        (SideChain::Standard(acid), true, false) => Some(format!("me{}", acid.letter())),
        (SideChain::Variant(variant), false, d) => variant_symbol(variant, d).map(str::to_owned),
        (SideChain::Noncanonical(noncanonical), false, d) => {
            noncanonical_symbol(noncanonical, d).map(str::to_owned)
        }
        _ => None,
    }
}

/// Returns the library symbol for a variant: the D form if `d` is true,
/// otherwise the L form. Returns `None` if the library has none.
fn variant_symbol(variant: Variant, d: bool) -> Option<&'static str> {
    let (l, d_form) = match variant {
        Variant::Phosphoserine => ("Ser_PO3H2", None),
        Variant::Phosphothreonine => ("Thr_PO3H2", None),
        Variant::Phosphotyrosine => ("Tyr_PO3H2", None),
        Variant::Selenocysteine => ("seC", None),
        Variant::Selenomethionine => return None,
        // The library's D form specifies the sulfur chirality. This code
        // does not check that chirality.
        Variant::MethionineSulfoxide => ("Met_O", None),
        Variant::Hydroxyproline => ("Hyp", Some("D-Hyp")),
        Variant::Acetyllysine => ("Lys_Ac", None),
        Variant::Pyroglutamate => ("Pyr", Some("D-Pyr")),
        Variant::Citrulline => ("Cit", Some("D-Cit")),
        // `monomer` writes these as their amino acid.
        Variant::HisDelta
        | Variant::HisEpsilon
        | Variant::HisProtonated
        | Variant::CysDisulfide => {
            return None;
        }
    };
    if d { d_form } else { Some(l) }
}

/// Returns the library symbol for a noncanonical amino acid: the D form if
/// `d` is true, otherwise the L form. Returns `None` if the library has
/// none.
fn noncanonical_symbol(noncanonical: Noncanonical, d: bool) -> Option<&'static str> {
    let (l, d_form) = match noncanonical {
        Noncanonical::Dmt => ("Tyr_26diMe", None),
        Noncanonical::Aib => ("Aib", None),
        Noncanonical::Abu => ("Abu", Some("D-Abu")),
        Noncanonical::Norvaline => ("Nva", Some("D-Nva")),
        Noncanonical::Norleucine => ("Nle", Some("D-Nle")),
        Noncanonical::Ornithine => ("Orn", Some("D-Orn")),
        Noncanonical::Dab => ("Dab", Some("D-Dab")),
        Noncanonical::Dap => ("Dap", Some("D-Dap")),
        Noncanonical::Homocysteine => ("Hcy", None),
        Noncanonical::Cha => ("Cha", Some("D-Cha")),
        Noncanonical::Nal2 => ("2Nal", Some("D-2Nal")),
        Noncanonical::Tic => ("Tic", Some("D-Tic")),
    };
    if d { d_form } else { Some(l) }
}
