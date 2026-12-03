//! Peptides written in HELM, the notation for peptides with monomers that
//! are not among the twenty: `PEPTIDE1{[dR].[Tyr_26diMe].K.F.[am]}$$$$V2.0`.
//!
//! Each residue is a monomer of the HELM core monomer library, named from
//! what is told apart about it: its [`SideChain`], whether it is D, and
//! whether its nitrogen is methylated. A combination the library has no
//! monomer for is written `X`, the monomer HELM keeps for one not known.
//! Caps are monomers at the ends of the chain, `[ac]` and `[am]`.

use crate::amino::{
    CCap, Chirality, End, NCap, Noncanonical, Peptide, Residue, SideChain, Variant,
};

impl Peptide {
    /// The peptide in HELM, as one simple polymer, `PEPTIDE1`. A cyclic
    /// peptide is joined head to tail by a connection from its last
    /// residue to its first.
    ///
    /// `None` if an end has on it something HELM cannot be given here: a
    /// cap with no monomer in the library, such as formyl, or a bond to
    /// another residue's side chain. A residue in no table is written `X`,
    /// so one that is not known does not stop the rest being written.
    ///
    /// A residue whose α carbon is a stereocentre the molecule does not
    /// give the handedness of is written as the L form: HELM has no monomer
    /// for an amino acid of either hand.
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

/// The monomer on an end of the chain, its cap given as the library's
/// monomer for it: `Some(None)` where there is nothing to write, and
/// `None` where what is there cannot be written.
fn end(end: End<Option<&'static str>>) -> Option<Option<String>> {
    match end {
        End::Free | End::Open => Some(None),
        End::Capped(symbol) => Some(Some(symbol?.to_owned())),
        End::Peptide | End::Other => None,
    }
}

/// The library's monomer for a cap on the N terminus.
fn n_cap_symbol(cap: NCap) -> Option<&'static str> {
    match cap {
        NCap::Acetyl => Some("ac"),
        NCap::Formyl => None,
    }
}

/// The library's monomer for a cap on the C terminus.
fn c_cap_symbol(cap: CCap) -> Option<&'static str> {
    match cap {
        CCap::Amide => Some("am"),
        CCap::MethylAmide => Some("NHMe"),
        CCap::MethylEster => Some("-OMe"),
    }
}

/// The library's monomer for a residue, `None` if it has none.
fn monomer(residue: &Residue) -> Option<String> {
    let d = residue.chirality == Chirality::D;
    let kind = match residue.kind? {
        // Tautomers and bridges are the amino acid as the library has it.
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

/// The library's monomer for a variant, L or `d`.
fn variant_symbol(variant: Variant, d: bool) -> Option<&'static str> {
    let (l, d_form) = match variant {
        Variant::Phosphoserine => ("Ser_PO3H2", None),
        Variant::Phosphothreonine => ("Thr_PO3H2", None),
        Variant::Phosphotyrosine => ("Tyr_PO3H2", None),
        Variant::Selenocysteine => ("seC", None),
        Variant::Selenomethionine => return None,
        // The library's D form names the sulfur's hand, which is not
        // looked at.
        Variant::MethionineSulfoxide => ("Met_O", None),
        Variant::Hydroxyproline => ("Hyp", Some("D-Hyp")),
        Variant::Acetyllysine => ("Lys_Ac", None),
        Variant::Pyroglutamate => ("Pyr", Some("D-Pyr")),
        Variant::Citrulline => ("Cit", Some("D-Cit")),
        // Written as their amino acid, by `monomer`.
        Variant::HisDelta
        | Variant::HisEpsilon
        | Variant::HisProtonated
        | Variant::CysDisulfide => {
            return None;
        }
    };
    if d { d_form } else { Some(l) }
}

/// The library's monomer for a noncanonical amino acid, L or `d`.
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
