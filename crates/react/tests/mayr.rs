//! The scores of `reactive_sites` against Mayr's nucleophilicity parameter
//! N and electrophilicity parameter E. The score is an estimate of these
//! parameters, scaled to the range 0 to 1 (see the docs of
//! `reactive_sites`).
//!
//! The values come from Mayr's Database of Reactivity Parameters
//! (<https://www.cup.lmu.de/oc/mayr/reaktionsdatenbank/>), read on
//! 13 December 2026. The database states no licence and no terms of use.
//! It is therefore not copied here. This file holds only a short table of
//! single facts (163 of about 1750 entries). Each row cites the paper that
//! the database gives for the value.
//!
//! There are two tables. The parameters of the score are fitted to the 100
//! species of [`SPECIES`]. The 63 species of [`VALIDATION`] are used only
//! to check a change: a change to the score must not make the validation
//! set worse. [`report`] prints the mean error and the rank correlation of
//! each family for both tables.
//!
//! Each species has the value in one solvent, as the database gives it.
//! Neutral nucleophiles are in dichloromethane where the database has a
//! value, otherwise in acetonitrile. Anions are in DMSO or water. For most
//! carbocations and for some Michael acceptors the database gives no
//! solvent, because E does not depend much on the solvent.
//!
//! The tests compare three things. Only the first uses both tables.
//!
//! - The Spearman rank correlation between the score and the parameter in
//!   each family ([`the_score_ranks_each_family`]), in both tables.
//! - The difference between the parameter and the value that the score
//!   estimates ([`the_score_estimates_the_parameter`]). Each difference
//!   larger than [`TOLERANCE`] is in [`DEVIATIONS`], with its reason.
//! - The strongest site of each molecule
//!   ([`the_strongest_site_is_the_site_of_the_parameter`]). Each molecule
//!   whose strongest site is not the atom of the parameter is in
//!   [`OTHER_SITES`], with its reason.

use mm_parse::smiles;
use mm_react::{Reactant, ReactiveSites, Role, reactive_sites};

use Family::*;
use Parameter::{E, N};
use Solvent::*;

/// A family of species that the score claims to rank against each other.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Family {
    /// Alkenes, dienes, allylsilanes, enol ethers, silyl enol ethers and
    /// enamines.
    PiBond,
    /// Benzenes and five-membered heteroarenes, as nucleophiles.
    Arene,
    /// Neutral amines, pyridines, phosphines and sulfides.
    NeutralLonePair,
    /// Nucleophiles with a lone pair, in water.
    LonePairInWater,
    /// Anions in DMSO: thiolates, phenolates, azide and carbanions.
    AnionInDmso,
    /// Diarylmethyl cations, the reference electrophiles of the scale.
    Benzhydrylium,
    /// Other carbocations.
    Carbocation,
    /// Iminium ions.
    Iminium,
    /// Michael acceptors, quinone methides and quinones.
    MichaelAcceptor,
    /// Aldehydes and ketones.
    Carbonyl,
    /// Electron-poor arenes, as electrophiles.
    ElectronPoorArene,
}

/// The parameter of a species. A nucleophile has N and the sensitivity sN.
/// An electrophile has E.
#[derive(Debug, Clone, Copy)]
enum Parameter {
    N { n: f64, s_n: f64 },
    E(f64),
}

impl Parameter {
    fn role(self) -> Role {
        match self {
            N { .. } => Role::Nucleophile,
            E(_) => Role::Electrophile,
        }
    }

    fn value(self) -> f64 {
        match self {
            N { n, .. } => n,
            E(e) => e,
        }
    }
}

/// The solvent of the value, as the database gives it.
#[derive(Debug, Clone, Copy)]
enum Solvent {
    Dichloromethane,
    Acetonitrile,
    Water,
    Dmso,
    /// The database gives no solvent.
    NotGiven,
}

/// One species of the database, with the atom that its parameter refers
/// to. The atom is given by its place in the SMILES, from 0.
#[derive(Debug, Clone, Copy)]
struct Species {
    name: &'static str,
    smiles: &'static str,
    atom: usize,
    family: Family,
    parameter: Parameter,
    solvent: Solvent,
    /// The paper that the database cites for the value.
    source: &'static str,
}

#[rustfmt::skip]
const SPECIES: &[Species] = &[
    Species { name: "propene", smiles: "C=CC", atom: 0, family: PiBond, parameter: N { n: -2.41, s_n: 1.00 }, solvent: Dichloromethane, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "2-methylbut-2-ene", smiles: "CC(C)=CC", atom: 3, family: PiBond, parameter: N { n: 0.65, s_n: 1.17 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "isobutene", smiles: "C=C(C)C", atom: 0, family: PiBond, parameter: N { n: 1.11, s_n: 0.98 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "styrene", smiles: "C=Cc1ccccc1", atom: 0, family: PiBond, parameter: N { n: 0.78, s_n: 0.95 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "2-chloropropene", smiles: "C=C(Cl)C", atom: 0, family: PiBond, parameter: N { n: -3.65, s_n: 1.97 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2012, 134, 13902, doi:10.1021/ja306522b" },
    Species { name: "norbornene", smiles: "C1CC2CC1C=C2", atom: 5, family: PiBond, parameter: N { n: -0.25, s_n: 1.09 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2012, 134, 13902, doi:10.1021/ja306522b" },
    Species { name: "buta-1,3-diene", smiles: "C=CC=C", atom: 0, family: PiBond, parameter: N { n: -0.87, s_n: 1.00 }, solvent: Dichloromethane, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "cyclopentadiene", smiles: "C1=CCC=C1", atom: 1, family: PiBond, parameter: N { n: 2.30, s_n: 1.06 }, solvent: Dichloromethane, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "allyltrimethylsilane", smiles: "C=CC[Si](C)(C)C", atom: 0, family: PiBond, parameter: N { n: 1.68, s_n: 1.00 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2012, 134, 13902, doi:10.1021/ja306522b" },
    Species { name: "(2-methylallyl)trimethylsilane", smiles: "C=C(C)C[Si](C)(C)C", atom: 0, family: PiBond, parameter: N { n: 4.41, s_n: 0.96 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "prenyltrimethylsilane", smiles: "CC(C)=CC[Si](C)(C)C", atom: 1, family: PiBond, parameter: N { n: 0.90, s_n: 1.17 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "ethyl vinyl ether", smiles: "C=COCC", atom: 0, family: PiBond, parameter: N { n: 3.92, s_n: 0.90 }, solvent: Dichloromethane, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "1-ethoxy-2-methylpropene", smiles: "CC(C)=COCC", atom: 1, family: PiBond, parameter: N { n: 4.23, s_n: 1.00 }, solvent: Dichloromethane, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "2-(trimethylsiloxy)propene", smiles: "C=C(C)O[Si](C)(C)C", atom: 0, family: PiBond, parameter: N { n: 5.41, s_n: 0.91 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "2-methyl-1-(trimethylsiloxy)propene", smiles: "CC(C)=CO[Si](C)(C)C", atom: 1, family: PiBond, parameter: N { n: 3.94, s_n: 1.00 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "Danishefsky's diene", smiles: "C=C(O[Si](C)(C)C)/C=C/OC", atom: 0, family: PiBond, parameter: N { n: 8.57, s_n: 0.84 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "1-morpholinocyclohexene", smiles: "C1=C(N2CCOCC2)CCCC1", atom: 0, family: PiBond, parameter: N { n: 11.40, s_n: 0.83 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "1-pyrrolidinocyclopentene", smiles: "C1=C(N2CCCC2)CCC1", atom: 0, family: PiBond, parameter: N { n: 15.91, s_n: 0.86 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2003, 9, 2209, doi:10.1002/chem.200204666" },
    Species { name: "4-(2-methylprop-1-enyl)morpholine", smiles: "CC(C)=CN1CCOCC1", atom: 1, family: PiBond, parameter: N { n: 10.04, s_n: 0.82 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2003, 9, 2209, doi:10.1002/chem.200204666" },
    Species { name: "(E)-4-styrylmorpholine", smiles: "c1ccccc1/C=C/N1CCOCC1", atom: 6, family: PiBond, parameter: N { n: 10.76, s_n: 0.87 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2003, 9, 2209, doi:10.1002/chem.200204666" },
    Species { name: "toluene", smiles: "Cc1ccccc1", atom: 4, family: Arene, parameter: N { n: -4.36, s_n: 1.77 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2012, 134, 13902, doi:10.1021/ja306522b" },
    Species { name: "m-xylene", smiles: "Cc1cccc(C)c1", atom: 4, family: Arene, parameter: N { n: -3.57, s_n: 2.08 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "anisole", smiles: "COc1ccccc1", atom: 5, family: Arene, parameter: N { n: -1.18, s_n: 1.20 }, solvent: Dichloromethane, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "1,3-dimethoxybenzene", smiles: "COc1cccc(OC)c1", atom: 3, family: Arene, parameter: N { n: 2.48, s_n: 1.09 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "furan", smiles: "c1ccoc1", atom: 2, family: Arene, parameter: N { n: 1.33, s_n: 1.29 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2012, 134, 13902, doi:10.1021/ja306522b" },
    Species { name: "2-methylfuran", smiles: "Cc1ccc(o1)", atom: 4, family: Arene, parameter: N { n: 3.61, s_n: 1.11 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "thiophene", smiles: "c1ccsc1", atom: 2, family: Arene, parameter: N { n: -1.01, s_n: 1.10 }, solvent: Dichloromethane, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "2-methylthiophene", smiles: "Cc1cccs1", atom: 4, family: Arene, parameter: N { n: 1.35, s_n: 0.99 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2012, 134, 13902, doi:10.1021/ja306522b" },
    Species { name: "pyrrole", smiles: "c1cc[nH]c1", atom: 2, family: Arene, parameter: N { n: 4.63, s_n: 1.00 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2003, 9, 2209, doi:10.1002/chem.200204666" },
    Species { name: "N-methylpyrrole", smiles: "Cn1cccc1", atom: 2, family: Arene, parameter: N { n: 5.85, s_n: 1.03 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "indole", smiles: "c1ccc2[nH]ccc2c1", atom: 6, family: Arene, parameter: N { n: 5.55, s_n: 1.09 }, solvent: Dichloromethane, source: "J. Org. Chem. 2006, 71, 9088, doi:10.1021/jo0614339" },
    Species { name: "N-methylindole", smiles: "Cn1ccc2ccccc21", atom: 3, family: Arene, parameter: N { n: 5.75, s_n: 1.23 }, solvent: Dichloromethane, source: "J. Org. Chem. 2006, 71, 9088, doi:10.1021/jo0614339" },
    Species { name: "triphenyl phosphite", smiles: "P(Oc1ccccc1)(Oc1ccccc1)Oc1ccccc1", atom: 0, family: NeutralLonePair, parameter: N { n: 5.51, s_n: 0.76 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2005, 11, 917, doi:10.1002/chem.200400696" },
    Species { name: "triphenylphosphine", smiles: "P(c1ccccc1)(c1ccccc1)c1ccccc1", atom: 0, family: NeutralLonePair, parameter: N { n: 14.33, s_n: 0.65 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2005, 11, 917, doi:10.1002/chem.200400696" },
    Species { name: "tributylphosphine", smiles: "CCCCP(CCCC)CCCC", atom: 4, family: NeutralLonePair, parameter: N { n: 15.49, s_n: 0.69 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2005, 11, 917, doi:10.1002/chem.200400696" },
    Species { name: "pyridine", smiles: "c1ccncc1", atom: 3, family: NeutralLonePair, parameter: N { n: 12.90, s_n: 0.67 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2007, 13, 336, doi:10.1002/chem.200600941" },
    Species { name: "4-(dimethylamino)pyridine", smiles: "CN(C)c1ccncc1", atom: 6, family: NeutralLonePair, parameter: N { n: 15.80, s_n: 0.66 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2007, 13, 336, doi:10.1002/chem.200600941" },
    Species { name: "2,6-lutidine", smiles: "Cc1cccc(C)n1", atom: 7, family: NeutralLonePair, parameter: N { n: 9.87, s_n: 0.68 }, solvent: Dichloromethane, source: "Synthesis 2017, 49, 3495, doi:10.1055/s-0036-1590504" },
    Species { name: "dimethyl sulfide", smiles: "CSC", atom: 1, family: NeutralLonePair, parameter: N { n: 12.32, s_n: 0.72 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2021, 27, 11367, doi:10.1002/chem.202100977" },
    Species { name: "aniline", smiles: "Nc1ccccc1", atom: 0, family: NeutralLonePair, parameter: N { n: 12.64, s_n: 0.68 }, solvent: Acetonitrile, source: "J. Org. Chem. 2007, 72, 3679, doi:10.1021/jo062586z" },
    Species { name: "quinuclidine", smiles: "C1CN2CCC1CC2", atom: 2, family: NeutralLonePair, parameter: N { n: 20.54, s_n: 0.60 }, solvent: Acetonitrile, source: "Angew. Chem. Int. Ed. 2007, 46, 6176, doi:10.1002/anie.200701489" },
    Species { name: "water", smiles: "O", atom: 0, family: LonePairInWater, parameter: N { n: 5.20, s_n: 0.89 }, solvent: Water, source: "J. Am. Chem. Soc. 2004, 126, 5174, doi:10.1021/ja031828z" },
    Species { name: "fluoride", smiles: "[F-]", atom: 0, family: LonePairInWater, parameter: N { n: 7.70, s_n: 0.66 }, solvent: Water, source: "J. Org. Chem. 2012, 77, 3325, doi:10.1021/jo300141z" },
    Species { name: "chloride", smiles: "[Cl-]", atom: 0, family: LonePairInWater, parameter: N { n: 10.10, s_n: 0.60 }, solvent: Water, source: "J. Am. Chem. Soc. 2005, 127, 2641, doi:10.1021/ja045562n" },
    Species { name: "bromide", smiles: "[Br-]", atom: 0, family: LonePairInWater, parameter: N { n: 11.70, s_n: 0.60 }, solvent: Water, source: "J. Am. Chem. Soc. 2005, 127, 2641, doi:10.1021/ja045562n" },
    Species { name: "hydroxide", smiles: "[OH-]", atom: 0, family: LonePairInWater, parameter: N { n: 10.47, s_n: 0.61 }, solvent: Water, source: "J. Am. Chem. Soc. 2003, 125, 286, doi:10.1021/ja021010y" },
    Species { name: "ammonia", smiles: "N", atom: 0, family: LonePairInWater, parameter: N { n: 9.48, s_n: 0.59 }, solvent: Water, source: "J. Org. Chem. 2007, 72, 3679, doi:10.1021/jo062586z" },
    Species { name: "methylamine", smiles: "CN", atom: 1, family: LonePairInWater, parameter: N { n: 13.85, s_n: 0.53 }, solvent: Water, source: "J. Org. Chem. 2007, 72, 3679, doi:10.1021/jo062586z" },
    Species { name: "piperidine", smiles: "C1CCNCC1", atom: 3, family: LonePairInWater, parameter: N { n: 18.13, s_n: 0.44 }, solvent: Water, source: "J. Org. Chem. 2007, 72, 3679, doi:10.1021/jo062586z" },
    Species { name: "pyridine (water)", smiles: "c1ccncc1", atom: 3, family: LonePairInWater, parameter: N { n: 11.05, s_n: 0.73 }, solvent: Water, source: "Chem. Eur. J. 2007, 13, 336, doi:10.1002/chem.200600941" },
    Species { name: "4-methylphenolate", smiles: "Cc1ccc([O-])cc1", atom: 5, family: LonePairInWater, parameter: N { n: 14.30, s_n: 0.55 }, solvent: Water, source: "J. Org. Chem. 2019, 84, 8837, doi:10.1021/acs.joc.9b01485" },
    Species { name: "sulfite", smiles: "[O-]S([O-])=O", atom: 1, family: LonePairInWater, parameter: N { n: 16.83, s_n: 0.56 }, solvent: Water, source: "J. Am. Chem. Soc. 2003, 125, 286, doi:10.1021/ja021010y" },
    Species { name: "2-sulfidoacetate", smiles: "[S-]CC(=O)[O-]", atom: 0, family: LonePairInWater, parameter: N { n: 22.62, s_n: 0.43 }, solvent: Water, source: "J. Am. Chem. Soc. 2003, 125, 286, doi:10.1021/ja021010y" },
    Species { name: "thiophenolate", smiles: "[S-]c1ccccc1", atom: 0, family: AnionInDmso, parameter: N { n: 23.36, s_n: 0.74 }, solvent: Dmso, source: "J. Org. Chem. 2021, 86, 5965, doi:10.1021/acs.joc.1c00025" },
    Species { name: "4-nitrothiophenolate", smiles: "[S-]c1ccc(cc1)[N+](=O)[O-]", atom: 0, family: AnionInDmso, parameter: N { n: 18.92, s_n: 0.87 }, solvent: Dmso, source: "J. Org. Chem. 2021, 86, 5965, doi:10.1021/acs.joc.1c00025" },
    Species { name: "phenolate", smiles: "[O-]c1ccccc1", atom: 0, family: AnionInDmso, parameter: N { n: 19.86, s_n: 0.71 }, solvent: Dmso, source: "J. Org. Chem. 2019, 84, 8837, doi:10.1021/acs.joc.9b01485" },
    Species { name: "4-nitrophenolate", smiles: "[O-]c1ccc(cc1)[N+](=O)[O-]", atom: 0, family: AnionInDmso, parameter: N { n: 14.32, s_n: 0.77 }, solvent: Dmso, source: "J. Org. Chem. 2019, 84, 8837, doi:10.1021/acs.joc.9b01485" },
    Species { name: "azide", smiles: "[N-]=[N+]=[N-]", atom: 0, family: AnionInDmso, parameter: N { n: 20.50, s_n: 0.59 }, solvent: Dmso, source: "J. Phys. Org. Chem. 2006, 19, 706, doi:10.1002/poc.1063" },
    Species { name: "diethyl malonate anion", smiles: "CCOC(=O)[CH-]C(=O)OCC", atom: 5, family: AnionInDmso, parameter: N { n: 20.22, s_n: 0.65 }, solvent: Dmso, source: "Angew. Chem. Int. Ed. 2002, 41, 91, doi:10.1002/1521-3773(20020104)41:1<91::AID-ANIE91>3.0.CO;2-P" },
    Species { name: "acetylacetonate", smiles: "CC(=O)[CH-]C(C)=O", atom: 3, family: AnionInDmso, parameter: N { n: 17.64, s_n: 0.73 }, solvent: Dmso, source: "Angew. Chem. Int. Ed. 2002, 41, 91, doi:10.1002/1521-3773(20020104)41:1<91::AID-ANIE91>3.0.CO;2-P" },
    Species { name: "malononitrile anion", smiles: "N#C[CH-]C#N", atom: 2, family: AnionInDmso, parameter: N { n: 19.36, s_n: 0.67 }, solvent: Dmso, source: "Angew. Chem. Int. Ed. 2002, 41, 91, doi:10.1002/1521-3773(20020104)41:1<91::AID-ANIE91>3.0.CO;2-P" },
    Species { name: "nitromethane anion", smiles: "[CH2-][N+](=O)[O-]", atom: 0, family: AnionInDmso, parameter: N { n: 20.71, s_n: 0.60 }, solvent: Dmso, source: "J. Org. Chem. 2004, 69, 7565, doi:10.1021/jo048773j" },
    Species { name: "bis(phenylsulfonyl)methanide", smiles: "O=S(=O)([CH-]S(=O)(=O)c1ccccc1)c1ccccc1", atom: 3, family: AnionInDmso, parameter: N { n: 15.68, s_n: 0.74 }, solvent: Dmso, source: "Angew. Chem. Int. Ed. 2016, 55, 12845, doi:10.1002/anie.201605616" },
    Species { name: "Ph2CH+", smiles: "[CH+](c1ccccc1)c1ccccc1", atom: 0, family: Benzhydrylium, parameter: E(5.47), solvent: NotGiven, source: "J. Am. Chem. Soc. 2012, 134, 13902, doi:10.1021/ja306522b" },
    Species { name: "(tol)2CH+", smiles: "Cc1ccc(cc1)[CH+]c1ccc(C)cc1", atom: 7, family: Benzhydrylium, parameter: E(3.63), solvent: NotGiven, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "(ani)2CH+", smiles: "COc1ccc(cc1)[CH+]c1ccc(OC)cc1", atom: 8, family: Benzhydrylium, parameter: E(0.00), solvent: NotGiven, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "ani(Ph)CH+", smiles: "COc1ccc(cc1)[CH+]c1ccccc1", atom: 8, family: Benzhydrylium, parameter: E(2.11), solvent: NotGiven, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "(pfp)2CH+", smiles: "Fc1ccc(cc1)[CH+]c1ccc(F)cc1", atom: 7, family: Benzhydrylium, parameter: E(5.01), solvent: NotGiven, source: "J. Am. Chem. Soc. 2012, 134, 13902, doi:10.1021/ja306522b" },
    Species { name: "(dma)2CH+", smiles: "CN(C)c1ccc(cc1)[CH+]c1ccc(N(C)C)cc1", atom: 9, family: Benzhydrylium, parameter: E(-7.02), solvent: NotGiven, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "(mor)2CH+", smiles: "C1COCCN1c1ccc(cc1)[CH+]c1ccc(N2CCOCC2)cc1", atom: 12, family: Benzhydrylium, parameter: E(-5.53), solvent: NotGiven, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "(dpa)2CH+", smiles: "c1ccc(cc1)N(c1ccccc1)c1ccc(cc1)[CH+]c1ccc(cc1)N(c1ccccc1)c1ccccc1", atom: 19, family: Benzhydrylium, parameter: E(-4.72), solvent: NotGiven, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "tritylium", smiles: "c1ccc(cc1)[C+](c1ccccc1)c1ccccc1", atom: 6, family: Carbocation, parameter: E(0.51), solvent: NotGiven, source: "J. Am. Chem. Soc. 2003, 125, 286, doi:10.1021/ja021010y" },
    Species { name: "tropylium", smiles: "[CH+]1C=CC=CC=C1", atom: 0, family: Carbocation, parameter: E(-3.72), solvent: NotGiven, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "9-phenylfluorenylium", smiles: "c1ccc(cc1)[C+]1c2ccccc2-c2ccccc12", atom: 6, family: Carbocation, parameter: E(2.41), solvent: Dichloromethane, source: "Chem. Eur. J. 2017, 23, 623, doi:10.1002/chem.201603963" },
    Species { name: "methoxy(phenyl)methylium", smiles: "CO[CH+]c1ccccc1", atom: 2, family: Carbocation, parameter: E(2.97), solvent: NotGiven, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "1,3-dithian-2-ylium", smiles: "C1CS[CH+]SC1", atom: 3, family: Carbocation, parameter: E(-2.14), solvent: NotGiven, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "PhCH=NMe2+", smiles: "C[N+](C)=Cc1ccccc1", atom: 3, family: Iminium, parameter: E(-9.27), solvent: Acetonitrile, source: "J. Am. Chem. Soc. 2013, 135, 6579, doi:10.1021/ja401106x" },
    Species { name: "PhCH=CHCH=NMe2+", smiles: "C[N+](C)=C/C=C/c1ccccc1", atom: 3, family: Iminium, parameter: E(-9.20), solvent: NotGiven, source: "Angew. Chem. Int. Ed. 2008, 47, 8723, doi:10.1002/anie.200802889" },
    Species { name: "CH2=NMe2+", smiles: "C[N+](C)=C", atom: 3, family: Iminium, parameter: E(-6.69), solvent: NotGiven, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "N-methylacridinium", smiles: "C[n+]1c2ccccc2cc2ccccc21", atom: 8, family: Iminium, parameter: E(-7.15), solvent: NotGiven, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "ethyl acrylate", smiles: "C=CC(=O)OCC", atom: 0, family: MichaelAcceptor, parameter: E(-19.07), solvent: Dmso, source: "J. Am. Chem. Soc. 2017, 139, 13318, doi:10.1021/jacs.7b05106" },
    Species { name: "acrylonitrile", smiles: "C=CC#N", atom: 0, family: MichaelAcceptor, parameter: E(-19.05), solvent: Dmso, source: "J. Am. Chem. Soc. 2017, 139, 13318, doi:10.1021/jacs.7b05106" },
    Species { name: "methyl vinyl ketone", smiles: "C=CC(C)=O", atom: 0, family: MichaelAcceptor, parameter: E(-16.76), solvent: Dmso, source: "J. Am. Chem. Soc. 2017, 139, 13318, doi:10.1021/jacs.7b05106" },
    Species { name: "N,N-dimethylacrylamide", smiles: "C=CC(=O)N(C)C", atom: 0, family: MichaelAcceptor, parameter: E(-23.54), solvent: Dmso, source: "J. Am. Chem. Soc. 2017, 139, 13318, doi:10.1021/jacs.7b05106" },
    Species { name: "phenyl vinyl sulfone", smiles: "C=CS(=O)(=O)c1ccccc1", atom: 0, family: MichaelAcceptor, parameter: E(-18.36), solvent: Dmso, source: "J. Am. Chem. Soc. 2017, 139, 13318, doi:10.1021/jacs.7b05106" },
    Species { name: "cyclohexenone", smiles: "O=C1C=CCCC1", atom: 3, family: MichaelAcceptor, parameter: E(-22.10), solvent: Dmso, source: "Chem. Sci. 2021, 12, 4850, doi:10.1039/D0SC06628A" },
    Species { name: "3-methylcyclohexenone", smiles: "O=C1C=C(C)CCC1", atom: 3, family: MichaelAcceptor, parameter: E(-29.60), solvent: Dmso, source: "Chem. Sci. 2021, 12, 4850, doi:10.1039/D0SC06628A" },
    Species { name: "N-methylmaleimide", smiles: "CN1C(=O)C=CC1=O", atom: 4, family: MichaelAcceptor, parameter: E(-14.07), solvent: Dmso, source: "Eur. J. Org. Chem. 2014, 2956, doi:10.1002/ejoc.201301779" },
    Species { name: "fumaronitrile", smiles: "N#C/C=C/C#N", atom: 2, family: MichaelAcceptor, parameter: E(-15.71), solvent: Dmso, source: "Eur. J. Org. Chem. 2014, 2956, doi:10.1002/ejoc.201301779" },
    Species { name: "ethyl cinnamate", smiles: "CCOC(=O)/C=C/c1ccccc1", atom: 6, family: MichaelAcceptor, parameter: E(-24.52), solvent: Dmso, source: "J. Am. Chem. Soc. 2017, 139, 13318, doi:10.1021/jacs.7b05106" },
    Species { name: "chalcone", smiles: "O=C(/C=C/c1ccccc1)c1ccccc1", atom: 3, family: MichaelAcceptor, parameter: E(-19.39), solvent: Dmso, source: "J. Am. Chem. Soc. 2017, 139, 13318, doi:10.1021/jacs.7b05106" },
    Species { name: "ethenesulfonyl fluoride", smiles: "C=CS(=O)(=O)F", atom: 0, family: MichaelAcceptor, parameter: E(-12.09), solvent: Dmso, source: "Angew. Chem. Int. Ed. 2016, 55, 12664, doi:10.1002/anie.201601875" },
    Species { name: "diethyl benzylidenemalonate", smiles: "CCOC(=O)C(=Cc1ccccc1)C(=O)OCC", atom: 6, family: MichaelAcceptor, parameter: E(-20.55), solvent: NotGiven, source: "Chem. Eur. J. 2008, 14, 9675, doi:10.1002/chem.200801277" },
    Species { name: "benzylidenemalononitrile", smiles: "N#CC(C#N)=Cc1ccccc1", atom: 5, family: MichaelAcceptor, parameter: E(-9.42), solvent: NotGiven, source: "J. Org. Chem. 2003, 68, 6880, doi:10.1021/jo0344182" },
    Species { name: "tol(t-Bu)2QM", smiles: "Cc1ccc(cc1)C=C1C=C(C(C)(C)C)C(=O)C(=C1)C(C)(C)C", atom: 7, family: MichaelAcceptor, parameter: E(-15.83), solvent: NotGiven, source: "Angew. Chem. Int. Ed. 2002, 41, 91, doi:10.1002/1521-3773(20020104)41:1<91::AID-ANIE91>3.0.CO;2-P" },
    Species { name: "1,4-benzoquinone", smiles: "O=C1C=CC(=O)C=C1", atom: 2, family: MichaelAcceptor, parameter: E(-16.19), solvent: NotGiven, source: "J. Am. Chem. Soc. 2014, 136, 11499, doi:10.1021/ja505613b" },
    Species { name: "benzaldehyde", smiles: "O=Cc1ccccc1", atom: 1, family: Carbonyl, parameter: E(-12.90), solvent: Dmso, source: "J. Am. Chem. Soc. 2018, 140, 5500, doi:10.1021/jacs.8b01657" },
    Species { name: "cyclohexanone", smiles: "O=C1CCCCC1", atom: 1, family: Carbonyl, parameter: E(-19.90), solvent: Dmso, source: "J. Am. Chem. Soc. 2018, 140, 5500, doi:10.1021/jacs.8b01657" },
    Species { name: "1,3,5-trinitrobenzene", smiles: "O=[N+]([O-])c1cc(cc(c1)[N+](=O)[O-])[N+](=O)[O-]", atom: 4, family: ElectronPoorArene, parameter: E(-13.19), solvent: NotGiven, source: "J. Org. Chem. 2005, 70, 6242, doi:10.1021/jo0505526" },
    Species { name: "4,6-dinitrobenzofurazan", smiles: "O=[N+]([O-])c1cc([N+](=O)[O-])c2nonc2c1", atom: 14, family: ElectronPoorArene, parameter: E(-5.46), solvent: NotGiven, source: "J. Org. Chem. 2005, 70, 6242, doi:10.1021/jo0505526" },
];

/// The validation set: species of the database that are not in
/// [`SPECIES`]. The parameters of the score are fitted to [`SPECIES`] only.
/// This set checks that a change to the score also improves species that
/// the fit did not see. Each row cites the paper that the database gives
/// for the value.
#[rustfmt::skip]
const VALIDATION: &[Species] = &[
    Species { name: "(E)-prop-1-enylbenzene", smiles: "C/C=C/c1ccccc1", atom: 1, family: PiBond, parameter: N { n: -0.49, s_n: 1.18 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2012, 134, 13902, doi:10.1021/ja306522b" },
    Species { name: "1-methylcyclohexene", smiles: "CC1=CCCCC1", atom: 2, family: PiBond, parameter: N { n: 0.08, s_n: 1.15 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "α-methylstyrene", smiles: "C=C(C)c1ccccc1", atom: 0, family: PiBond, parameter: N { n: 2.35, s_n: 1.00 }, solvent: Dichloromethane, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "cyclohexa-1,3-diene", smiles: "C1=CCCC=C1", atom: 1, family: PiBond, parameter: N { n: 0.67, s_n: 1.10 }, solvent: Dichloromethane, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "allyltriphenylsilane", smiles: "C=CC[Si](c1ccccc1)(c1ccccc1)c1ccccc1", atom: 0, family: PiBond, parameter: N { n: -0.13, s_n: 1.21 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "(2-phenylallyl)trimethylsilane", smiles: "C=C(c1ccccc1)C[Si](C)(C)C", atom: 0, family: PiBond, parameter: N { n: 5.38, s_n: 0.89 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2014, 20, 1103, doi:10.1002/chem.201303215" },
    Species { name: "2,3-dihydrofuran", smiles: "C1=COCC1", atom: 0, family: PiBond, parameter: N { n: 4.37, s_n: 0.90 }, solvent: Dichloromethane, source: "Eur. J. Org. Chem. 2005, 1760, doi:10.1002/ejoc.200400706" },
    Species { name: "1-(trimethylsiloxy)cyclohexene", smiles: "C1=C(O[Si](C)(C)C)CCCC1", atom: 0, family: PiBond, parameter: N { n: 5.21, s_n: 1.00 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "1-pyrrolidinocyclohexene", smiles: "C1=C(N2CCCC2)CCCC1", atom: 0, family: PiBond, parameter: N { n: 14.91, s_n: 0.86 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2003, 9, 2209, doi:10.1002/chem.200204666" },
    Species { name: "(E)-4-(prop-1-enyl)morpholine", smiles: "C/C=C/N1CCOCC1", atom: 1, family: PiBond, parameter: N { n: 12.06, s_n: 0.80 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2003, 9, 2209, doi:10.1002/chem.200204666" },
    Species { name: "3-methylanisole", smiles: "Cc1cccc(OC)c1", atom: 2, family: Arene, parameter: N { n: 0.13, s_n: 1.27 }, solvent: Dichloromethane, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "1,2-dimethylindole", smiles: "Cn1c(C)cc2ccccc21", atom: 4, family: Arene, parameter: N { n: 6.54, s_n: 1.10 }, solvent: Dichloromethane, source: "J. Org. Chem. 2006, 71, 9088, doi:10.1021/jo0614339" },
    Species { name: "5-methoxyindole", smiles: "COc1ccc2[nH]ccc2c1", atom: 8, family: Arene, parameter: N { n: 6.22, s_n: 1.12 }, solvent: Dichloromethane, source: "J. Org. Chem. 2006, 71, 9088, doi:10.1021/jo0614339" },
    Species { name: "5-cyanoindole", smiles: "N#Cc1ccc2[nH]ccc2c1", atom: 8, family: Arene, parameter: N { n: 2.83, s_n: 1.10 }, solvent: Acetonitrile, source: "J. Org. Chem. 2006, 71, 9088, doi:10.1021/jo0614339" },
    Species { name: "2,5-dimethylpyrrole", smiles: "Cc1ccc(C)[nH]1", atom: 2, family: Arene, parameter: N { n: 8.01, s_n: 0.96 }, solvent: Acetonitrile, source: "Eur. J. Org. Chem. 2008, 2369, doi:10.1002/ejoc.200800092" },
    Species { name: "2-(trimethylsilyl)furan", smiles: "C[Si](C)(C)c1ccco1", atom: 7, family: Arene, parameter: N { n: 2.16, s_n: 1.10 }, solvent: Dichloromethane, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "4-methylpyridine", smiles: "Cc1ccncc1", atom: 4, family: NeutralLonePair, parameter: N { n: 13.70, s_n: 0.67 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2007, 13, 336, doi:10.1002/chem.200600941" },
    Species { name: "4-chloropyridine", smiles: "Clc1ccncc1", atom: 4, family: NeutralLonePair, parameter: N { n: 11.70, s_n: 0.67 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2007, 13, 336, doi:10.1002/chem.200600941" },
    Species { name: "DABCO", smiles: "C1CN2CCN1CC2", atom: 2, family: NeutralLonePair, parameter: N { n: 18.80, s_n: 0.70 }, solvent: Acetonitrile, source: "Angew. Chem. Int. Ed. 2007, 46, 6176, doi:10.1002/anie.200701489" },
    Species { name: "tris(4-methoxyphenyl)phosphine", smiles: "COc1ccc(cc1)P(c1ccc(OC)cc1)c1ccc(OC)cc1", atom: 8, family: NeutralLonePair, parameter: N { n: 16.17, s_n: 0.62 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2005, 11, 917, doi:10.1002/chem.200400696" },
    Species { name: "tetrahydrothiophene", smiles: "C1CCSC1", atom: 3, family: NeutralLonePair, parameter: N { n: 13.10, s_n: 0.72 }, solvent: Dichloromethane, source: "Chem. Eur. J. 2021, 27, 11367, doi:10.1002/chem.202100977" },
    Species { name: "triethylamine", smiles: "CCN(CC)CC", atom: 2, family: NeutralLonePair, parameter: N { n: 17.30, s_n: 0.52 }, solvent: Dichloromethane, source: "J. Phys. Org. Chem. 2010, 23, 1029, doi:10.1002/poc.1707" },
    Species { name: "4-methoxyaniline", smiles: "COc1ccc(N)cc1", atom: 6, family: NeutralLonePair, parameter: N { n: 13.42, s_n: 0.73 }, solvent: Acetonitrile, source: "J. Org. Chem. 2007, 72, 3679, doi:10.1021/jo062586z" },
    Species { name: "ethylamine", smiles: "CCN", atom: 2, family: LonePairInWater, parameter: N { n: 12.87, s_n: 0.58 }, solvent: Water, source: "J. Org. Chem. 2007, 72, 3679, doi:10.1021/jo062586z" },
    Species { name: "dimethylamine", smiles: "CNC", atom: 1, family: LonePairInWater, parameter: N { n: 17.12, s_n: 0.50 }, solvent: Water, source: "J. Org. Chem. 2007, 72, 3679, doi:10.1021/jo062586z" },
    Species { name: "morpholine", smiles: "C1COCCN1", atom: 5, family: LonePairInWater, parameter: N { n: 15.62, s_n: 0.54 }, solvent: Water, source: "J. Org. Chem. 2007, 72, 3679, doi:10.1021/jo062586z" },
    Species { name: "4-(dimethylamino)pyridine (water)", smiles: "CN(C)c1ccncc1", atom: 6, family: LonePairInWater, parameter: N { n: 13.19, s_n: 0.56 }, solvent: Water, source: "Chem. Eur. J. 2007, 13, 336, doi:10.1002/chem.200600941" },
    Species { name: "2,2,2-trifluoroethoxide", smiles: "[O-]CC(F)(F)F", atom: 0, family: LonePairInWater, parameter: N { n: 12.66, s_n: 0.59 }, solvent: Water, source: "J. Am. Chem. Soc. 2003, 125, 286, doi:10.1021/ja021010y" },
    Species { name: "cysteine dianion", smiles: "NC(C[S-])C(=O)[O-]", atom: 3, family: LonePairInWater, parameter: N { n: 23.43, s_n: 0.42 }, solvent: Water, source: "Org. Biomol. Chem. 2007, 5, 3814, doi:10.1039/b713778h" },
    Species { name: "Meldrum's acid anion", smiles: "CC1(C)OC(=O)[CH-]C(=O)O1", atom: 6, family: AnionInDmso, parameter: N { n: 13.91, s_n: 0.86 }, solvent: Dmso, source: "Angew. Chem. Int. Ed. 2002, 41, 91, doi:10.1002/1521-3773(20020104)41:1<91::AID-ANIE91>3.0.CO;2-P" },
    Species { name: "dimedone anion", smiles: "CC1(C)CC(=O)[CH-]C(=O)C1", atom: 6, family: AnionInDmso, parameter: N { n: 16.27, s_n: 0.77 }, solvent: Dmso, source: "Angew. Chem. Int. Ed. 2002, 41, 91, doi:10.1002/1521-3773(20020104)41:1<91::AID-ANIE91>3.0.CO;2-P" },
    Species { name: "ethyl acetoacetate anion", smiles: "CC(=O)[CH-]C(=O)OCC", atom: 3, family: AnionInDmso, parameter: N { n: 18.82, s_n: 0.69 }, solvent: Dmso, source: "Angew. Chem. Int. Ed. 2002, 41, 91, doi:10.1002/1521-3773(20020104)41:1<91::AID-ANIE91>3.0.CO;2-P" },
    Species { name: "nitroethane anion", smiles: "C[CH-][N+](=O)[O-]", atom: 1, family: AnionInDmso, parameter: N { n: 21.54, s_n: 0.62 }, solvent: Dmso, source: "J. Org. Chem. 2003, 68, 6880, doi:10.1021/jo0344182" },
    Species { name: "phenylnitromethane anion", smiles: "[O-][N+](=O)[CH-]c1ccccc1", atom: 3, family: AnionInDmso, parameter: N { n: 18.29, s_n: 0.71 }, solvent: Dmso, source: "J. Org. Chem. 2004, 69, 7565, doi:10.1021/jo048773j" },
    Species { name: "deoxybenzoin anion", smiles: "O=C([CH-]c1ccccc1)c1ccccc1", atom: 2, family: AnionInDmso, parameter: N { n: 23.15, s_n: 0.60 }, solvent: Dmso, source: "Chem. Eur. J. 2015, 21, 875, doi:10.1002/chem.201404500" },
    Species { name: "benzyl phenyl sulfone anion", smiles: "O=S(=O)([CH-]c1ccccc1)c1ccccc1", atom: 3, family: AnionInDmso, parameter: N { n: 25.77, s_n: 0.56 }, solvent: Dmso, source: "Chem. Eur. J. 2015, 21, 875, doi:10.1002/chem.201404500" },
    Species { name: "4-methylthiophenolate", smiles: "Cc1ccc([S-])cc1", atom: 5, family: AnionInDmso, parameter: N { n: 24.35, s_n: 0.69 }, solvent: Dmso, source: "J. Org. Chem. 2021, 86, 5965, doi:10.1021/acs.joc.1c00025" },
    Species { name: "4-cyanophenolate", smiles: "N#Cc1ccc([O-])cc1", atom: 6, family: AnionInDmso, parameter: N { n: 18.78, s_n: 0.57 }, solvent: Dmso, source: "J. Org. Chem. 2019, 84, 8837, doi:10.1021/acs.joc.9b01485" },
    Species { name: "imidazolide", smiles: "[n-]1ccnc1", atom: 0, family: AnionInDmso, parameter: N { n: 21.09, s_n: 0.51 }, solvent: Dmso, source: "Chem. Eur. J. 2012, 18, 127, doi:10.1002/chem.201102411" },
    Species { name: "(pcp)2CH+", smiles: "Clc1ccc(cc1)[CH+]c1ccc(Cl)cc1", atom: 7, family: Benzhydrylium, parameter: E(5.48), solvent: NotGiven, source: "J. Am. Chem. Soc. 2012, 134, 13902, doi:10.1021/ja306522b" },
    Species { name: "tol(Ph)CH+", smiles: "Cc1ccc(cc1)[CH+]c1ccccc1", atom: 7, family: Benzhydrylium, parameter: E(4.43), solvent: NotGiven, source: "J. Am. Chem. Soc. 2012, 134, 13902, doi:10.1021/ja306522b" },
    Species { name: "(fur)2CH+", smiles: "[CH+](c1ccc2OCCc2c1)c1ccc2OCCc2c1", atom: 0, family: Benzhydrylium, parameter: E(-1.36), solvent: NotGiven, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "(pyr)2CH+", smiles: "[CH+](c1ccc(cc1)N1CCCC1)c1ccc(cc1)N1CCCC1", atom: 0, family: Benzhydrylium, parameter: E(-7.69), solvent: NotGiven, source: "J. Am. Chem. Soc. 2001, 123, 9500, doi:10.1021/ja010890y" },
    Species { name: "(tfm)2CH+", smiles: "[CH+](c1ccc(cc1)C(F)(F)F)c1ccc(cc1)C(F)(F)F", atom: 0, family: Benzhydrylium, parameter: E(7.96), solvent: NotGiven, source: "J. Am. Chem. Soc. 2012, 134, 13902, doi:10.1021/ja306522b" },
    Species { name: "dibenzotropylium", smiles: "[CH+]1c2ccccc2C=Cc2ccccc21", atom: 0, family: Carbocation, parameter: E(-0.63), solvent: Dichloromethane, source: "Liebigs Ann. 1995, 2005, doi:10.1002/jlac.1995199511281" },
    Species { name: "9-(4-methoxyphenyl)fluorenylium", smiles: "COc1ccc(cc1)[C+]1c2ccccc2-c2ccccc12", atom: 8, family: Carbocation, parameter: E(0.85), solvent: Dichloromethane, source: "Chem. Eur. J. 2017, 23, 623, doi:10.1002/chem.201603963" },
    Species { name: "methoxy(4-methoxyphenyl)methylium", smiles: "CO[CH+]c1ccc(OC)cc1", atom: 2, family: Carbocation, parameter: E(0.14), solvent: NotGiven, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "2-phenyl-1,3-dithian-2-ylium", smiles: "[C+]1(c2ccccc2)SCCCS1", atom: 0, family: Carbocation, parameter: E(-6.43), solvent: NotGiven, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "CH2=N(Me)Ph+", smiles: "C[N+](=C)c1ccccc1", atom: 2, family: Iminium, parameter: E(-5.17), solvent: NotGiven, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "Vilsmeier ion", smiles: "C/[N+](C)=C/Cl", atom: 3, family: Iminium, parameter: E(-5.77), solvent: NotGiven, source: "Acc. Chem. Res. 2003, 36, 66, doi:10.1021/ar020094c" },
    Species { name: "4-MeOC6H4CH=NMe2+", smiles: "C/[N+](C)=C/c1ccc(OC)cc1", atom: 3, family: Iminium, parameter: E(-10.69), solvent: Acetonitrile, source: "J. Am. Chem. Soc. 2013, 135, 6579, doi:10.1021/ja401106x" },
    Species { name: "PhCH=CHCH=N(CH2)4+", smiles: "C1CC[N+](C1)=C/C=C/c1ccccc1", atom: 5, family: Iminium, parameter: E(-9.80), solvent: NotGiven, source: "Angew. Chem. Int. Ed. 2008, 47, 8723, doi:10.1002/anie.200802889" },
    Species { name: "maleic anhydride", smiles: "O=C1C=CC(=O)O1", atom: 2, family: MichaelAcceptor, parameter: E(-11.31), solvent: Dmso, source: "Eur. J. Org. Chem. 2014, 2956, doi:10.1002/ejoc.201301779" },
    Species { name: "diethyl fumarate", smiles: "CCOC(=O)/C=C/C(=O)OCC", atom: 5, family: MichaelAcceptor, parameter: E(-17.79), solvent: Dmso, source: "Eur. J. Org. Chem. 2014, 2956, doi:10.1002/ejoc.201301779" },
    Species { name: "benzylidene Meldrum's acid", smiles: "CC1(C)OC(=O)C(=Cc2ccccc2)C(=O)O1", atom: 7, family: MichaelAcceptor, parameter: E(-9.15), solvent: NotGiven, source: "J. Org. Chem. 2008, 73, 2738, doi:10.1021/jo702590s" },
    Species { name: "2-benzylideneindan-1,3-dione", smiles: "O=C1C(=Cc2ccccc2)C(=O)c2ccccc12", atom: 3, family: MichaelAcceptor, parameter: E(-10.11), solvent: NotGiven, source: "Org. Biomol. Chem. 2007, 5, 3020, doi:10.1039/b708025e" },
    Species { name: "phenyl vinyl ketone", smiles: "C=CC(=O)c1ccccc1", atom: 0, family: MichaelAcceptor, parameter: E(-15.25), solvent: Dmso, source: "J. Am. Chem. Soc. 2017, 139, 13318, doi:10.1021/jacs.7b05106" },
    Species { name: "cinnamonitrile", smiles: "N#C/C=C/c1ccccc1", atom: 3, family: MichaelAcceptor, parameter: E(-24.60), solvent: Dmso, source: "J. Am. Chem. Soc. 2017, 139, 13318, doi:10.1021/jacs.7b05106" },
    Species { name: "(t-Bu)2QM", smiles: "C=C1C=C(C(C)(C)C)C(=O)C(=C1)C(C)(C)C", atom: 0, family: MichaelAcceptor, parameter: E(-11.17), solvent: NotGiven, source: "Chem. Eur. J. 2025, 31, e202501224, doi:10.1002/chem.202501224" },
    Species { name: "cyclobutanone", smiles: "O=C1CCC1", atom: 1, family: Carbonyl, parameter: E(-17.50), solvent: Dmso, source: "J. Am. Chem. Soc. 2018, 140, 5500, doi:10.1021/jacs.8b01657" },
    Species { name: "cyclopentanone", smiles: "O=C1CCCC1", atom: 1, family: Carbonyl, parameter: E(-21.00), solvent: Dmso, source: "J. Am. Chem. Soc. 2018, 140, 5500, doi:10.1021/jacs.8b01657" },
    Species { name: "pentan-2-one", smiles: "CCCC(C)=O", atom: 3, family: Carbonyl, parameter: E(-22.30), solvent: Dmso, source: "J. Am. Chem. Soc. 2018, 140, 5500, doi:10.1021/jacs.8b01657" },
    Species { name: "2,4-dinitrothiophene", smiles: "O=[N+]([O-])c1cc(sc1)[N+](=O)[O-]", atom: 7, family: ElectronPoorArene, parameter: E(-12.33), solvent: NotGiven, source: "J. Org. Chem. 2005, 70, 6242, doi:10.1021/jo0505526" },
];

/// The lowest score that `reactive_sites` lists.
const LEAST: f64 = 0.05;

/// The largest difference, in units of N or E, between the parameter and
/// the value that the score estimates. A larger difference is a deviation.
/// Five units is a factor of about 10⁵ in the rate constant. The value is
/// large because the score is a rough estimate from a few rules.
const TOLERANCE: f64 = 5.0;

impl Species {
    /// Calls `f` with the reactant of the species and its reactive sites.
    fn with_sites<T>(&self, f: impl FnOnce(&Reactant, &ReactiveSites) -> T) -> T {
        let mol = smiles::parse(self.smiles)
            .unwrap_or_else(|e| panic!("{}: {e}", self.name))
            .into_molecule();
        let reactant = Reactant::new(&mol).unwrap();
        f(&reactant, &reactive_sites(&reactant))
    }

    /// The score of the atom of the parameter, or zero if it is not listed.
    fn score(&self) -> f64 {
        self.with_sites(|_, sites| {
            sites
                .of(self.parameter.role())
                .iter()
                .find(|site| site.atom.index() == self.atom)
                .map_or(0.0, |site| site.score)
        })
    }

    /// Returns `true` if the strongest site of the role of the parameter
    /// is the atom of the parameter, an atom in its symmetry class, or an
    /// atom with the same score.
    fn strongest_is_expected(&self) -> bool {
        let score = self.score();
        self.with_sites(|reactant, sites| {
            let expected = reactant
                .molecule()
                .atoms()
                .nth(self.atom)
                .unwrap_or_else(|| panic!("{}: no atom {}", self.name, self.atom))
                .id();
            let symmetry = reactant.symmetry();
            sites.strongest(self.parameter.role()).is_some_and(|best| {
                symmetry.class(best.atom) == symmetry.class(expected) || best.score == score
            })
        })
    }

    /// The range of values of N or E that the score estimates. The score
    /// is `(N + 8) / 30` or `(E + 32) / 40`, clipped to 1. A site that is
    /// not listed has a score below [`LEAST`].
    fn estimate(&self) -> (f64, f64) {
        let (least, span) = match self.parameter {
            N { .. } => (-8.0, 30.0),
            E(_) => (-32.0, 40.0),
        };
        match self.score() {
            0.0 => (f64::NEG_INFINITY, least + span * LEAST),
            1.0 => (least + span, f64::INFINITY),
            score => (least + span * score, least + span * score),
        }
    }

    /// The estimate minus the parameter, or zero if the parameter is in
    /// the range of the estimate.
    fn deviation(&self) -> f64 {
        let (low, high) = self.estimate();
        let value = self.parameter.value();
        if value < low {
            low - value
        } else if value > high {
            high - value
        } else {
            0.0
        }
    }
}

/// Returns the rank of each of `values`, from 0. Equal values get the
/// mean of their ranks.
fn ranks(values: &[f64]) -> Vec<f64> {
    values
        .iter()
        .map(|value| {
            let below = values.iter().filter(|other| *other < value).count();
            let equal = values.iter().filter(|other| *other == value).count();
            below as f64 + (equal - 1) as f64 / 2.0
        })
        .collect()
}

/// Returns the Spearman rank correlation of `a` and `b`: the Pearson
/// correlation of their ranks.
fn spearman(a: &[f64], b: &[f64]) -> f64 {
    let (a, b) = (ranks(a), ranks(b));
    let mean = |x: &[f64]| x.iter().sum::<f64>() / x.len() as f64;
    let (mean_a, mean_b) = (mean(&a), mean(&b));
    let covariance: f64 = a
        .iter()
        .zip(&b)
        .map(|(x, y)| (x - mean_a) * (y - mean_b))
        .sum();
    let spread = |x: &[f64], m: f64| x.iter().map(|v| (v - m).powi(2)).sum::<f64>().sqrt();
    covariance / (spread(&a, mean_a) * spread(&b, mean_b))
}

/// The families whose rank correlation is tested, alone or together, with
/// the lowest correlation that the test accepts. Each threshold is the
/// correlation that the scores had when the test was written, rounded
/// down to a multiple of 0.05. A change to the scores that lowers a
/// correlation must therefore change its threshold on purpose.
///
/// The correlation is low for the lone pairs because the score has one
/// value for each kind of lone pair: every amine is 14 on the scale, every
/// pyridine 12 and every phosphine 15. In the database, the values of the
/// amines in water span 9.5 (ammonia) to 18.3 (azepane).
const CORRELATIONS: &[(&str, &[Family], f64)] = &[
    ("π bonds", &[PiBond], 0.50),
    ("arenes", &[Arene], 0.55),
    ("π bonds and arenes", &[PiBond, Arene], 0.55),
    ("neutral lone pairs", &[NeutralLonePair], 0.15),
    ("lone pairs in water", &[LonePairInWater], 0.30),
    ("anions in DMSO", &[AnionInDmso], 0.20),
    ("benzhydrylium ions", &[Benzhydrylium], 0.95),
    ("cations", &[Benzhydrylium, Carbocation, Iminium], 0.40),
    ("Michael acceptors", &[MichaelAcceptor], 0.35),
];

/// The lowest correlations that the test accepts on [`VALIDATION`], in the
/// same way as [`CORRELATIONS`]. A family with fewer than five species in
/// [`VALIDATION`] is not tested.
const VALIDATION_CORRELATIONS: &[(&str, &[Family], f64)] = &[
    ("π bonds", &[PiBond], 0.75),
    ("arenes", &[Arene], 0.65),
    ("π bonds and arenes", &[PiBond, Arene], 0.85),
    ("neutral lone pairs", &[NeutralLonePair], 0.65),
    ("lone pairs in water", &[LonePairInWater], 0.20),
    ("anions in DMSO", &[AnionInDmso], 0.60),
    ("benzhydrylium ions", &[Benzhydrylium], 0.95),
    ("cations", &[Benzhydrylium, Carbocation, Iminium], 0.35),
    ("Michael acceptors", &[MichaelAcceptor], 0.35),
];

/// Returns the members of `rows` that are in one of `families`.
fn members<'a>(rows: &'a [Species], families: &[Family]) -> Vec<&'a Species> {
    rows.iter()
        .filter(|species| families.contains(&species.family))
        .collect()
}

/// Returns the Spearman rank correlation between the parameter and the
/// score of `members`.
fn correlation(members: &[&Species]) -> f64 {
    let values: Vec<f64> = members.iter().map(|s| s.parameter.value()).collect();
    let scores: Vec<f64> = members.iter().map(|s| s.score()).collect();
    spearman(&values, &scores)
}

/// Returns the mean absolute deviation of `members`, in units of N or E.
fn mean_error(members: &[&Species]) -> f64 {
    members.iter().map(|s| s.deviation().abs()).sum::<f64>() / members.len() as f64
}

/// Returns the correlations of `rows` that are below their limits in
/// `limits`, and prints each correlation.
fn low_correlations(
    rows: &[Species],
    limits: &[(&'static str, &[Family], f64)],
) -> Vec<(&'static str, f64, f64)> {
    let found: Vec<(&str, f64, f64)> = limits
        .iter()
        .map(|&(name, families, least)| (name, correlation(&members(rows, families)), least))
        .collect();
    for (name, rho, least) in &found {
        println!("{name}: {rho:.3} (at least {least:.2})");
    }
    found
        .into_iter()
        .filter(|(_, rho, least)| rho < least)
        .collect()
}

#[test]
fn the_score_ranks_each_family() {
    let low = low_correlations(SPECIES, CORRELATIONS);
    assert!(low.is_empty(), "{low:?}");
}

#[test]
fn the_score_ranks_each_family_of_the_validation_set() {
    let low = low_correlations(VALIDATION, VALIDATION_CORRELATIONS);
    assert!(low.is_empty(), "{low:?}");
}

/// Prints the mean absolute deviation and the rank correlation of each
/// family, for [`SPECIES`] and for [`VALIDATION`]. Run it with
/// `--nocapture` to compare two versions of the score.
#[test]
fn report() {
    let all = [
        PiBond,
        Arene,
        NeutralLonePair,
        LonePairInWater,
        AnionInDmso,
        Benzhydrylium,
        Carbocation,
        Iminium,
        MichaelAcceptor,
        Carbonyl,
        ElectronPoorArene,
    ];
    let groups: Vec<(String, Vec<Family>)> = all
        .iter()
        .map(|family| (format!("{family:?}"), vec![*family]))
        .chain(
            CORRELATIONS
                .iter()
                .filter(|(_, families, _)| families.len() > 1)
                .map(|(name, families, _)| ((*name).to_owned(), families.to_vec())),
        )
        .chain(std::iter::once(("all".to_owned(), all.to_vec())))
        .collect();
    println!("family | fit n, error, ρ | validation n, error, ρ");
    for (name, families) in &groups {
        let line: Vec<String> = [SPECIES, VALIDATION]
            .iter()
            .map(|rows| {
                let found = members(rows, families);
                match found.len() {
                    0 => "-".to_owned(),
                    n if n < 3 || name == "all" => format!("{n}, {:.2}, -", mean_error(&found)),
                    n => format!("{n}, {:.2}, {:.2}", mean_error(&found), correlation(&found)),
                }
            })
            .collect();
        println!("{name} | {} | {}", line[0], line[1]);
    }
}

/// The species whose score estimates a value more than [`TOLERANCE`] from
/// the parameter are listed in [`DEVIATIONS`].
/// The reason for the deviation of the allylsilanes.
const BETA_SILICON: &str = "the model has no β-silicon effect. The Hückel model counts a CH2 group \
     as an alkyl donor only if it has no bond to an atom other than carbon or hydrogen, so a CH2–Si \
     group donates nothing. Allyltrimethylsilane scores as ethene";

/// The reason for the deviation of the stabilised carbanions.
const CARBANION: &str = "a carbanion in a π system is scored by the delocalisation energy of its \
     pair, on the scale of neutral π nucleophiles. The scale has no correction for the negative \
     charge, as the electrophile scale has for a positive charge (+20)";

/// The reason for the deviation of the thiophenes.
const THIOPHENE: &str = "the Hückel parameters of sulfur make thiophene more reactive than furan. \
     The measured order is the reverse";

/// The reason for the deviation of the phenolates.
const PHENOLATE: &str = "the penalty for the delocalisation of an oxygen lone pair (HELD) is too \
     large for an anion. Phenolate scores 7.5 units below an alkoxide, but in DMSO it is a strong \
     nucleophile";

/// The reason for the deviation of the iminium ions.
const IMINIUM: &str = "the cation correction (+20) is the same as for a carbocation, but the \
     nitrogen of an iminium ion holds most of the positive charge";

/// The reason for the deviation of the acceptors with a phenyl group on
/// the β carbon.
const BETA_PHENYL: &str = "a phenyl group on the β carbon lowers the score of that carbon too much. \
     The Hückel model counts the full conjugation with the ring as lost when the nucleophile adds";

/// The reasons for the deviations, in the order of [`SPECIES`].
const DEVIATIONS: &[(&str, &str)] = &[
    (
        "2-chloropropene",
        "the model treats the chlorine as a π donor. Its inductive effect makes the alkene less \
         nucleophilic than propene, by 1.2 units",
    ),
    ("allyltrimethylsilane", BETA_SILICON),
    ("(2-methylallyl)trimethylsilane", BETA_SILICON),
    ("prenyltrimethylsilane", BETA_SILICON),
    (
        "1-pyrrolidinocyclopentene",
        "every enamine of a cyclic ketone scores 10.8. The model does not see the stronger \
         donation of a pyrrolidine nitrogen, or the effect of the size of the ring",
    ),
    ("(E)-4-styrylmorpholine", BETA_PHENYL),
    ("thiophene", THIOPHENE),
    ("2-methylthiophene", THIOPHENE),
    (
        "triphenyl phosphite",
        "every phosphorus lone pair is 15 on the scale. The score does not see the electron \
         withdrawal of the aryloxy groups",
    ),
    (
        "quinuclidine",
        "every amine is 14 on the scale. Quinuclidine is an unhindered tertiary amine and is \
         6.5 units more nucleophilic",
    ),
    (
        "hydroxide",
        "water solvates hydroxide strongly. The value of an oxygen anion (17) fits an alkoxide in \
         its alcohol. The score ignores the solvent",
    ),
    (
        "sulfite",
        "the charges are on the oxygens, so the sulfur gets the value of a neutral sulfur with a \
         double bond (12), as in a thioamide, minus the delocalisation of its lone pair into the \
         S=O bond. The estimate of N is 2.5. The database means the sulfur",
    ),
    ("phenolate", PHENOLATE),
    ("4-nitrophenolate", PHENOLATE),
    (
        "azide",
        "a terminal nitrogen of azide gets the value of a nitrogen anion (20) minus 8 for the \
         cumulated double bond. The measured value in DMSO is 20.5",
    ),
    ("diethyl malonate anion", CARBANION),
    ("acetylacetonate", CARBANION),
    ("malononitrile anion", CARBANION),
    ("nitromethane anion", CARBANION),
    (
        "(dma)2CH+",
        "the scores of the benzhydrylium ions span 0.78 to 1, which is −1 to 8 on the scale of E. \
         The measured values span −10 to 8. The ranking is correct, but the scale is too narrow",
    ),
    (
        "tritylium",
        "the three phenyl groups of the tritylium ion are twisted out of the plane. The Hückel \
         model assumes a planar ion, so it makes the ion too stable",
    ),
    (
        "tropylium",
        "the ring carbons get the small correction of an aromatic cation (+8). The seven carbons \
         are equivalent, but their scores (0.47 to 0.51) depend on where the SMILES puts the charge",
    ),
    (
        "methoxy(phenyl)methylium",
        "the model makes the ether oxygen too strong a donor to the cation",
    ),
    (
        "1,3-dithian-2-ylium",
        "the model makes the sulfur atoms too weak donors to the cation",
    ),
    ("PhCH=NMe2+", IMINIUM),
    ("CH2=NMe2+", IMINIUM),
    (
        "fumaronitrile",
        "the Hückel model counts the conjugation of the nitrile on the carbon that the nucleophile \
         bonds to as lost, and it has no inductive effect of that nitrile",
    ),
    ("chalcone", BETA_PHENYL),
    (
        "ethenesulfonyl fluoride",
        "the model has no inductive effect of the fluorine. The β carbon scores as that of a \
         vinyl sulfone",
    ),
    ("benzylidenemalononitrile", BETA_PHENYL),
    (
        "benzaldehyde",
        "the phenyl group lowers the score of the C=O carbon to that of a ketone. The measured E \
         of benzaldehyde is 7 units above that of cyclohexanone",
    ),
    (
        "1,3,5-trinitrobenzene",
        "the aromatic correction (−0.5 in the cost) makes an electron-poor arene too reactive",
    ),
];

#[test]
fn the_score_estimates_the_parameter() {
    let found: Vec<&Species> = SPECIES
        .iter()
        .filter(|species| species.deviation().abs() > TOLERANCE)
        .collect();
    let report: Vec<String> = found
        .iter()
        .map(|s| {
            let (low, high) = s.estimate();
            format!(
                "{}: {:?}, estimate {low:.1} to {high:.1}, off by {:+.1}",
                s.name,
                s.parameter,
                s.deviation()
            )
        })
        .collect();
    let names: Vec<&str> = found.iter().map(|species| species.name).collect();
    let expected: Vec<&str> = DEVIATIONS.iter().map(|&(name, _)| name).collect();
    assert_eq!(names, expected, "{report:#?}");
}

/// The reason that an enol ether or an enamine reacts at the heteroatom.
const HETEROATOM: &str = "the lone pair of the heteroatom scores above the carbon. Two methyl groups \
     on the nucleophilic carbon lower the score of the carbon";

/// The reason that a substituted benzene reacts at another position.
const STERIC: &str = "the model puts the position ortho to a substituent, or between two \
     substituents, above the position that the database means. The score ignores steric \
     hindrance";

/// The reason that a carbanion reacts at a heteroatom.
const CARBANION_SITE: &str = "the carbon scores far below the oxygens or the nitrogens of the same \
     anion. See the deviation of the carbanions";

/// The reason that an acceptor with a phenyl group on the β carbon reacts
/// at the ring.
const RING: &str = "a carbon of the phenyl ring scores above the β carbon. The aromatic correction \
     (−0.5 in the cost) applies to the ring carbons, which share the π system of the acceptor";

/// The species whose strongest site is not the atom of the parameter, in
/// the order of [`SPECIES`], with the reason.
const OTHER_SITES: &[(&str, &str)] = &[
    (
        "prenyltrimethylsilane",
        "the electrophile bonds to the γ carbon, which gives a cation β to the silicon. The model \
         has no β-silicon effect and treats the molecule as a trisubstituted alkene",
    ),
    ("1-ethoxy-2-methylpropene", HETEROATOM),
    ("2-methyl-1-(trimethylsiloxy)propene", HETEROATOM),
    ("4-(2-methylprop-1-enyl)morpholine", HETEROATOM),
    (
        "(E)-4-styrylmorpholine",
        "the nitrogen and the ring carbons score above the β carbon, which has the phenyl group",
    ),
    ("toluene", STERIC),
    ("m-xylene", STERIC),
    (
        "anisole",
        "the oxygen lone pair scores above the ring carbons",
    ),
    ("1,3-dimethoxybenzene", STERIC),
    (
        "sulfite",
        "the sulfur scores below the oxygens. See the deviation of sulfite",
    ),
    ("diethyl malonate anion", CARBANION_SITE),
    ("acetylacetonate", CARBANION_SITE),
    ("malononitrile anion", CARBANION_SITE),
    (
        "tropylium",
        "the carbon that the SMILES writes with the charge scores below its neighbours, although \
         the seven carbons are equivalent",
    ),
    ("ethyl cinnamate", RING),
    ("chalcone", RING),
    (
        "ethenesulfonyl fluoride",
        "the sulfur scores above the β carbon. The value of a sulfonyl fluoride (−14) is too high \
         for the carbanions of the database, which add to the β carbon",
    ),
    ("diethyl benzylidenemalonate", RING),
    ("benzylidenemalononitrile", RING),
];

#[test]
fn the_strongest_site_is_the_site_of_the_parameter() {
    let found: Vec<&str> = SPECIES
        .iter()
        .filter(|species| !species.strongest_is_expected())
        .map(|species| species.name)
        .collect();
    let expected: Vec<&str> = OTHER_SITES.iter().map(|&(name, _)| name).collect();
    assert_eq!(found, expected);
}

#[test]
fn the_table_is_consistent() {
    // Each name is used once, so that the lists above are not ambiguous.
    let mut names: Vec<&str> = SPECIES
        .iter()
        .chain(VALIDATION)
        .map(|species| species.name)
        .collect();
    names.sort_unstable();
    names.dedup();
    assert_eq!(names.len(), SPECIES.len() + VALIDATION.len());
    for species in SPECIES.iter().chain(VALIDATION) {
        // Each family has the values of one solvent, except the neutral
        // lone pairs, which also take values in acetonitrile.
        let solvent_fits = matches!(
            (species.family, species.solvent),
            (PiBond | Arene, Dichloromethane | Acetonitrile)
                | (NeutralLonePair, Dichloromethane | Acetonitrile)
                | (LonePairInWater, Water)
                | (AnionInDmso, Dmso)
                | (
                    Benzhydrylium | Carbocation | Iminium | ElectronPoorArene,
                    NotGiven
                )
                | (Carbocation, Dichloromethane)
                | (Iminium, Acetonitrile)
                | (MichaelAcceptor | Carbonyl, Dmso | NotGiven)
        );
        assert!(solvent_fits, "{}: {:?}", species.name, species.solvent);
        assert!(species.source.contains("doi:10."), "{}", species.name);
        if let N { s_n, .. } = species.parameter {
            assert!((0.3..2.5).contains(&s_n), "{}: sN {s_n}", species.name);
        }
    }
    // The other lists name species of the table.
    for &(name, _) in DEVIATIONS.iter().chain(OTHER_SITES) {
        assert!(names.contains(&name), "{name} is not in the table");
    }
}
