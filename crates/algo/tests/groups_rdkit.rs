//! Compares the functional groups of `functional_groups` with the
//! functional group counters of RDKit (`tests/data/groups_rdkit.tsv`, made
//! by `tests/data/groups_rdkit.py`).

use mm_algo::{FunctionalGroup, functional_groups};
use mm_core::{Element, Molecule};
use mm_parse::smiles;

use mm_algo::GroupKind::*;

const DATA: &str = include_str!("data/groups_rdkit.tsv");

/// Returns the number of oxygens of `group`, other than its first atom, with
/// a hydrogen count of `hydrogens`.
fn oxygens(mol: &Molecule, group: &FunctionalGroup, hydrogens: usize) -> usize {
    group.atoms[1..]
        .iter()
        .map(|&id| mol.atom(id))
        .filter(|atom| atom.element == Element::Oxygen && atom.hydrogen_count() == hydrogens)
        .count()
}

/// Returns 1 if `matches` is true, otherwise 0.
fn one_if(matches: bool) -> usize {
    usize::from(matches)
}

/// Each counter of RDKit, and the number of matches of the counter that
/// mini-mol expects in one group of the molecule.
///
/// Most counters count one kind of group. Four counters count an atom or a
/// bond that is in several kinds of group, by their definition:
///
/// - `fr_Al_OH` counts each OH on a carbon with no C=O: an alcohol, an enol,
///   and each OH of a hemiacetal.
/// - `fr_ether` counts each oxygen with two single bonds to carbons. The
///   oxygen of an ester, an anhydride, an epoxide, an acetal, a hemiacetal
///   and a carbamate is such an oxygen.
/// - `fr_amide` counts each C(=O)–N bond: one in an amide or a carbamate and
///   two in a urea.
/// - `fr_halogen` counts each halogen atom: the halogen of a halide or an
///   acyl halide.
type Counter = fn(&Molecule, &FunctionalGroup) -> usize;

const COUNTERS: &[(&str, Counter)] = &[
    ("fr_Al_OH", |mol, group| match group.kind {
        Alcohol(_) | Enol => 1,
        Hemiacetal => oxygens(mol, group, 1),
        _ => 0,
    }),
    ("fr_Ar_OH", |_, group| one_if(group.kind == Phenol)),
    ("fr_aldehyde", |_, group| one_if(group.kind == Aldehyde)),
    ("fr_ketone", |_, group| one_if(group.kind == Ketone)),
    ("fr_COO", |_, group| one_if(group.kind == CarboxylicAcid)),
    ("fr_ester", |_, group| one_if(group.kind == Ester)),
    ("fr_ether", |mol, group| match group.kind {
        Ether | Epoxide | Ester | Anhydride => 1,
        Acetal | Hemiacetal => oxygens(mol, group, 0),
        // The oxygen of the C=O also has no hydrogen. Do not count it.
        Carbamate => oxygens(mol, group, 0) - 1,
        _ => 0,
    }),
    ("fr_epoxide", |_, group| one_if(group.kind == Epoxide)),
    ("fr_amide", |_, group| match group.kind {
        Amide | Carbamate => 1,
        Urea => 2,
        _ => 0,
    }),
    ("fr_urea", |_, group| one_if(group.kind == Urea)),
    ("fr_Imine", |_, group| one_if(group.kind == Imine)),
    ("fr_oxime", |_, group| one_if(group.kind == Oxime)),
    ("fr_hdrzone", |_, group| one_if(group.kind == Hydrazone)),
    ("fr_nitrile", |_, group| one_if(group.kind == Nitrile)),
    ("fr_nitro", |_, group| one_if(group.kind == Nitro)),
    ("fr_azide", |_, group| one_if(group.kind == Azide)),
    ("fr_isocyan", |_, group| one_if(group.kind == Isocyanate)),
    ("fr_SH", |_, group| one_if(group.kind == Thiol)),
    ("fr_sulfide", |_, group| one_if(group.kind == Sulfide)),
    ("fr_sulfone", |_, group| one_if(group.kind == Sulfone)),
    ("fr_sulfonamd", |_, group| one_if(group.kind == Sulfonamide)),
    ("fr_halogen", |_, group| {
        one_if(matches!(group.kind, Halide | AcylHalide))
    }),
];

// The reasons for the differences. Each SMARTS is that of the counter in
// rdkit/Data/FragmentDescriptors.csv.

const AROMATIC: &str = "RDKit finds the atom in an aromatic ring. The SMARTS has an \
     aliphatic atom (C, N or O) there. mini-mol finds the group in any ring.";

const AROMATICITY_MODEL: &str = "mini-mol finds the ring of the 1,2-benzothiazine 1,1-dioxide \
     aromatic, so the OH is a phenol. RDKit does not, so the OH is an enol.";

const NEUTRALISED: &str = "functional_groups first removes each charge that a change in \
     hydrogen count can remove. The SMARTS does not match the charged form.";

const HALOGEN: &str = "fr_halogen counts each halogen atom. A Halide is a halogen on a \
     carbon with no double bond to a heteroatom, and an AcylHalide is a C(=O)X. \
     A halogen ion, or a halogen on another atom, is in no group.";

const AMIDINE: &str = "The carbon of the C=N has a bond to a heteroatom: an amidine, a \
     guanidine, or a cumulated C=N as in an isocyanate. An Imine has only \
     carbons and hydrogens on its carbon. fr_Imine does not test the carbon.";

const NH_IMINE: &str = "fr_Imine needs a carbon on the nitrogen. An Imine can have a \
     hydrogen on the nitrogen.";

const DIARYL_SULFIDE: &str = "fr_sulfide needs an aliphatic carbon on the sulfur. A sulfide \
     with two aromatic carbons does not match.";

const THIOESTER: &str = "The sulfur of a thioester is not also a sulfide.";

const ANHYDRIDE: &str = "An anhydride is not also an ester. fr_ester matches each of \
     its two C=O carbons.";

const FORMYL: &str = "The SMARTS needs a carbon on the C=O carbon. mini-mol also finds \
     the group on a C=O carbon with a hydrogen.";

const ISOCYANIC_ACID: &str = "An Isocyanate needs a carbon on the nitrogen.";

const NITRAMINE: &str = "A Nitro group is on a carbon. fr_nitro also counts a nitro group \
     on a nitrogen.";

const NOT_RECOGNISED: &str = "functional_groups does not recognise the group: a \
     thiocarbamate, a thiocyanate, a thioacid or a carbonate.";

const SHARED_OXYGEN: &str = "One oxygen is in two acetals or hemiacetals, as at a glycosidic \
     bond. The test counts it once for each group.";

/// Each count where mini-mol intentionally differs from RDKit: the name of
/// the molecule, the counter, the count of mini-mol, and the reason.
const DIFFERENCES: &[(&str, &str, usize, &str)] = &[
    ("furan", "fr_ether", 1, AROMATIC),
    ("caffeine", "fr_amide", 3, AROMATIC),
    ("caffeine", "fr_urea", 1, AROMATIC),
    ("sodium chloride", "fr_halogen", 0, HALOGEN),
    ("formaldehyde", "fr_aldehyde", 1, FORMYL),
    ("2-pyridone", "fr_amide", 1, AROMATIC),
    ("chlorpromazine", "fr_sulfide", 1, DIARYL_SULFIDE),
    ("clozapine", "fr_Imine", 0, AMIDINE),
    ("olanzapine", "fr_Imine", 0, AMIDINE),
    ("quetiapine", "fr_Imine", 0, AMIDINE),
    ("quetiapine", "fr_sulfide", 1, DIARYL_SULFIDE),
    ("risperidone", "fr_amide", 1, AROMATIC),
    ("topiramate", "fr_ether", 6, SHARED_OXYGEN),
    ("indomethacin", "fr_amide", 1, AROMATIC),
    ("piroxicam", "fr_Al_OH", 0, AROMATICITY_MODEL),
    ("piroxicam", "fr_Ar_OH", 1, AROMATICITY_MODEL),
    ("meloxicam", "fr_Al_OH", 0, AROMATICITY_MODEL),
    ("meloxicam", "fr_Ar_OH", 1, AROMATICITY_MODEL),
    ("metamizole sodium", "fr_amide", 1, AROMATIC),
    ("furosemide", "fr_ether", 1, AROMATIC),
    ("spironolactone", "fr_sulfide", 0, THIOESTER),
    ("amiodarone", "fr_ether", 2, AROMATIC),
    ("warfarin", "fr_ester", 1, AROMATIC),
    ("warfarin", "fr_ether", 1, AROMATIC),
    ("pioglitazone", "fr_amide", 1, NOT_RECOGNISED),
    ("pioglitazone", "fr_sulfide", 0, NOT_RECOGNISED),
    ("ranitidine", "fr_ether", 1, AROMATIC),
    ("famotidine", "fr_Imine", 0, AMIDINE),
    ("theophylline", "fr_amide", 3, AROMATIC),
    ("theophylline", "fr_urea", 1, AROMATIC),
    ("sildenafil", "fr_amide", 1, AROMATIC),
    ("lapatinib", "fr_ether", 2, AROMATIC),
    ("5-fluorouracil", "fr_amide", 3, AROMATIC),
    ("5-fluorouracil", "fr_urea", 1, AROMATIC),
    ("cisplatin", "fr_halogen", 0, HALOGEN),
    ("tenofovir disoproxil", "fr_ether", 1, NOT_RECOGNISED),
    ("acyclovir", "fr_amide", 1, AROMATIC),
    ("zidovudine", "fr_amide", 3, AROMATIC),
    ("zidovudine", "fr_urea", 1, AROMATIC),
    ("sofosbuvir", "fr_amide", 3, AROMATIC),
    ("sofosbuvir", "fr_urea", 1, AROMATIC),
    ("ceftriaxone", "fr_amide", 3, AROMATIC),
    ("ciprofloxacin", "fr_ketone", 1, AROMATIC),
    ("levofloxacin", "fr_ketone", 1, AROMATIC),
    ("nitrofurantoin", "fr_ether", 1, AROMATIC),
    ("allopurinol", "fr_amide", 1, AROMATIC),
    ("colchicine", "fr_ketone", 1, AROMATIC),
    ("warfarin sodium", "fr_Ar_OH", 1, NEUTRALISED),
    ("warfarin sodium", "fr_ester", 1, AROMATIC),
    ("warfarin sodium", "fr_ether", 1, AROMATIC),
    ("dimenhydrinate", "fr_amide", 3, AROMATIC),
    ("dimenhydrinate", "fr_urea", 1, AROMATIC),
    ("propylthiouracil", "fr_amide", 1, AROMATIC),
    ("sarin", "fr_halogen", 0, HALOGEN),
    ("thiolate", "fr_SH", 1, NEUTRALISED),
    ("sulfur hexafluoride", "fr_halogen", 0, HALOGEN),
    ("tosyl chloride", "fr_halogen", 0, HALOGEN),
    ("methyl isothiocyanate", "fr_Imine", 0, AMIDINE),
    ("ebselen", "fr_amide", 1, AROMATIC),
    ("tetrafluoroborate", "fr_halogen", 0, HALOGEN),
    ("trimethylsilyl chloride", "fr_halogen", 0, HALOGEN),
    ("zinc pyrithione", "fr_SH", 2, NEUTRALISED),
    ("calcium chloride", "fr_halogen", 0, HALOGEN),
    ("potassium cyanide", "fr_nitrile", 1, NEUTRALISED),
    ("quercetin", "fr_ketone", 1, AROMATIC),
    ("quercetin", "fr_ether", 1, AROMATIC),
    ("genistein", "fr_ketone", 1, AROMATIC),
    ("genistein", "fr_ether", 1, AROMATIC),
    ("coumarin", "fr_ester", 1, AROMATIC),
    ("coumarin", "fr_ether", 1, AROMATIC),
    ("sucrose", "fr_ether", 4, SHARED_OXYGEN),
    ("riboflavin", "fr_amide", 1, AROMATIC),
    ("uric acid", "fr_amide", 5, AROMATIC),
    ("uric acid", "fr_urea", 2, AROMATIC),
    ("guanosine", "fr_amide", 1, AROMATIC),
    ("thymidine", "fr_amide", 3, AROMATIC),
    ("thymidine", "fr_urea", 1, AROMATIC),
    ("uridine monophosphate", "fr_amide", 3, AROMATIC),
    ("uridine monophosphate", "fr_urea", 1, AROMATIC),
    ("tetrodotoxin", "fr_Imine", 0, AMIDINE),
    ("saxitoxin fragment", "fr_Imine", 0, AMIDINE),
    ("aflatoxin b1", "fr_ester", 1, AROMATIC),
    ("aflatoxin b1", "fr_ether", 4, AROMATIC),
    ("phenoxide", "fr_Ar_OH", 1, NEUTRALISED),
    ("alkoxide", "fr_Al_OH", 1, NEUTRALISED),
    ("ammonium chloride", "fr_halogen", 0, HALOGEN),
    ("chloride", "fr_halogen", 0, HALOGEN),
    ("enolate", "fr_Al_OH", 1, NEUTRALISED),
    ("iodine monochloride", "fr_halogen", 0, HALOGEN),
    ("hypochlorite", "fr_halogen", 0, HALOGEN),
    ("perchlorate", "fr_halogen", 0, HALOGEN),
    ("iodosobenzene diacetate", "fr_halogen", 0, HALOGEN),
    ("bromide", "fr_halogen", 0, HALOGEN),
    ("fluoride", "fr_halogen", 0, HALOGEN),
    ("iodide", "fr_halogen", 0, HALOGEN),
    ("i131 iodide", "fr_halogen", 0, HALOGEN),
    ("dibenzofuran", "fr_ether", 1, AROMATIC),
    ("benzofuran", "fr_ether", 1, AROMATIC),
    ("benzoxazole", "fr_ether", 1, AROMATIC),
    ("furo[3,2-b]pyridine", "fr_ether", 1, AROMATIC),
    ("xanthine", "fr_amide", 3, AROMATIC),
    ("xanthine", "fr_urea", 1, AROMATIC),
    ("guanine", "fr_amide", 1, AROMATIC),
    ("hypoxanthine", "fr_amide", 1, AROMATIC),
    ("oxadiazole 1,3,4", "fr_ether", 1, AROMATIC),
    ("oxazole", "fr_ether", 1, AROMATIC),
    ("phenothiazine", "fr_sulfide", 1, DIARYL_SULFIDE),
    ("4-quinolone", "fr_ketone", 1, AROMATIC),
    ("2-quinolone", "fr_amide", 1, AROMATIC),
    ("4-pyridone", "fr_ketone", 1, AROMATIC),
    ("4-pyrone", "fr_ketone", 1, AROMATIC),
    ("4-pyrone", "fr_ether", 1, AROMATIC),
    ("2-pyrone", "fr_ester", 1, AROMATIC),
    ("2-pyrone", "fr_ether", 1, AROMATIC),
    ("uracil", "fr_amide", 3, AROMATIC),
    ("uracil", "fr_urea", 1, AROMATIC),
    ("thymine", "fr_amide", 3, AROMATIC),
    ("thymine", "fr_urea", 1, AROMATIC),
    ("flavone", "fr_ketone", 1, AROMATIC),
    ("flavone", "fr_ether", 1, AROMATIC),
    ("xanthone", "fr_ketone", 1, AROMATIC),
    ("xanthone", "fr_ether", 1, AROMATIC),
    ("tropone", "fr_ketone", 1, AROMATIC),
    ("boron dipyrromethene fragment", "fr_halogen", 0, HALOGEN),
    ("xenon difluoride", "fr_halogen", 0, HALOGEN),
    ("formic acid", "fr_COO", 1, FORMYL),
    ("acetic anhydride", "fr_ester", 0, ANHYDRIDE),
    ("isocyanic acid", "fr_isocyan", 0, ISOCYANIC_ACID),
    ("carbodiimide", "fr_Imine", 0, AMIDINE),
    ("dimethyl carbonate", "fr_ether", 0, NOT_RECOGNISED),
    ("rdx", "fr_nitro", 0, NITRAMINE),
    ("ionic liquid bmim", "fr_halogen", 0, HALOGEN),
    ("hydrochloride salt", "fr_halogen", 0, HALOGEN),
    ("methyl formate", "fr_ester", 1, FORMYL),
    ("succinic anhydride", "fr_ester", 0, ANHYDRIDE),
    ("S-methyl thioacetate", "fr_sulfide", 0, THIOESTER),
    ("acetone imine", "fr_Imine", 1, NH_IMINE),
    ("phenyl isocyanate", "fr_Imine", 0, AMIDINE),
    ("hexamethylene diisocyanate", "fr_Imine", 0, AMIDINE),
    ("diphenyl sulfide", "fr_sulfide", 1, DIARYL_SULFIDE),
    ("N-chlorosuccinimide", "fr_halogen", 0, HALOGEN),
    ("chloride ion with an amine", "fr_halogen", 0, HALOGEN),
    ("phosgene", "fr_halogen", 0, HALOGEN),
    ("sulfonyl fluoride", "fr_halogen", 0, HALOGEN),
    ("methoxide", "fr_Al_OH", 1, NEUTRALISED),
    ("cyanide", "fr_nitrile", 1, NEUTRALISED),
    ("methyl isocyanate", "fr_Imine", 0, AMIDINE),
    ("methyl thiocyanate", "fr_sulfide", 0, NOT_RECOGNISED),
    ("thioacetic acid", "fr_SH", 0, NOT_RECOGNISED),
    ("nitramine", "fr_nitro", 0, NITRAMINE),
];

#[test]
fn group_counts_agree_with_rdkit() {
    let mut lines = DATA.lines().filter(|line| !line.starts_with('#'));
    let header: Vec<&str> = lines.next().expect("a header line").split('\t').collect();
    assert_eq!(
        header[2..],
        COUNTERS.iter().map(|(name, _)| *name).collect::<Vec<_>>()[..]
    );
    let found: Vec<(&str, &str, &str, usize, usize)> = lines
        .flat_map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let (name, input) = (fields[0], fields[1]);
            let molecule = smiles::parse(input)
                .unwrap_or_else(|e| panic!("{input}: {e}"))
                .into_molecule();
            let groups = functional_groups(&molecule).unwrap();
            COUNTERS
                .iter()
                .zip(&fields[2..])
                .map(move |((counter, count), rdkit)| {
                    let mine = groups.iter().map(|group| count(&molecule, group)).sum();
                    (name, input, *counter, mine, rdkit.parse().unwrap())
                })
                .filter(|(_, _, _, mine, rdkit)| mine != rdkit)
                .collect::<Vec<_>>()
        })
        .collect();
    let unexpected: Vec<String> = found
        .iter()
        .filter(|&&(name, _, counter, mine, _)| {
            !DIFFERENCES
                .iter()
                .any(|&(n, c, m, _)| (n, c, m) == (name, counter, mine))
        })
        .map(|(name, input, counter, mine, rdkit)| {
            format!("{name}\t{input}\t{counter}\tmm-algo {mine}\tRDKit {rdkit}")
        })
        .collect();
    let stale: Vec<_> = DIFFERENCES
        .iter()
        .filter(|&&(n, c, m, _)| {
            !found
                .iter()
                .any(|&(name, _, counter, mine, _)| (n, c, m) == (name, counter, mine))
        })
        .collect();
    assert!(
        unexpected.is_empty() && stale.is_empty(),
        "{} unexpected differences:\n{}\nstale entries: {stale:?}",
        unexpected.len(),
        unexpected.join("\n")
    );
}
