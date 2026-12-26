//! `mm react`: lists the atoms of a molecule that are likely nucleophiles
//! (electron donors) and electrophiles (electron acceptors), its acids and
//! bases, its leaving groups and the environment of each carbon of a site.
//! With `--reagent`, lists the roles of a reagent instead.

use std::process::ExitCode;

use clap::Args;
use mm_algo::partial_charges;
use mm_core::{AtomId, CheckedMolecule, Molecule};
use mm_parse::smiles;
use mm_react::{
    Carbon, LeavingGroup, Reactant, ReactiveSite, ReagentRole, Role, acidity, carbons,
    leaving_groups, reactive_sites, reagent,
};

#[derive(Args)]
pub struct ReactArgs {
    /// Read the molecule as a reagent, and list its roles
    #[arg(long)]
    reagent: bool,
    /// The SMILES, optionally followed by a title. Quote it if it contains
    /// brackets or parentheses
    #[arg(required = true, num_args = 1..)]
    smiles: Vec<String>,
}

pub fn run(args: ReactArgs) -> ExitCode {
    let input = args.smiles.join(" ");
    match smiles::parse(&input) {
        Ok(parsed) => {
            let mol = parsed.molecule();
            let text = if args.reagent {
                describe_reagent(mol)
            } else {
                describe(mol)
            };
            print!("{text}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("error: {}", e.pointed(&input));
            ExitCode::FAILURE
        }
    }
}

/// Returns the element symbol and the one-based position of an atom, for
/// example `C#2`.
fn label(mol: &Molecule, id: AtomId) -> String {
    format!("{}#{}", mol.atom(id).symbol(), id.index() + 1)
}

/// Returns `title` and then one line for each item, or `title` and `none`
/// on one line if there are no items.
fn block(title: &str, lines: Vec<String>) -> String {
    if lines.is_empty() {
        format!("{title}  none\n")
    } else {
        format!("{title}\n{}", lines.concat())
    }
}

/// Returns the reactive sites, the acids and bases, the leaving groups and
/// the environment of each carbon of a site or a leaving group.
///
/// The nucleophiles and the electrophiles are in order of decreasing
/// score. Each line gives the atom, its score, its partial charge, its
/// hardness and the reason it is listed. The acids are in order of
/// increasing pKa, and the bases in order of decreasing pKa of the
/// conjugate acid, so the strongest is first. Acids or bases with the same
/// class and pKa share a line.
fn describe(mol: &CheckedMolecule) -> String {
    let reactant = Reactant::new(mol);
    let sites = reactive_sites(&reactant);
    let charges = partial_charges(mol);
    let site_blocks = [Role::Nucleophile, Role::Electrophile].map(|role| {
        let mut found: Vec<&ReactiveSite> = sites.of(role).iter().collect();
        // The sort is stable. Sites with equal scores keep their order.
        found.sort_by(|a, b| b.score.total_cmp(&a.score));
        let lines = found
            .iter()
            .map(|site| {
                format!(
                    "  {:<6}{:.2}  {:+.2}  {:<10}  {}\n",
                    label(mol, site.atom),
                    site.score,
                    charges[site.atom],
                    site.hardness.name(),
                    site.kind.name()
                )
            })
            .collect();
        block(&format!("{}s", role.name()), lines)
    });
    let unscored = if sites.unscored.is_empty() {
        String::new()
    } else {
        format!(
            "unscored  {} atoms of a π system too large to work through\n",
            sites.unscored.len()
        )
    };

    let found = acidity(&reactant);
    let acids = pka_lines(
        mol,
        found
            .acids()
            .iter()
            .map(|acid| (acid.pka().value(), acid.class().name(), acid.atom())),
        false,
    );
    let bases = pka_lines(
        mol,
        found.bases().iter().map(|base| {
            (
                base.conjugate_acid().value(),
                base.class().name(),
                base.atom(),
            )
        }),
        true,
    );

    let groups = leaving_groups(&reactant);
    let leaving = groups
        .iter()
        .map(|group| leaving_group(mol, group))
        .collect();

    let environments = carbons(&reactant);
    let mut site_carbons: Vec<AtomId> = sites
        .nucleophiles
        .iter()
        .chain(&sites.electrophiles)
        .map(|site| site.atom)
        .chain(groups.iter().map(|group| group.carbon))
        .filter(|&atom| environments[atom].is_some())
        .collect();
    site_carbons.sort();
    site_carbons.dedup();
    let site_carbons = site_carbons
        .iter()
        .filter_map(|&atom| {
            environments[atom]
                .map(|carbon| format!("  {:<6}{}\n", label(mol, atom), environment(carbon)))
        })
        .collect();

    [
        site_blocks.concat(),
        unscored,
        block("acids (pKa)", acids),
        block("bases (pKa of the conjugate acid)", bases),
        block("leaving groups (pKa of the conjugate acid)", leaving),
        block("carbons of the sites and the leaving groups", site_carbons),
    ]
    .concat()
}

/// Returns one line for each pKa and class: the pKa, the class and the
/// atoms. The lines are in order of increasing pKa, or of decreasing pKa
/// if `descending` is true. The atoms of one line are in atom order.
fn pka_lines<'a>(
    mol: &Molecule,
    sites: impl IntoIterator<Item = (f64, &'a str, AtomId)>,
    descending: bool,
) -> Vec<String> {
    let mut sites: Vec<_> = sites.into_iter().collect();
    // The sort is stable, so the atoms of one class stay in atom order.
    sites.sort_by(|a, b| {
        let order = a.0.total_cmp(&b.0);
        if descending { order.reverse() } else { order }.then_with(|| a.1.cmp(b.1))
    });
    sites
        .chunk_by(|a, b| a.0 == b.0 && a.1 == b.1)
        .map(|group| {
            let atoms: Vec<String> = group.iter().map(|&(_, _, atom)| label(mol, atom)).collect();
            format!(
                "  {:>5.1}  {}  {}\n",
                group[0].0,
                group[0].1,
                atoms.join(" ")
            )
        })
        .collect()
}

/// Returns the line of a leaving group, and one line for each of its β
/// carbons.
fn leaving_group(mol: &Molecule, group: &LeavingGroup) -> String {
    let head = format!(
        "  {:>5.1}  {}  {} on {}, leaves {}\n",
        group.conjugate_acid.value(),
        group.kind.name(),
        label(mol, group.atom),
        label(mol, group.carbon),
        group.activation.name()
    );
    let beta = group.beta.iter().map(|beta| {
        format!(
            "    β {}  {} H  {} alkene  anti-periplanar H {}\n",
            label(mol, beta.atom),
            beta.hydrogens,
            beta.alkene.name(),
            beta.anti_hydrogen.name()
        )
    });
    std::iter::once(head).chain(beta).collect()
}

/// Returns the environment of a carbon: its class, and for a saturated
/// carbon its substitution, its adjacent groups and `bridgehead` if it is
/// a bridgehead.
fn environment(carbon: Carbon) -> String {
    let details = carbon.saturated().into_iter().flat_map(|saturated| {
        std::iter::once(saturated.substitution.name())
            .chain(saturated.adjacent.names())
            .chain(saturated.bridgehead.then_some("bridgehead"))
    });
    std::iter::once(carbon.name())
        .chain(details)
        .collect::<Vec<_>>()
        .join(", ")
}

/// Returns the roles of the molecule as a reagent: its name if it is in
/// the table of named reagents, one line for each role, and its spectator
/// atoms.
fn describe_reagent(mol: &CheckedMolecule) -> String {
    let found = reagent(mol);
    let known = found
        .known()
        .map_or_else(|| "none".to_owned(), |known| known.name().to_owned());
    let roles = found
        .roles()
        .iter()
        .map(|&role| format!("  {}\n", role_text(role)))
        .collect();
    let spectators: Vec<String> = found
        .spectators()
        .iter()
        .map(|&atom| label(mol, atom))
        .collect();
    let spectators = if spectators.is_empty() {
        "none".to_owned()
    } else {
        spectators.join(" ")
    };
    format!(
        "known reagent  {known}\n{}spectators  {spectators}\n",
        block("roles", roles)
    )
}

/// Returns the name of a role and its details, for example `base, strong,
/// bulky`.
fn role_text(role: ReagentRole) -> String {
    let details: Vec<&str> = match role {
        ReagentRole::Base { strength, bulky } => std::iter::once(strength.name())
            .chain(bulky.then_some("bulky"))
            .collect(),
        ReagentRole::Nucleophile { strength, hardness } => {
            vec![strength.name(), hardness.name()]
        }
        ReagentRole::BronstedAcid { strength } => vec![strength.name()],
        ReagentRole::HydrideDonor(strength) => vec![strength.name()],
        ReagentRole::Oxidant(kind) => vec![kind.name()],
        ReagentRole::Reductant(kind) => vec![kind.name()],
        ReagentRole::MetalCatalyst(metal) => vec![metal.name()],
        ReagentRole::LewisAcid
        | ReagentRole::HalogenSource
        | ReagentRole::RadicalInitiator
        | ReagentRole::Azodicarboxylate
        | ReagentRole::Hydrazine
        | ReagentRole::EtherCleavage
        | ReagentRole::Deoxyhalogenation
        | ReagentRole::Hydroxide
        | ReagentRole::CouplingAgent => Vec::new(),
    };
    std::iter::once(role.name())
        .chain(details)
        .collect::<Vec<_>>()
        .join(", ")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn described(input: &str) -> String {
        describe(smiles::parse(input).unwrap().molecule())
    }

    fn reagent_described(input: &str) -> String {
        describe_reagent(smiles::parse(input).unwrap().molecule())
    }

    #[test]
    fn lists_each_role_strongest_first() {
        assert!(described("C=CC(=O)N").starts_with(
            "nucleophiles\n  \
               O#4   0.51  -0.27  hard        lone pair\n  \
               N#5   0.30  -0.37  borderline  conjugated lone pair\n\
             electrophiles\n  \
               C#1   0.29  -0.09  soft        conjugate acceptor\n\
             acids"
        ));
        assert!(described("CCCC").starts_with("nucleophiles  none\nelectrophiles  none\nacids"));
        assert!(
            described(&"C=C".repeat(150))
                .contains("unscored  300 atoms of a π system too large to work through\n")
        );
    }

    #[test]
    fn lists_the_acids_and_bases_strongest_first() {
        let text = described("CC(O)CC(=O)O");
        assert!(
            text.contains(
                "acids (pKa)\n    \
                   4.8  carboxylic acid  O#7\n   \
                  15.5  alcohol  O#3\n   \
                  50.0  alkane C–H  C#1 C#2 C#4\n\
                 bases (pKa of the conjugate acid)\n   \
                  -2.2  alcohol  O#3\n   \
                  -7.8  carboxylic acid C=O  O#6\n"
            ),
            "{text}"
        );
        assert!(
            described("CCCC").contains("bases (pKa of the conjugate acid)  none\n"),
            "{text}"
        );
    }

    #[test]
    fn lists_the_leaving_groups_and_the_carbons() {
        assert_eq!(
            described("CC(Br)CC"),
            "nucleophiles  none\n\
             electrophiles\n  \
               C#2   0.35  +0.01  soft        leaving group\n\
             acids (pKa)\n   \
              50.0  alkane C–H  C#1 C#2 C#4 C#5\n\
             bases (pKa of the conjugate acid)  none\n\
             leaving groups (pKa of the conjugate acid)\n   \
              -9.0  bromide  Br#3 on C#2, leaves as written\n    \
                β C#1  3 H  monosubstituted alkene  anti-periplanar H present\n    \
                β C#4  2 H  vicinal alkene  anti-periplanar H present\n\
             carbons of the sites and the leaving groups\n  \
               C#2   saturated, secondary, α to a heteroatom\n"
        );
        // The carbon of an alcohol is listed, although it is not a site.
        assert!(described("CC(O)CC(=O)O").ends_with(
            "    0.0  water  O#3 on C#2, leaves after protonation\n    \
                 β C#1  3 H  monosubstituted alkene  anti-periplanar H present\n    \
                 β C#4  2 H  vicinal alkene  anti-periplanar H present\n\
             carbons of the sites and the leaving groups\n  \
               C#2   saturated, secondary, α to a heteroatom\n  \
               C#5   heteroatom\n"
        ));
    }

    #[test]
    fn lists_the_roles_of_a_reagent() {
        assert_eq!(
            reagent_described("[Li+].[AlH4-]"),
            "known reagent  lithium aluminium hydride\n\
             roles\n  \
               hydride donor, strong\n  \
               base, strong\n\
             spectators  Li#1\n"
        );
        assert_eq!(
            reagent_described("CC(C)(C)[O-].[K+]"),
            "known reagent  potassium tert-butoxide\n\
             roles\n  \
               base, strong, bulky\n\
             spectators  K#6\n"
        );
        assert_eq!(
            reagent_described("CCN(CC)CC"),
            "known reagent  none\n\
             roles\n  \
               base, moderate\n  \
               nucleophile, strong, hard\n\
             spectators  none\n"
        );
        assert_eq!(
            reagent_described("CCCC"),
            "known reagent  none\nroles  none\nspectators  none\n"
        );
    }
}
