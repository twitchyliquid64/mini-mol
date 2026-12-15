"""Writes the templates that RDKit reads from each reaction SMARTS, as
tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/parse/tests/data/reaction_smarts_rdkit.py \
        > crates/parse/tests/data/reaction_smarts_rdkit.tsv

The columns are: the reaction SMARTS, then the reactant, agent and product
templates. A part is "-" if it has no templates. Otherwise it gives each
template as the atom map numbers of its atoms in order, with "," between
the atoms and " " between the templates. An atom with no map number is
0. A reaction that RDKit rejects has the single column "error" after the
SMARTS. The test reaction_smarts_rdkit.rs compares mm-parse with this file.
"""
import rdkit
from rdkit import RDLogger
from rdkit.Chem import rdChemReactions

REACTIONS = [
    # Amide coupling, forward and retro (RDChiral style).
    "[C:1](=[O:2])[OX2H1].[NX3;H2,H1;!$(NC=O):3]>>[C:1](=[O:2])[N:3]",
    "[C:1]-[C;H0;D3;+0:2](=[O;D1;H0:3])-[NH;D2;+0:4]-[C:5]"
    ">>[C:1]-[C;H0;D3;+0:2](=[O;D1;H0:3])-O.[C:5]-[NH2;D1;+0:4]",
    # Other common transforms.
    "[c:1][B](O)O.[c:2][Br,I]>>[c:1][c:2]",
    "[C:1](=[O:2])[OH].[OH][C:3]>>[C:1](=[O:2])O[C:3]",
    "[C:1]=[O].[N;H2:2]>>[C:1][N:2]",
    "[CX4:1][Br].[O;H1:2][c:3]>>[C:1][O:2][c:3]",
    "[C:1]=[C:2][C:3]=[C:4].[C:5]=[C:6]>>[C:1]1[C:2]=[C:3][C:4][C:5][C:6]1",
    "[C:1]1[O:2][C:3]1.[N;!H0:4]>>[N:4][C:1][C:3][O:2]",
    "[c:1][N+]#N.[Cl-:2]>>[c:1][Cl:2]",
    "[C:1]=[O:2].[Mg][C:3]>>[C:1]([O:2])[C:3]",
    "[#6:1][Cl]>>[#6:1][Br]",
    "[*:1][Cl]>>[*:1][Br]",
    "[$(C=O):1][OH]>>[*:1]OC",
    "[C:1][H]>>[C:1][Cl]",
    "[N+:1](=[O:2])[O-:3]>>[N:1](=[O:2])=[O:3]",
    "[C@:1]([F:2])([Cl:3])[Br:4]>>[C@@:1]([F:2])([Cl:3])[Br:4]",
    "[C:1]/[C:2]=[C:3]/[C:4]>>[C:1]/[C:2]=[C:3]\\[C:4]",
    "[C:1]1CCCC[C:2]1>>[C:1]=[C:2]",
    # Agents.
    "[C:1]=[O:2]>[Na+].[BH4-]>[C:1][O:2]",
    "C.C>O>C",
    "C>CCO>C",
    # Component groups.
    "([C:1](=O)O.[N:2])>>[C:1](=O)[N:2]",
    "(C.C)>>CC",
    "(C).(C)>>C",
    "(C.C).N>>C",
    "C>>(C.C)",
    "(C(C)C.C1CC1)>>C",
    # Empty parts.
    ">>C",
    "C>>",
    ">>",
    # Errors.
    "C1.C1>>C",
    "C(.C)>>C",
    "((C.C))>>C",
    "(C.(C))>>C",
    "(C.C>>C",
    "()>>C",
    "(C.C)C>>C",
    "C>>C>C",
    "C>C",
    "C",
    "C..C>>C",
    ".C>>C",
    "C.>>C",
    "C>>C.",
    "C>>C)",
    "C(>>C",
    "C=>>C",
    "C>(O.O)>C",
]


def part(templates):
    if not templates:
        return "-"
    return " ".join(
        ",".join(str(atom.GetAtomMapNum()) for atom in t.GetAtoms())
        for t in templates
    )


RDLogger.DisableLog("rdApp.*")
print(f"# RDKit {rdkit.__version__}")
for smarts in REACTIONS:
    try:
        r = rdChemReactions.ReactionFromSmarts(smarts)
    except Exception:
        print(f"{smarts}\terror")
        continue
    columns = [part(r.GetReactants()), part(r.GetAgents()), part(r.GetProducts())]
    print("\t".join([smarts, *columns]))
