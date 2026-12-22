"""Writes the products that RDKit makes with each transform, as
tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/rxn/tests/data/transform_rdkit.py \
        > crates/rxn/tests/data/transform_rdkit.tsv

The columns are: the reaction SMARTS, the reactant molecules as SMILES
with " " between them, and the outcomes. Each outcome is the products of
one result of RunReactants as one SMILES with "." between the products.
The outcomes have " " between them, are sorted, and each occurs one time.
An outcome whose products RDKit cannot sanitise is omitted. The column is
"-" if there is no outcome. The test transform_rdkit.rs compares mm-rxn
with this file.
"""
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import rdChemReactions

CASES = [
    # Substitution and functional group changes.
    ("[C:1][OH]>>[C:1]Br", ["CCO"]),
    ("[C:1][OH]>>[C:1]Br", ["OCCO"]),
    ("[C:1][OH]>>[C:1]Br", ["OCC(C)O"]),
    ("[C:1][OH]>>[C:1]Br", ["CCN"]),
    ("[#6:1][Cl]>>[#6:1][Br]", ["ClCCc1ccc(Cl)cc1"]),
    ("[*:1][Cl]>>[*:1][Br]", ["ClCC[Si](C)(C)Cl"]),
    ("[C:1]=[O:2]>>[C:1][O:2]", ["CC(C)=O"]),
    ("[C:1]=[O:2]>>[C:1][OH:2]", ["O=CC1CCCCC1=O"]),
    ("[CX4;H1,H2:1][OH:2]>>[C:1]=[O:2]", ["CC(O)CCO"]),
    ("[C:1]=[C:2]>>[C:1][C:2]", ["C=CC(C)=CC"]),
    ("[C:1]=[C:2]>>[C:1]1[C:2]O1", ["CC=C(C)C"]),
    ("[C:1]#[N:2]>>[C:1][N:2]", ["CC#N"]),
    ("[c:1][Br]>>[c:1]C#N", ["Brc1ccc(OC)cc1"]),
    ("[c:1][N+:2](=O)[O-]>>[c:1][NH2+0:2]", ["O=[N+]([O-])c1ccccc1"]),
    ("[c:1]O>>[c:1]Br", ["c1ccccc1OCC"]),
    # Two reactants.
    ("[C:1](=[O:2])[OH].[NX3;H2,H1;!$(NC=O):3]>>[C:1](=[O:2])[N:3]", ["CC(=O)O", "NCC"]),
    ("[C:1](=[O:2])[OH].[NX3;H2,H1;!$(NC=O):3]>>[C:1](=[O:2])[N:3]", ["OC(=O)CCC(=O)O", "CNCCN"]),
    ("[C:1](=[O:2])[OH].[OH][C:3]>>[C:1](=[O:2])O[C:3]", ["OC(=O)c1ccccc1", "OCC"]),
    ("[c:1][B](O)O.[c:2][Br,I]>>[c:1][c:2]", ["OB(O)c1ccccc1", "Brc1ccncc1"]),
    ("[c:1][B](O)O.[c:2][Br,I]>>[c:1]-[c:2]", ["OB(O)c1ccc(F)cc1", "Ic1cccs1"]),
    ("[C:1]=[O].[N;H2:2]>>[C:1]=[N:2]", ["CC(C)=O", "NCc1ccccc1"]),
    ("[CX4:1][Br].[O;H1:2][c:3]>>[C:1][O:2][c:3]", ["BrCC", "Oc1ccccc1"]),
    ("[C:1]=[O:2].[Mg][C:3]>>[C:1]([O:2])[C:3]", ["CC=O", "C[Mg]Br"]),
    ("[C:1]1[O:2][C:3]1.[N;!H0:4]>>[N:4][C:1][C:3][O:2]", ["C1OC1C", "NCC"]),
    ("[C:1]=[C:2][C:3]=[C:4].[C:5]=[C:6]>>[C:1]1[C:2]=[C:3][C:4][C:5][C:6]1", ["C=CC=C", "C=C"]),
    ("[C:1]=[C:2][C:3]=[C:4].[C:5]=[C:6]>>[C:1]1[C:2]=[C:3][C:4][C:5][C:6]1", ["C=CC(C)=C", "C=CC#N"]),
    # More than one product template.
    ("[C:1](=[O:2])[O:3][C:4]>>[C:1](=[O:2])O.[O:3][C:4]", ["CC(=O)OCC"]),
    ("[C:1](=[O:2])[N:3]>>[C:1](=[O:2])O.[N:3]", ["CC(=O)NC1CCCCC1"]),
    ("[C:1][C:2](=[O:3])[N:4][C:5]>>[C:1][C:2](=[O:3])O.[C:5][N:4]", ["CCC(=O)NC"]),
    # Rings and component groups.
    ("([N;H2:1].[C:2]Br)>>[N:1][C:2]", ["NCCCCBr"]),
    ("([C:1](=[O:2])[OH].[OH][C:3])>>[C:1](=[O:2])O[C:3]", ["OC(=O)CCCCO"]),
    ("[C:1]1[O:2][C:3]1>>[C:1]([O:2])[C:3]O", ["C1OC1C"]),
    ("[C:1]1[C:2][C:3][C:4][C:5][C:6]1>>[C:1]=[C:6].[C:2][C:3][C:4][C:5]", ["C1CCCCC1"]),
    ("[c:1]1[c:2][c:3][c:4][c:5][c:6]1>>[C:1]1[C:2][C:3][C:4][C:5][C:6]1", ["c1ccccc1C"]),
    # Charges and hydrogen counts.
    ("[N:1]>>[N+:1]C", ["CN(C)C"]),
    ("[NX3:1]>>[N+:1]C", ["CNC"]),
    ("[N+:1]>>[N:1]", ["C[NH3+]"]),
    ("[N+:1]>>[N+0:1]", ["C[NH3+]"]),
    ("[C:1](=[O:2])[OH:3]>>[C:1](=[O:2])[O-:3]", ["CC(=O)O"]),
    ("[C:1](=[O:2])[O-:3]>>[C:1](=[O:2])[OH+0:3]", ["CC(=O)[O-]"]),
    ("[O:1]>>[OH3+:1]", ["O"]),
    ("[N+:1](=[O:2])[O-:3]>>[N+0:1](=[O:2])=[O-0:3]", ["C[N+](=O)[O-]"]),
    ("[n:1]>>[n+:1]C", ["c1ccncc1"]),
    ("[nH:1]>>[nH0:1]C", ["c1cc[nH]c1"]),
    ("[S:1]>>[S:1]=O", ["CSC"]),
    ("[S:1]>>[S:1](=O)=O", ["CSC"]),
    ("[P:1]>>[P:1]=O", ["CP(C)C"]),
    # Too many bonds.
    ("[CX4;H0:1]>>[C:1]C", ["CC(C)(C)C"]),
    ("[C:1]>>[C:1]=O", ["CC(C)C"]),
    # Tetrahedral stereo.
    ("[C:1][OH]>>[C:1]Br", ["OC[C@H](C)F"]),
    ("[C:1][OH]>>[C:1]S", ["C[C@H](O)F"]),
    ("[C:1][OH]>>[C:1]S", ["C[C@@H](O)F"]),
    ("[C:1][OH]>>[C:1]S", ["C[C@](O)(F)Cl"]),
    ("[C@:1]([*:2])([*:3])Br>>[C@@:1]([*:2])([*:3])O", ["C[C@H](Br)F"]),
    ("[C@:1]([*:2])([*:3])Br>>[C@@:1]([*:2])([*:3])O", ["C[C@@H](Br)F"]),
    ("[C@:1]([*:2])([*:3])Br>>[C@:1]([*:2])([*:3])O", ["C[C@H](Br)F"]),
    ("[C@:1]([*:2])([*:3])Br>>[C@@:1]([*:3])([*:2])O", ["C[C@H](Br)F"]),
    ("[C@:1]([*:2])([*:3])Br>>[C:1]([*:2])([*:3])O", ["C[C@H](Br)F"]),
    ("[C@:1]([F:2])([Cl:3])[Br:4]>>[C@@:1]([F:2])([Cl:3])[Br:4]", ["C[C@](F)(Cl)Br"]),
    ("[C@:1]([F:2])([Cl:3])[Br:4]>>[C@@:1]([F:2])([Cl:3])[Br:4]", ["C[C@@](F)(Cl)Br"]),
    ("[C:1](=[O:2])([C:3])[F:4]>>[C@:1]([OH:2])([C:3])([F:4])", ["CC(=O)F"]),
    ("[C:1](=[O:2])([C:3])[F:4]>>[C@@:1]([OH:2])([C:3])([F:4])", ["CC(=O)F"]),
    ("[C:1][C:2](=[O:3])[O:4]>>[C:1][C:2](=[O:3])N", ["C[C@H](N)C(=O)O"]),
    ("[C:1]=[O:2]>>[C:1][O:2]", ["C[C@H](F)C(C)=O"]),
    ("[C:1][Cl]>>[C:1]", ["C[C@](F)(Cl)CC"]),
    ("[C:1](=[O:2])([C:3])[F:4]>>[C@:1]([OH:2])([C:3])([F:4])Cl", ["CC(=O)F"]),
    ("[C:1](=[O:2])([C:3])[F:4]>>[C@@:1]([OH:2])([C:3])([F:4])Cl", ["CC(=O)F"]),
    ("[C:1](=[O:2])([C:3])[F:4]>>[C@H:1]([OH:2])([C:3])([F:4])", ["CC(=O)F"]),
    ("[C:3][C:1](=[O:2])[F:4]>>[C:3][C@:1]([OH:2])([F:4])", ["CC(=O)F"]),
    # Double bond stereo.
    ("[C:1][OH]>>[C:1]Br", ["OC/C=C/C"]),
    ("[C:1][OH]>>[C:1]Br", ["OC/C=C\\C"]),
    ("[C:1]=[C:2][Cl]>>[C:1]=[C:2]Br", ["C/C=C/Cl"]),
    ("[C:1]=[C:2][Cl]>>[C:1]=[C:2]Br", ["C/C=C(/F)Cl"]),
    ("[C:1][C:2]#[C:3][C:4]>>[C:1]/[C:2]=[C:3]\\[C:4]", ["CC#CCC"]),
    ("[C:1][C:2]#[C:3][C:4]>>[C:1]/[C:2]=[C:3]/[C:4]", ["CC#CCC"]),
    ("[C:1]/[C:2]=[C:3]/[C:4]>>[C:1]/[C:2]=[C:3]\\[C:4]", ["C/C=C/CC"]),
    ("[C:1]/[C:2]=[C:3]/[C:4]>>[C:1][C:2]=[C:3][C:4]", ["C/C=C/CC"]),
    ("[C:1]=[C:2]>>[C:1][C:2]", ["C/C=C/CC"]),
    ("[C:1]=[O:2].[C:3][P]>>[C:1]=[C:3]", ["CC=O", "CCP"]),
    # Wildcard atoms in the molecules.
    ("[C:1](=O)Cl>>[C:1](=O)O", ["*CC(=O)Cl"]),
    ("[C:1][OH]>>[C:1]Br", ["[1*]CCO"]),
    ("[C:1](=[O:2])[OH].[N;H2:3]>>[C:1](=[O:2])[N:3]", ["*C(=O)O", "N*"]),
    ("[C:1](=[O:2])[OH].[N;H2:3]>>[C:1](=[O:2])[N:3]", ["[1*]c1ccc(cc1)C(=O)O", "N[C@@H](C)[2*]"]),
    ("[*:1][Cl]>>[*:1][Br]", ["*Cl"]),
    ("[#0][c:1]>>O[c:1]", ["*c1ccccc1"]),
    ("[1#0][c:1]>>N[c:1]", ["[1*]c1ccc([2*])cc1"]),
    ("[#0:1][C:2]>>[#0:1][C:2]O", ["*CC"]),
    ("[C:1]=[C:2]>>[C:1][C:2]", ["*/C=C/*"]),
    # A new atom that is written as a wildcard.
    ("[C:1]Br>>[C:1]*", ["CCBr"]),
    ("[C:1]Br>>[C:1][1*]", ["CCBr"]),
    ("[C:1]Br>>[C:1][#0]", ["CCBr"]),
    ("[C:1]Br>>[C:1][2#0]", ["CCBr"]),
    ("[C:1]Br>>[C:1][*+]", ["CCBr"]),
    ("[C:1]Br>>[C:1][*H2]", ["CCBr"]),
    ("[C:1]Br>>[C:1][*:5]", ["CCBr"]),
    ("[C:1]Br>>[C:1]=*", ["CCBr"]),
    ("[C:1](=[O:3])[N:2]>>[C:1](=[O:3])[1*].[2*][N:2]", ["CC(=O)NC"]),
    ("[C:1](=[O:3])[N:2]>>[C:1](=[O:3])*.*[N:2]", ["CC(=O)NC"]),
    ("[c:1]-[c:2]>>[c:1][16*].[16*][c:2]", ["c1ccccc1-c1ccncc1"]),
    ("[C:1][C@:2]([N:3])[O:4]>>[C:1][C@:2]([N:3])[1*].[2*][O:4]", ["C[C@H](N)OC"]),
    ("[C:1][OH]>>[C:1]O*", ["C[C@H](N)O"]),
    # A mapped atom that the product template writes as a wildcard.
    ("[C:1][Br:2]>>[C:1][*:2]", ["CCBr"]),
    ("[C:1][Br:2]>>[C:1][1*:2]", ["CCBr"]),
    ("[C:1][Br:2]>>[C:1][#0:2]", ["CCBr"]),
    ("[C:1][Br:2]>>[C:1][1#0:2]", ["CCBr"]),
    ("[C:1][OH:2]>>[C:1][#0:2]", ["CCO"]),
]


def outcomes(smarts, reactants):
    reaction = rdChemReactions.ReactionFromSmarts(smarts)
    molecules = tuple(Chem.MolFromSmiles(r) for r in reactants)
    found = set()
    for products in reaction.RunReactants(molecules):
        try:
            for product in products:
                Chem.SanitizeMol(product)
            # Read the SMILES again, as a user of the products does. This
            # removes stereo marks that are not valid in the product.
            written = ".".join(Chem.MolToSmiles(p) for p in products)
            found.add(Chem.MolToSmiles(Chem.MolFromSmiles(written)))
        except Exception:
            pass
    return sorted(found)


def main():
    RDLogger.DisableLog("rdApp.*")
    print(f"# RDKit {rdkit.__version__}")
    for smarts, reactants in CASES:
        found = outcomes(smarts, reactants)
        print("\t".join([smarts, " ".join(reactants), " ".join(found) or "-"]))


main()
