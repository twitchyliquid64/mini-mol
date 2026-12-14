"""Writes the symmetry classes that RDKit's canonical ranking gives the
atoms of each molecule, as tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/react/tests/data/symmetry_rdkit.py \
        > crates/react/tests/data/symmetry_rdkit.tsv

The first line is a comment with the RDKit version. Each other line is one
molecule: its name, its SMILES, and its classes. The classes are separated
by spaces. A class is the positions of its atoms in the SMILES, from 0,
separated by commas. The classes are in order of their first atom. The
test symmetry_rdkit.rs compares mm_react::distinct with this file.

The classes come from Chem.CanonicalRankAtoms(mol, breakTies=False,
includeChirality=False): two atoms are in one class if they have the same
rank. The ranking includes isotopes. It does not include the stereo,
because the symmetry classes of mm-react do not use it: enantiotopic atoms
are in one class. The ranking is a refinement of atom invariants and not
an exact test for an automorphism, so it can put two atoms in one class
that no automorphism maps one to the other.

The molecules are those of crates/descriptors/tests/data/descriptors_rdkit.py,
then the cases below: cages, fragments of C60, symmetric aromatics and
drugs, stereoisomers with internal symmetry, and molecules of more than
one component. The SMILES are read with their explicit hydrogen atoms, so
that the positions are those of mini-mol.
"""
import ast
import pathlib

import rdkit
from rdkit import Chem

DESCRIPTORS = pathlib.Path(__file__).parents[3] / "descriptors/tests/data/descriptors_rdkit.py"


def descriptor_molecules():
    """Returns the MOLECULES table of the descriptors script, without
    running that script."""
    tree = ast.parse(DESCRIPTORS.read_text())
    for node in tree.body:
        if isinstance(node, ast.Assign) and node.targets[0].id == "MOLECULES":
            return ast.literal_eval(node.value)
    raise ValueError("no MOLECULES table")


CASES = {
    # Cages and fragments of C60.
    "C60": (
        "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8"
        "c9c4c4c9c%10c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41"
    ),
    "corannulene": "c1cc2ccc3ccc4ccc5ccc1c1c2c3c4c51",
    "tricyclo[4.4.0.0(3,8)]decane (twistane)": "C1CC2CC3CCC2CC13",
    "bicyclo[3.3.3]undecane": "C12CCCC(CCC1)CCC2",
    "bicyclo[1.1.1]pentane": "C1C2CC1C2",
    "diamantane": "C1C2CC3C4CC5CC(C4)C(C2)C3C15",
    "1,3,5,7-tetramethyladamantane": "CC12CC3(C)CC(C)(C1)CC(C)(C2)C3",
    "[2.2]paracyclophane": "C1Cc2ccc(cc2)CCc2ccc1cc2",
    "fenestrane": "C1CC2CCC3CCC4CCC1C234",
    "spiro[5.5]undecane": "C1CCC2(CC1)CCCCC2",
    "triquinacene": "C1=CC2C=CC3C=CC1C23",
    # Symmetric aromatic compounds.
    "hexamethylbenzene": "Cc1c(C)c(C)c(C)c(C)c1C",
    "hexaphenylbenzene": "c1ccc(cc1)-c1c(-c2ccccc2)c(-c2ccccc2)c(-c2ccccc2)c(-c2ccccc2)c1-c1ccccc1",
    "mesitylene": "Cc1cc(C)cc(C)c1",
    "mellitic acid": "OC(=O)c1c(C(O)=O)c(C(O)=O)c(C(O)=O)c(C(O)=O)c1C(O)=O",
    "trimesic acid": "OC(=O)c1cc(cc(c1)C(O)=O)C(O)=O",
    "tetraphenylmethane": "c1ccc(cc1)C(c1ccccc1)(c1ccccc1)c1ccccc1",
    "1,2,4,5-tetrachlorobenzene": "Clc1cc(Cl)c(Cl)cc1Cl",
    "p-terphenyl": "c1ccc(cc1)-c1ccc(cc1)-c1ccccc1",
    "perylene": "c1cc2cccc3c4cccc5cccc(c(c1)c23)c54",
    "ferrocene": "[Fe+2].[cH-]1cccc1.[cH-]1cccc1",
    # Symmetric aliphatic compounds.
    "cyclohexane": "C1CCCCC1",
    "cyclooctane": "C1CCCCCCC1",
    "cyclopropane": "C1CC1",
    "pentaerythritol": "OCC(CO)(CO)CO",
    "tetramethylsilane": "C[Si](C)(C)C",
    "18-crown-6": "C1COCCOCCOCCOCCOCCO1",
    "12-crown-4": "C1COCCOCCOCCO1",
    "tetraethylammonium": "CC[N+](CC)(CC)CC",
    "triethylamine": "CCN(CC)CC",
    "squalene": "CC(C)=CCC/C(C)=C/CC/C(C)=C/CC/C=C(\\C)CC/C=C(\\C)CCC=C(C)C",
    "beta-carotene": (
        "CC1=C(C(C)(C)CCC1)/C=C/C(C)=C/C=C/C(C)=C/C=C/C=C(C)/C=C/C=C(C)/C=C/"
        "C1=C(C)CCCC1(C)C"
    ),
    # Symmetric drugs.
    "bisphenol A": "CC(C)(c1ccc(O)cc1)c1ccc(O)cc1",
    "DDT": "ClC(Cl)(Cl)C(c1ccc(Cl)cc1)c1ccc(Cl)cc1",
    "chlorhexidine": "Clc1ccc(cc1)NC(=N)NC(=N)NCCCCCCNC(=N)NC(=N)Nc1ccc(Cl)cc1",
    "hexachlorophene": "Oc1c(Cl)cc(Cl)c(Cl)c1Cc1c(O)c(Cl)cc(Cl)c1Cl",
    "pentamidine": "NC(=N)c1ccc(OCCCCCOc2ccc(cc2)C(N)=N)cc1",
    "propofol": "CC(C)c1cccc(C(C)C)c1O",
    "disulfiram": "CCN(CC)C(=S)SSC(=S)N(CC)CC",
    "succinylcholine": "C[N+](C)(C)CCOC(=O)CCC(=O)OCC[N+](C)(C)C",
    "decamethonium": "C[N+](C)(C)CCCCCCCCCC[N+](C)(C)C",
    "curcumin": "COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O",
    "suxamethonium fragment": "CC(=O)OCC[N+](C)(C)C",
    "benzophenone": "O=C(c1ccccc1)c1ccccc1",
    "diphenyl ether": "c1ccc(cc1)Oc1ccccc1",
    "busulfan": "CS(=O)(=O)OCCCCOS(C)(=O)=O",
    "carmustine": "ClCCNC(=O)N(CCCl)N=O",
    "thiotepa": "S=P(N1CC1)(N1CC1)N1CC1",
    # Stereoisomers with internal symmetry.
    "meso-2,3-butanediol": "C[C@@H](O)[C@H](C)O",
    "(R,R)-2,3-butanediol": "C[C@@H](O)[C@@H](C)O",
    "meso-2,3-dibromobutane": "C[C@@H](Br)[C@H](C)Br",
    "(R,R)-tartaric acid": "OC(=O)[C@H](O)[C@@H](O)C(=O)O",
    "trihydroxyglutaric acid, meso 1": "OC(=O)[C@H](O)[C@H](O)[C@H](O)C(=O)O",
    "trihydroxyglutaric acid, meso 2": "OC(=O)[C@H](O)[C@@H](O)[C@H](O)C(=O)O",
    "trihydroxyglutaric acid, chiral": "OC(=O)[C@H](O)[C@H](O)[C@@H](O)C(=O)O",
    "myo-inositol": "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    "scyllo-inositol": "O[C@H]1[C@@H](O)[C@H](O)[C@@H](O)[C@H](O)[C@@H]1O",
    "trans-1,2-dimethylcyclopropane": "C[C@@H]1C[C@H]1C",
    "cis-1,2-dimethylcyclopropane": "C[C@@H]1C[C@@H]1C",
    "trans-1,4-dimethylcyclohexane": "C[C@H]1CC[C@H](C)CC1",
    "cis-1,3-dimethylcyclobutane": "C[C@H]1C[C@@H](C)C1",
    "isopropanol with a meaningless centre": "C[C@H](C)O",
    "trans-2-butene": "C/C=C/C",
    "cis-2-butene": "C/C=C\\C",
    "(E,E)-2,4-hexadiene": "C/C=C/C=C/C",
    "(E,Z)-2,4-hexadiene": "C/C=C/C=C\\C",
    "trans-stilbene": "c1ccc(cc1)/C=C/c1ccccc1",
    "dimethyl fumarate": "COC(=O)/C=C/C(=O)OC",
    "R and S branches": "C[C@@H](Cl)[C@H](O)[C@H](C)Cl",
    "R and R branches": "C[C@@H](Cl)[C@H](O)[C@@H](C)Cl",
    "pentane-2,3,4-triol, meso 1": "C[C@H](O)[C@H](O)[C@@H](C)O",
    "cis-decalin": "C1CC[C@H]2CCCC[C@H]2C1",
    "trans-decalin": "C1CC[C@H]2CCCC[C@@H]2C1",
    "D-glucose": "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
    "alpha-D-glucose pentaacetate": (
        "CC(=O)OC[C@H]1O[C@H](OC(C)=O)[C@H](OC(C)=O)[C@@H](OC(C)=O)[C@@H]1OC(C)=O"
    ),
    "deuterated ethanol": "[2H]C([2H])([2H])CO",
    "monodeuterated toluene": "[2H]c1ccc(C)cc1",
    # Molecules of more than one component.
    "two cyclobutanes and cyclooctane": "C1CCC1.C1CCC1.C1CCCCCCC1",
    "two cyclopropanes and cyclohexane": "C1CC1.C1CC1.C1CCCCC1",
    "decalin and bicyclopentyl": "C1CCC2CCCCC2C1.C1CCC(C1)C1CCCC1",
    "benzene dimer": "c1ccccc1.c1ccccc1",
    "sodium benzoate": "[Na+].[O-]C(=O)c1ccccc1",
}


def read(smiles):
    """Reads a SMILES and keeps the explicit hydrogen atoms."""
    params = Chem.SmilesParserParams()
    params.removeHs = False
    return Chem.MolFromSmiles(smiles, params)


print(f"# RDKit {rdkit.__version__}")
molecules = descriptor_molecules()
molecules.update(CASES)
for name, smiles in molecules.items():
    mol = read(smiles)
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=False))
    classes = {}
    for atom, rank in enumerate(ranks):
        classes.setdefault(rank, []).append(atom)
    text = " ".join(",".join(map(str, atoms)) for atoms in sorted(classes.values()))
    print(f"{name}\t{smiles}\t{text}")
