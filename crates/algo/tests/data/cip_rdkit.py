"""Writes the CIP labels that RDKit's CIP labeler gives each molecule, as
tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/algo/tests/data/cip_rdkit.py \
        > crates/algo/tests/data/cip_rdkit.tsv

The first line is a comment with the RDKit version. Each other line is one
molecule: its name, its SMILES, and its labels. A label is the position of
the atom in the SMILES, from 1, and the descriptor, as in "2R". A double
bond gives a label for each of its two atoms. The labels are sorted and
separated by spaces. The test cip_rdkit.rs compares mm-algo with this file.

The molecules are those of crates/descriptors/tests/data/descriptors_rdkit.py
that have stereo, then the cases below: pseudo-asymmetric centres, centres
that rules 3 to 5 decide, isotopes, heteroatom centres, double bonds in
rings, and centres next to aromatic rings with more than one Kekule form.

The molecules are read as in RDKit's own CIP validation script: without
sanitisation first, so that RDKit keeps every stated configuration, as
mini-mol does.
"""
import ast
import pathlib

import rdkit
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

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
    # Pseudo-asymmetric centres (r/s).
    "trihydroxyglutaric acid, meso 1": "OC(=O)[C@H](O)[C@H](O)[C@H](O)C(=O)O",
    "trihydroxyglutaric acid, meso 2": "OC(=O)[C@H](O)[C@@H](O)[C@H](O)C(=O)O",
    "trihydroxyglutaric acid, chiral": "OC(=O)[C@H](O)[C@H](O)[C@@H](O)C(=O)O",
    "pentane-2,3,4-triol, meso 1": "C[C@H](O)[C@H](O)[C@@H](C)O",
    "pentane-2,3,4-triol, meso 2": "C[C@H](O)[C@@H](O)[C@@H](C)O",
    "2,4-dichloropentan-3-ol, meso": "C[C@H](Cl)[C@H](O)[C@@H](C)Cl",
    "ribitol": "OC[C@H](O)[C@H](O)[C@H](O)CO",
    "xylitol": "OC[C@H](O)[C@@H](O)[C@H](O)CO",
    "myo-inositol": "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    "scyllo-inositol": "O[C@H]1[C@@H](O)[C@H](O)[C@@H](O)[C@H](O)[C@@H]1O",
    "cis-1,4-dimethylcyclohexane": "C[C@H]1CC[C@@H](C)CC1",
    "trans-1,4-dimethylcyclohexane": "C[C@H]1CC[C@H](C)CC1",
    "cis-4-methylcyclohexanol": "C[C@H]1CC[C@@H](O)CC1",
    "cis-1,3-dimethylcyclobutane": "C[C@H]1C[C@@H](C)C1",
    # Centres that rule 3 (Z before E) decides.
    "E and Z propenyl carbinol": "C/C=C/[C@H](O)/C=C\\C",
    "E and Z propenyl carbinol, inverted": "C/C=C/[C@@H](O)/C=C\\C",
    # Centres that rules 4 and 5 decide: two branches with the same
    # constitution and different configurations.
    "R and S branches": "C[C@@H](Cl)[C@H](O)[C@H](C)Cl",
    "R and R branches": "C[C@@H](Cl)[C@H](O)[C@@H](C)Cl",
    "two-centre branches, like and unlike": "C[C@@H](O)[C@H](O)C(F)[C@H](O)[C@@H](C)O",
    "double bond between pseudo-asymmetric ends": "C[C@H](O)C(/C=C/C([C@@H](C)O)[C@H](C)O)[C@@H](C)O",
    # Isotopes (rule 2).
    "deuterated ethanol": "[2H][C@@H](C)O",
    "deuterated and tritiated methanol": "[2H][C@](O)([3H])C",
    "carbon-13 butanol": "[13CH3][C@H](O)CC",
    "oxygen-18 alcohol": "C[C@H]([18OH])CO",
    "hydrogen and protium": "[1H][C@H](C)O",
    # Centres on heteroatoms.
    "methyl ethyl sulfoxide": "C[S@@](=O)CC",
    "methyl phenyl sulfoxide": "C[S@](=O)c1ccccc1",
    "phosphine oxide": "C[P@](=O)(CC)c1ccccc1",
    "phosphate triester": "CO[P@](=O)(OCC)OC(C)C",
    "sulfonium": "C[S@+](CC)c1ccccc1",
    "ammonium": "C[N@+](CC)(CCC)c1ccccc1",
    "aziridine nitrogen": "C[N@]1CC1C",
    "Troger's base": "Cc1ccc2c(c1)C[N@]1Cc3cc(C)ccc3N(C2)C1",
    "silane": "C[Si@](CC)(c1ccccc1)Cl",
    # Double bonds.
    "fumaric acid": "OC(=O)/C=C/C(=O)O",
    "maleic acid": "OC(=O)/C=C\\C(=O)O",
    "acetaldehyde oxime E": "C/C=N/O",
    "acetaldehyde oxime Z": "C/C=N\\O",
    "benzaldehyde imine": "C/N=C/c1ccccc1",
    "trans-cyclooctene": "C1CCC/C=C/CC1",
    "cis-cyclooctene": "C1CCC/C=C\\CC1",
    "tetrasubstituted alkene": "CC/C(C)=C(\\CC)C(C)C",
    "chlorofluoroethene": "F/C(Cl)=C/Br",
    "conjugated diene": "C/C=C/C=C\\C",
    "retinol-like triene": "CC(C)=CC/C=C(C)/C=C/C=C(\\C)CO",
    # Centres next to aromatic rings with more than one Kekule form.
    "phenyl and pyridyl carbinol": "O[C@@H](c1ccccc1)c1ccccn1",
    "2-pyridyl and 3-pyridyl carbinol": "O[C@@H](c1cccnc1)c1ccccn1",
    "pyrrolyl and furyl carbinol": "O[C@@H](c1ccc[nH]1)c1ccco1",
    "pyrrolide anion": "C[C@H](O)c1ccc[n-]1",
    "pyridinium": "C[C@H](O)c1cccc[n+]1C",
    "imidazolyl and thiazolyl carbinol": "O[C@H](c1ncc[nH]1)c1nccs1",
    "naphthyl carbinol": "C[C@H](O)c1cccc2ccccc12",
    "quinolinyl carbinol": "C[C@H](O)c1ccnc2ccccc12",
    "azulenyl carbinol": "C[C@H](O)c1ccc2cccccc12",
    "cyclopentadienide": "C[C@H](O)C1=CC=C[CH-]1",
    # Ring closures (rule 1b).
    "bicyclo[2.2.1] with a bridge substituent": "O[C@@H]1C[C@H]2CC[C@@H]1C2",
    "bicyclo[2.2.2]octanol": "O[C@H]1CC2CCC1CC2",
    "spiro centre": "C1CC[C@]2(C1)CCOC2",
    "fused rings with a ring junction": "C1CC[C@H]2CCCC[C@@H]2C1",
    "cyclohexene centre": "C[C@H]1CC=CCC1",
    # Wildcard atoms. A wildcard has the atomic number 0.
    "wildcard, methyl and amine": "*[C@H](C)N",
    "wildcard, methyl and amine, other hand": "*[C@@H](C)N",
    "wildcard in place of the hydrogen": "*[C@](C)(N)O",
    "wildcard and deuterium": "*[C@]([2H])(C)N",
    "two labelled wildcards": "[1*][C@H]([2*])N",
    "two labelled wildcards, other hand": "[1*][C@@H]([2*])N",
    "wildcard with and without a label": "[1*][C@H](*)N",
    "two labelled wildcards and no hydrogen": "[1*][C@]([2*])(C)N",
    "wildcard at the end of a branch": "CC[C@H](C*)CC",
    "wildcard on one of two ethyls": "*CC[C@H](C)CC",
    "labelled wildcards at the ends of two branches": "[1*]C[C@H](C)C[2*]",
    "wildcard on a double bond": "*/C=C/C",
    "wildcard on a double bond, cis": "*/C=C\\C",
    "wildcard and methyl on one end": "*/C(C)=C/C",
    "wildcard and hydrogen on each end": "*/C=C/*",
    "two labelled wildcards on one end": "[1*]/C([2*])=C/C",
    "wildcard on a ring centre": "*[C@H]1CC[C@@H](C)CC1",
    "wildcard is the centre": "C[*@](N)(O)F",
    "amide residue with wildcards": "*N[C@@H](C)C(*)=O",
    "amide residue with labels": "[1*]N[C@@H](C)C([2*])=O",
    "wildcard beside a sulfoxide": "*[S@](C)=O",
}

print(f"# RDKit {rdkit.__version__}")
molecules = {
    name: smiles
    for name, smiles in descriptor_molecules().items()
    if "@" in smiles or "/" in smiles or "\\" in smiles
}
molecules.update(CASES)
for name, smiles in molecules.items():
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    Chem.SanitizeMol(mol)
    Chem.SetBondStereoFromDirections(mol)
    rdCIPLabeler.AssignCIPLabels(mol)
    labels = []
    for atom in mol.GetAtoms():
        if atom.HasProp("_CIPCode"):
            labels.append((atom.GetIdx() + 1, atom.GetProp("_CIPCode")))
    for bond in mol.GetBonds():
        if bond.HasProp("_CIPCode"):
            code = bond.GetProp("_CIPCode")
            labels.append((bond.GetBeginAtomIdx() + 1, code))
            labels.append((bond.GetEndAtomIdx() + 1, code))
    text = " ".join(f"{i}{code}" for i, code in sorted(labels))
    print(f"{name}\t{smiles}\t{text}")
