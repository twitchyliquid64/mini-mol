"""Writes the BRICS fragments that RDKit makes for each molecule, as
tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/fragment/tests/data/brics_rdkit.py \
        > crates/fragment/tests/data/brics_rdkit.tsv

The molecules are those of crates/descriptors/tests/data/descriptors_rdkit.tsv,
then the cases below. The first line is a comment with the RDKit version.
Each other line is one molecule, with these columns:

- name and SMILES;
- fragments: the SMILES of each fragment of BRICS.BRICSDecompose, sorted,
  with spaces between them;
- fragments_min_3: the same with minFragmentSize=3.

Each SMILES of RDKit is in a Kekule form.

The test brics_rdkit.rs compares mm-fragment with this file.
"""
import pathlib

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import BRICS

HERE = pathlib.Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "descriptors" / "tests" / "data" / "descriptors_rdkit.tsv"

CASES = {
    "rdkit example": "C1CC1Oc1ccccc1-c1ncc(OC)cc1",
    "dipropyl ether": "CCCOCCC",
    "dibutyl ether": "CCCCOCCCC",
    "butyl isopropyl ether": "CCCCOC(C)C",
    "phenylpyridine": "c1ccccc1-c1ncccc1",
    # One example for each rule.
    "urea": "c1ccccc1NC(=O)NC1CCCCC1",
    "urea with three substituents": "c1ccccc1N(C)C(=O)NC1CCCCC1",
    "amide": "c1ccccc1C(=O)NC1CCCCC1",
    "primary amide": "c1ccccc1C(=O)N",
    "ester": "c1ccccc1C(=O)OC1CCCCC1",
    "carboxylic acid": "c1ccccc1C(=O)O",
    "carbamate": "c1ccccc1NC(=O)OC1CCCCC1",
    "secondary amine": "c1ccccc1CNC1CCCCC1",
    "tertiary amine": "c1ccccc1CN(CC1CC1)C1CCCCC1",
    "aniline": "c1ccccc1Nc1ccncc1",
    "amine beside a carbonyl": "c1ccccc1CNC(=O)C1CCCCC1",
    "ammonium": "c1ccccc1C[NH2+]C1CCCCC1",
    "cyclic amine": "c1ccccc1CN1CCCCC1",
    "cyclic amine with an aryl group": "c1ccccc1N1CCOCC1",
    "piperazine with two groups": "c1ccccc1CN1CCN(CC1)C1CCCC1",
    "ether": "c1ccccc1COC1CCCCC1",
    "diaryl ether": "c1ccccc1Oc1ccncc1",
    "ether in a ring": "c1ccccc1C1CCCO1",
    "olefin": "c1ccccc1C=CC1CCCCC1",
    "olefin with a geometry": "c1ccccc1/C=C/C1CCCCC1",
    "olefin in a ring": "C1CCC=CC1c1ccccc1",
    "exocyclic olefin": "C1CCCCC1=CC1CCCC1",
    "N-alkylimidazole": "c1cncn1CC1CCCCC1",
    "N-arylpyrazole": "c1ccnn1-c1ccccc1",
    "lactam": "O=C1CCCN1CC1CCCCC1",
    "biaryl": "Cc1ccccc1-c1ccc(O)cc1",
    "sulfonamide": "c1ccccc1S(=O)(=O)NC1CCCCC1",
    "sulfonamide with three substituents": "c1ccccc1S(=O)(=O)N(C)C1CCCCC1",
    # Small fragments.
    "methyl ester": "c1ccccc1C(=O)OC",
    "ethyl ester": "c1ccccc1C(=O)OCC",
    "propyl ester": "c1ccccc1C(=O)OCCC",
    "isopropyl ester": "c1ccccc1C(=O)OC(C)C",
    "butyl ester": "c1ccccc1C(=O)OCCCC",
    "cyclopropyl ester": "c1ccccc1C(=O)OC1CC1",
    "allyl ester": "c1ccccc1C(=O)OCC=C",
    "acetate": "CC(=O)Oc1ccccc1",
    "propanoate": "CCC(=O)Oc1ccccc1",
    "butanoate": "CCCC(=O)Oc1ccccc1",
    "propane with three ethers": "c1ccccc1OCC(Oc1ccccc1)COc1ccccc1",
    "propane with two ethers": "c1ccccc1OCCCOc1ccccc1",
    "propane with ethers on two atoms": "c1ccccc1OCC(C)Oc1ccccc1",
    "ethane with two amines": "c1ccccc1CNCCNCc1ccccc1",
    "dimethylamine": "c1ccccc1CN(C)C",
    # Stereo.
    "centre beside an amide": "C[C@H](c1ccccc1)NC(=O)c1ccncc1",
    "centre beside an amine": "CC[C@H](c1ccccc1)NCc1ccncc1",
    "centre beside an ether": "CC[C@H](c1ccccc1)OCc1ccncc1",
    "centre away from the cut": "C[C@H](O)C(c1ccccc1)NC(=O)c1ccncc1",
    "dipeptide": "C[C@H](N)C(=O)N[C@@H](Cc1ccccc1)C(=O)O",
    # Wildcards in the molecule.
    "wildcard on an amide": "*C(=O)NCc1ccccc1",
    "labelled wildcard": "[1*]c1ccccc1C(=O)NC1CCCCC1",
    # Charges and more than one part.
    "carboxylate ester": "[O-]C(=O)CCC(=O)OC1CCCCC1",
    "two parts": "c1ccccc1C(=O)NC1CCCCC1.c1ccccc1C(=O)OC1CCCC1",
    # BRICS environments.
    "rdkit brics example": "CCCOCc1cc(c2ncccc2)ccc1",
    "nexavar": "CNC(=O)C1=NC=CC(OC2=CC=C(NC(=O)NC3=CC(=C(Cl)C=C3)C(F)(F)F)C=C2)=C1",
    "ethyl propyl ether": "CCCOCC",
    "propoxy ketone": "CCCOCCC(=O)c1ccccc1",
    "2-butene": "CC=CC",
    "2-butene with a geometry": "C/C=C/C",
    "lactam in a ring": "O=C1NCCC1",
    "gem-dimethyl on a ring": "CC1(C)CCCCC1",
    "thioether": "c1ccccc1SCC1CCCCC1",
    "sulfone": "c1ccccc1S(=O)(=O)C1CCCCC1",
    "aryl ketone": "CC(=O)c1ccccc1",
    "alkyl on a pyridine nitrogen": "CCn1cccc1",
    "lactam nitrogen with an aryl group": "O=C1CCCN1c1ccccc1",
    "ring carbon beside an oxygen": "CCC1CCCO1",
    "aryl beside a ring heteroatom": "CCc1ncccc1",
    "styrene with a geometry": "C/C(=C\\c1ccccc1)C(=O)NC1CCCC1",
    "wildcard on a carbonyl": "*C(=O)NCc1ccccc1",
    "wildcard on an oxygen": "[3*]OCc1ccccc1",
}


def kekule(mol):
    mol = Chem.Mol(mol)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    return Chem.MolToSmiles(mol)


def text(mols):
    return " ".join(sorted(kekule(mol) for mol in mols)) or "-"


def molecules():
    for line in SOURCE.read_text().splitlines():
        if line.startswith("#") or line.startswith("name\t"):
            continue
        yield line.split("\t")[:2]
    yield from CASES.items()


RDLogger.DisableLog("rdApp.*")
print(f"# RDKit {rdkit.__version__}. Generated by brics_rdkit.py.")
for name, smiles in molecules():
    mol = Chem.MolFromSmiles(smiles)
    print(
        "\t".join(
            [
                name,
                smiles,
                text(BRICS.BRICSDecompose(mol, returnMols=True)),
                text(BRICS.BRICSDecompose(mol, returnMols=True, minFragmentSize=3)),
            ]
        )
    )
