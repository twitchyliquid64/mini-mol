"""Writes the result of each standardisation operation of RDKit for each
input molecule, as tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/standardise/tests/data/standardise_rdkit.py \
        > crates/standardise/tests/data/standardise_rdkit.tsv

The first line is a comment with the RDKit version. Each other line is
one case: the operation, the input SMILES, and the SMILES of the molecule
that RDKit returns. The test rdkit.rs compares mm-standardise with this
file.

RDKit reads each input with its default sanitisation. A line that starts
with "# skipped" names an input that RDKit does not read.
"""
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize as std

RDLogger.DisableLog("rdApp.*")

# Salts, solvates and mixtures.
FRAGMENTS = [
    "CCO",
    "[Na+].[Cl-]",
    "[Na+].CC(=O)[O-]",
    "CC(=O)[O-].[Na+]",
    "CN(C)C.Cl",
    "CN(C)C.Cl.Cl.Br",
    "c1ccccc1C(=O)O.O",
    "c1ccccc1C(=O)O.O.O",
    "[NH4+].[Cl-]",
    "O.O",
    "CCO.O",
    "CCO.CCO",
    "CCCO.CCO",
    "CC(C)O.CC(=O)O",
    "Cc1ccccc1.c1ccccc1",
    "Cc1ccccc1C.Cc1ccccc1",
    "OC(=O)C(F)(F)F.NCc1ccccc1",
    "CS(=O)(=O)O.CN1CCC[C@H]1c1cccnc1",
    "OS(=O)(=O)O.NCCc1ccccc1.NCCc1ccccc1",
    "[O-][N+](=O)[O-].[Ag+]",
    "[O-][N+](=O)[O-].[K+]",
    "OP(=O)(O)O.CN1CCCC1",
    "F[P-](F)(F)(F)(F)F.CCCC[n+]1ccn(C)c1",
    "ClCCl.CC(=O)Nc1ccc(O)cc1",
    "ClC(Cl)Cl.c1ccc2ccccc2c1",
    "C1CCOC1.CC(C)(C)c1ccccc1",
    "C1COCCO1.OC(=O)c1ccccn1",
    "CC#N.CC(=O)c1ccccc1",
    "CN(C)C=O.Oc1ccccc1",
    "CS(C)=O.Nc1ccccc1",
    "CCOC(C)=O.O=C1CCCCC1",
    "c1ccncc1.OC(=O)c1ccccc1",
    "CCCCCC.CCCCCCC.CCCCCCCC",
    "[Li+].[Br-].CCOCC",
    "[Ca+2].CC(=O)[O-].CC(=O)[O-]",
    "[Mg+2].[Cl-].[Cl-].O.O.O.O.O.O",
    "[Zn+2].[O-]C(=O)CCC(=O)[O-]",
    "[Ba+2].[O-]S(=O)(=O)[O-]",
    "[Al+3].[OH-].[OH-].[OH-]",
    "[K+].[I-].II",
    "[H+].[Cl-]",
    "S.CCS",
    "CN.CNC",
    "CNC.Cl",
    "OC(=O)C(O)C(O)C(=O)O.CN(C)CCc1c[nH]c2ccccc12",
    "OC(=O)/C=C/C(=O)O.CC(C)NCC(O)c1ccc(O)c(O)c1",
    "OC(=O)/C=C\\C(=O)O.CN(C)CCCN1c2ccccc2CCc2ccccc12",
    "Cl.Cl.NCCN",
    "[Na+].[Na+].[O-]C(=O)C(=O)[O-]",
    "CC(=O)O.CC(=O)O",
    "CC(C)=O.CCC(C)=O",
    "COCCOC.COC(C)(C)C",
    "CN1CCCC1=O.CN(C)C(C)=O",
    "CC(C)OC(C)C.CCCCO.CC(C)(C)O",
    "ClCCCl.C1CCCCC1.C1CCCCCC1",
    "[Bi+3].[Sr+2].[F-]",
    "OS(=O)(=O)C(F)(F)F.CCN(CC)CC",
    "OC=O.CCN",
    "[13CH4].C",
    "[2H]O[2H].O",
]

# Mixtures where the choice of the largest component is not trivial.
LARGEST = [
    "CCO.CCCO",
    "CCCO.CCO",
    "[Na+].CC(=O)[O-]",
    "CCCCCC.c1ccccc1Br",
    "OCCO.NCCN",
    "CCO.COC",
    "COC.CCO",
    "CC(C)C.CCCC",
    "CCCC.CC(C)C",
    "[Br-].[I-]",
    "O.[OH-]",
    "[OH-].O",
    "C.[13CH4]",
    "CC[NH3+].CCN",
    "c1ccccc1.C1CCCCC1",
    "ClC(Cl)(Cl)Cl.CCCCCC",
    "O=S(=O)(O)O.CCCCN",
    "[Hg+2].[Cl-].[Cl-]",
    "F[P-](F)(F)(F)(F)F.CCCC[n+]1ccn(C)c1",
    "NCC(=O)O.NCCC(=O)O.NC(C)C(=O)O",
    "C[C@H](N)C(=O)O.C[C@@H](N)C(=O)O",
    "OC(=O)/C=C/C(=O)O.OC(=O)/C=C\\C(=O)O",
]


OPERATIONS = [
    ("remove_fragments", FRAGMENTS + LARGEST, lambda m: std.FragmentRemover().remove(m)),
    (
        "largest_fragment",
        FRAGMENTS + LARGEST,
        lambda m: std.LargestFragmentChooser().choose(m),
    ),
    (
        "largest_fragment_organic",
        FRAGMENTS + LARGEST,
        lambda m: std.LargestFragmentChooser(preferOrganic=True).choose(m),
    ),
]


def main():
    print(f"# RDKit {rdkit.__version__}")
    for name, inputs, operation in OPERATIONS:
        for smiles in dict.fromkeys(inputs):
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                print(f"# skipped\t{name}\t{smiles}")
                continue
            print(name, smiles, Chem.MolToSmiles(operation(mol)), sep="\t")


main()
