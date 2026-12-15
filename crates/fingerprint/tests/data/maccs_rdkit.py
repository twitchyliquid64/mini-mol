"""Writes the MACCS keys that RDKit calculates for each molecule, as
tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/fingerprint/tests/data/maccs_rdkit.py \
        > crates/fingerprint/tests/data/maccs_rdkit.tsv

The molecules are those of crates/descriptors/tests/data/descriptors_rdkit.tsv.
The first line is a comment with the RDKit version. Each other line is one
molecule: the name, the SMILES and the keys of MACCSkeys.GenMACCSKeys,
separated by commas. The test maccs_rdkit.rs compares mm-fingerprint with
this file.
"""
import pathlib

import rdkit
from rdkit import Chem
from rdkit.Chem import MACCSkeys

HERE = pathlib.Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "descriptors" / "tests" / "data" / "descriptors_rdkit.tsv"

print(f"# RDKit {rdkit.__version__}")
for line in SOURCE.read_text().splitlines():
    if line.startswith("#") or line.startswith("name\t"):
        continue
    name, smiles = line.split("\t")[:2]
    keys = MACCSkeys.GenMACCSKeys(Chem.MolFromSmiles(smiles))
    print(name, smiles, ",".join(str(key) for key in keys.GetOnBits()), sep="\t")
