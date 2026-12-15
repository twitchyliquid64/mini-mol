"""Writes the RDKit path fingerprints of each molecule, as tab-separated
values.

Run from the repository root:

    uv run --with rdkit python -I crates/fingerprint/tests/data/paths_rdkit.py \
        > crates/fingerprint/tests/data/paths_rdkit.tsv

The molecules are those of crates/descriptors/tests/data/descriptors_rdkit.tsv.
The first line is a comment with the RDKit version. Each other line is one
molecule, with these columns:

- name and SMILES;
- sparse: the sparse counts of GetRDKitFPGenerator with 1 bit for each
  feature, as "code:count" items separated by spaces;
- bits: the bits of GetRDKitFPGenerator with its defaults (size 2048, 2
  bits for each feature, paths of 1 to 7 bonds, branched);
- linear: the bits with branchedPaths=False;
- order: the bits with useBondOrder=False.

Bits are in the hex form of the FPS format (BitVectToFPSText). The test paths_rdkit.rs compares
mm-fingerprint with this file.
"""
import pathlib

import rdkit
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator as gen

HERE = pathlib.Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "descriptors" / "tests" / "data" / "descriptors_rdkit.tsv"


def bits(fp):
    return DataStructs.BitVectToFPSText(fp)


sparse = gen.GetRDKitFPGenerator(numBitsPerFeature=1)
default = gen.GetRDKitFPGenerator()
linear = gen.GetRDKitFPGenerator(branchedPaths=False)
order = gen.GetRDKitFPGenerator(useBondOrder=False)

print(f"# RDKit {rdkit.__version__}")
for line in SOURCE.read_text().splitlines():
    if line.startswith("#") or line.startswith("name\t"):
        continue
    name, smiles = line.split("\t")[:2]
    mol = Chem.MolFromSmiles(smiles)
    counts = sparse.GetSparseCountFingerprint(mol).GetNonzeroElements()
    print(
        name,
        smiles,
        " ".join(f"{code}:{count}" for code, count in sorted(counts.items())),
        bits(default.GetFingerprint(mol)),
        bits(linear.GetFingerprint(mol)),
        bits(order.GetFingerprint(mol)),
        sep="\t",
    )
