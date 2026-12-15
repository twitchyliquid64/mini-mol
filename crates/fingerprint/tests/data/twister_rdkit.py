"""Writes 1000 pairs of a seed and the first value of RDKit's random
source for that seed, as tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/fingerprint/tests/data/twister_rdkit.py \
        > crates/fingerprint/tests/data/twister_rdkit.tsv

RDKit does not expose its random source. A path fingerprint with 2 bits
for each feature sets the bit of the code of a path and a second bit from
the random source, seeded with the code. With a size of 2^31, the second
bit is the value of the random source. The script pairs the code of each
path (from the sparse counts) with its second bit, for paths of the
molecules of crates/descriptors/tests/data/descriptors_rdkit.tsv. The first
line is a comment with the RDKit version. Each other line is a code and its
value. The test in src/random.rs compares the twister with this file.
"""
import pathlib

import rdkit
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator as gen

HERE = pathlib.Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "descriptors" / "tests" / "data" / "descriptors_rdkit.tsv"
SIZE = 2**31

one = gen.GetRDKitFPGenerator(fpSize=SIZE, numBitsPerFeature=1, maxPath=3)
two = gen.GetRDKitFPGenerator(fpSize=SIZE, numBitsPerFeature=2, maxPath=3)
pairs = {}
for line in SOURCE.read_text().splitlines():
    if line.startswith("#") or line.startswith("name\t"):
        continue
    mol = Chem.MolFromSmiles(line.split("\t")[1])
    codes = gen.AdditionalOutput()
    codes.AllocateBitPaths()
    bits = gen.AdditionalOutput()
    bits.AllocateBitPaths()
    one.GetSparseCountFingerprint(mol, additionalOutput=codes)
    two.GetFingerprint(mol, additionalOutput=bits)
    bits_of_path = {}
    for bit, paths in bits.GetBitPaths().items():
        for path in paths:
            bits_of_path.setdefault(tuple(path), set()).add(bit)
    for code, paths in codes.GetBitPaths().items():
        for path in paths:
            # A path whose two bits are equal gives no value.
            second = bits_of_path[tuple(path)] - {code % SIZE}
            if len(second) == 1:
                pairs[code] = second.pop()
    if len(pairs) >= 1000:
        break

print(f"# RDKit {rdkit.__version__}")
for code, value in sorted(pairs.items())[:1000]:
    print(code, value, sep="\t")
