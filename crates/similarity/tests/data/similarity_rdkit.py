"""Writes random pairs of fingerprints and the similarities that RDKit
calculates for them, as tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/similarity/tests/data/similarity_rdkit.py \
        > crates/similarity/tests/data/similarity_rdkit.tsv

The first line is a comment with the RDKit version. Each other line is one
pair. A bit pair has the columns "bits", the size, the two fingerprints as
FPS hex text, the two Tversky weights, and the Tanimoto, Dice and Tversky
similarities. A count pair has the columns "counts", the size ("sparse" or a
number), the two fingerprints as "code:count" items separated by spaces,
the two Tversky weights, and the three similarities. The test
similarity_rdkit.rs compares mm-similarity with this file.

The random numbers have a fixed seed, so the file does not change between
runs.
"""
import random

import rdkit
from rdkit import DataStructs

rng = random.Random(20261214)

print(f"# RDKit {rdkit.__version__}")


def weights():
    return rng.choice([(1.0, 1.0), (0.5, 0.5), (0.0, 0.0), (1.0, 0.0)] + [
        (round(rng.random(), 3), round(rng.random(), 3)) for _ in range(4)
    ])


def bit_vector(size):
    kind = rng.random()
    if kind < 0.05:
        density = 0.0
    elif kind < 0.1:
        density = 1.0
    else:
        density = rng.choice([0.01, 0.05, 0.2, 0.5, 0.9])
    bv = DataStructs.ExplicitBitVect(size)
    for bit in range(size):
        if rng.random() < density:
            bv.SetBit(bit)
    return bv


for index in range(200):
    size = [64, 1024, 2048][index % 3]
    a = bit_vector(size)
    b = a if index % 50 == 7 else bit_vector(size)
    alpha, beta = weights()
    print(
        "bits", size, DataStructs.BitVectToFPSText(a),
        DataStructs.BitVectToFPSText(b), alpha, beta,
        repr(DataStructs.TanimotoSimilarity(a, b)),
        repr(DataStructs.DiceSimilarity(a, b)),
        repr(DataStructs.TverskySimilarity(a, b, alpha, beta)),
        sep="\t",
    )


def count_vector(size):
    vector = (
        DataStructs.ULongSparseIntVect(2**63)
        if size is None
        else DataStructs.ULongSparseIntVect(size)
    )
    limit = 2**63 if size is None else size
    if rng.random() < 0.05:
        return vector
    for _ in range(rng.randint(1, 60)):
        code = rng.randrange(limit) if size is None or rng.random() < 0.5 else rng.randrange(min(limit, 40))
        vector[code] += rng.randint(1, 9)
    return vector


def text(vector):
    return " ".join(
        f"{code}:{count}" for code, count in sorted(vector.GetNonzeroElements().items())
    )


for index in range(200):
    size = [None, 2048, 64][index % 3]
    a = count_vector(size)
    b = count_vector(size)
    if size is None:
        # Codes in common, so that the intersection is not empty.
        for code in list(a.GetNonzeroElements())[: index % 5]:
            b[code] += 1
    alpha, beta = weights()
    print(
        "counts", "sparse" if size is None else size, text(a), text(b), alpha, beta,
        repr(DataStructs.TanimotoSimilarity(a, b)),
        repr(DataStructs.DiceSimilarity(a, b)),
        repr(DataStructs.TverskySimilarity(a, b, alpha, beta)),
        sep="\t",
    )
