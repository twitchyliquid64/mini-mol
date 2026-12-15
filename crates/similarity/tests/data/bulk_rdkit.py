"""Writes the ECFP4 fingerprints of 300 molecules and the results of RDKit's
bulk operations on them.

Run from the repository root:

    uv run --with rdkit python -I crates/similarity/tests/data/bulk_rdkit.py

The script writes two files next to itself:

- bulk_rdkit_fps.tsv: the name of each molecule and its ECFP4 fingerprint
  (GetMorganGenerator, radius 2, size 2048) as FPS hex. The molecules are
  the first 300 of crates/descriptors/tests/data/descriptors_rdkit.tsv.
- bulk_rdkit.tsv: the results, one per line. The first field names the
  operation:
  - "best", the query, then the best 10 as "index:similarity" items. The
    similarity is the Tanimoto similarity of BulkTanimotoSimilarity. The
    order is decreasing similarity, then increasing index.
  - "butina", the distance threshold, the reordering (0 or 1), then the
    clusters of Butina.ClusterData. The distances are 1 minus the Tanimoto
    similarity. Each cluster is a list of items separated by commas, with
    the centroid first.
  - "maxmin", the first pick, then the 30 picks of
    MaxMinPicker.LazyBitVectorPick with that first pick.

The first line of each file is a comment with the RDKit version. The test
bulk_rdkit.rs compares mm-similarity with these files.
"""
import pathlib

import rdkit
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.ML.Cluster import Butina
from rdkit.SimDivFilters import MaxMinPicker

HERE = pathlib.Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "descriptors" / "tests" / "data" / "descriptors_rdkit.tsv"
COUNT = 300

molecules = []
for line in SOURCE.read_text().splitlines():
    if line.startswith("#") or line.startswith("name\t"):
        continue
    molecules.append(line.split("\t")[:2])
molecules = molecules[:COUNT]

generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fps = [generator.GetFingerprint(Chem.MolFromSmiles(smiles)) for _, smiles in molecules]
header = f"# RDKit {rdkit.__version__}"

with open(HERE / "bulk_rdkit_fps.tsv", "w") as out:
    print(header, file=out)
    for (name, _), fp in zip(molecules, fps):
        print(name, DataStructs.BitVectToFPSText(fp), sep="\t", file=out)

with open(HERE / "bulk_rdkit.tsv", "w") as out:
    print(header, file=out)
    for query in range(0, COUNT, 15):
        similarities = DataStructs.BulkTanimotoSimilarity(fps[query], fps)
        best = sorted(range(COUNT), key=lambda i: (-similarities[i], i))[:10]
        items = " ".join(f"{i}:{similarities[i]!r}" for i in best)
        print("best", query, items, sep="\t", file=out)
    distances = [
        1.0 - similarity
        for i in range(1, COUNT)
        for similarity in DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
    ]
    for threshold in (0.2, 0.4, 0.6):
        for reordering in (False, True):
            clusters = Butina.ClusterData(
                distances, COUNT, threshold, isDistData=True, reordering=reordering
            )
            text = " ".join(",".join(str(i) for i in cluster) for cluster in clusters)
            print("butina", threshold, int(reordering), text, sep="\t", file=out)
    picker = MaxMinPicker()
    for first in (0, 123):
        picks = picker.LazyBitVectorPick(fps, COUNT, 30, firstPicks=[first])
        print("maxmin", first, ",".join(str(i) for i in picks), sep="\t", file=out)
