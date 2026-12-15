"""Writes the Morgan fingerprints that RDKit calculates for each molecule,
as tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/fingerprint/tests/data/morgan_rdkit.py \
        > crates/fingerprint/tests/data/morgan_rdkit.tsv

The molecules are those of crates/descriptors/tests/data/descriptors_rdkit.tsv.
The first line is a comment with the RDKit version. Each other line is one
molecule, with these columns:

- name and SMILES;
- environments: the sparse counts of radius 3, as items "code:radius:count"
  separated by spaces. The radius is that of the environments that give the
  code. The sparse counts of a radius r are the items with a radius of at
  most r. The script checks this against the fingerprints of radius 0, 1
  and 2;
- ecfp4_2048 and ecfp4_1024: the bits of radius 2, as numbers separated by
  commas;
- ecfp4_simulated: the bits of radius 2 and size 2048 with count
  simulation;
- chiral: the sparse counts of radius 2 with chirality, as "code:count"
  items, or "-" for a molecule with no stereo in its SMILES;
- info: for the first 20 molecules with at least 8 atoms, the bit
  information of ECFP4 with size 2048, as items "bit:atom/radius,..."
  separated by spaces, or "-";
- features: the feature invariant of each atom, separated by commas, from
  rdMolDescriptors.GetFeatureInvariants;
- fcfp4: the sparse counts of FCFP4 (radius 2 with the feature invariants)
  as "code:count" items.

The test morgan_rdkit.rs compares mm-fingerprint with this file.
"""
import pathlib
from collections import defaultdict

import rdkit
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator as gen
from rdkit.Chem import rdMolDescriptors

HERE = pathlib.Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "descriptors" / "tests" / "data" / "descriptors_rdkit.tsv"


def molecules():
    for line in SOURCE.read_text().splitlines():
        if line.startswith("#") or line.startswith("name\t"):
            continue
        name, smiles = line.split("\t")[:2]
        yield name, smiles


def environments(mol):
    """Returns the items "code:radius:count" of the sparse counts of radius 3."""
    output = gen.AdditionalOutput()
    output.AllocateBitInfoMap()
    counts = gen.GetMorganGenerator(radius=3).GetSparseCountFingerprint(
        mol, additionalOutput=output
    ).GetNonzeroElements()
    by_radius = defaultdict(int)
    for code, entries in output.GetBitInfoMap().items():
        for _, radius in entries:
            by_radius[(code, radius)] += 1
    assert sum(by_radius.values()) == sum(counts.values())
    for radius in range(3):
        expected = gen.GetMorganGenerator(radius=radius).GetSparseCountFingerprint(mol)
        derived = defaultdict(int)
        for (code, r), count in by_radius.items():
            if r <= radius:
                derived[code] += count
        assert dict(derived) == expected.GetNonzeroElements(), (radius, Chem.MolToSmiles(mol))
    return " ".join(f"{code}:{radius}:{count}" for (code, radius), count in sorted(by_radius.items()))


def bits(fp):
    return ",".join(str(bit) for bit in fp.GetOnBits())


def counts(fp):
    return " ".join(f"{code}:{count}" for code, count in sorted(fp.GetNonzeroElements().items()))


def info(mol):
    output = gen.AdditionalOutput()
    output.AllocateBitInfoMap()
    gen.GetMorganGenerator(radius=2).GetFingerprint(mol, additionalOutput=output)
    return " ".join(
        f"{bit}:" + ",".join(f"{atom}/{radius}" for atom, radius in entries)
        for bit, entries in sorted(output.GetBitInfoMap().items())
    )


print(f"# RDKit {rdkit.__version__}")
with_info = 0
for name, smiles in molecules():
    mol = Chem.MolFromSmiles(smiles)
    ecfp4 = gen.GetMorganGenerator(radius=2)
    small = gen.GetMorganGenerator(radius=2, fpSize=1024)
    simulated = gen.GetMorganGenerator(radius=2, countSimulation=True)
    fcfp4 = gen.GetMorganGenerator(
        radius=2, atomInvariantsGenerator=gen.GetMorganFeatureAtomInvGen()
    )
    stereo = any(c in smiles for c in "@/\\")
    chiral = (
        counts(gen.GetMorganGenerator(radius=2, includeChirality=True).GetSparseCountFingerprint(mol))
        if stereo
        else "-"
    )
    explained = "-"
    if with_info < 20 and mol.GetNumAtoms() >= 8:
        explained = info(mol)
        with_info += 1
    print(
        name,
        smiles,
        environments(mol),
        bits(ecfp4.GetFingerprint(mol)),
        bits(small.GetFingerprint(mol)),
        bits(simulated.GetFingerprint(mol)),
        chiral,
        explained,
        ",".join(str(i) for i in rdMolDescriptors.GetFeatureInvariants(mol)),
        counts(fcfp4.GetSparseCountFingerprint(mol)),
        sep="\t",
    )
