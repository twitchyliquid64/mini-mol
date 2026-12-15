"""Writes the atom codes, the atom pair fingerprints and the topological
torsion fingerprints that RDKit calculates for each molecule, as
tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/fingerprint/tests/data/pairs_rdkit.py \
        > crates/fingerprint/tests/data/pairs_rdkit.tsv

The molecules are those of crates/descriptors/tests/data/descriptors_rdkit.tsv.
The first line is a comment with the RDKit version. Each other line is one
molecule, with these columns:

- name and SMILES;
- codes: the atom code of each atom (rdMolDescriptors.GetAtomPairAtomCode),
  separated by commas;
- pairs, pairs_folded, pairs_bits: the atom pairs of GetAtomPairGenerator
  with its defaults, as sparse counts, as counts folded to 2048 and as the
  bits with count simulation;
- torsions, torsions_folded, torsions_bits: the same for
  GetTopologicalTorsionGenerator;
- pairs_chiral, torsions_chiral: the sparse counts with chirality, or "-"
  for a molecule with no stereo in its SMILES.

Counts are "code:count" items separated by spaces. Bits are numbers
separated by commas. The test pairs_rdkit.rs compares mm-fingerprint with
this file.
"""
import pathlib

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


def bits(fp):
    return ",".join(str(bit) for bit in fp.GetOnBits())


def counts(fp):
    return " ".join(f"{code}:{count}" for code, count in sorted(fp.GetNonzeroElements().items()))


pairs = gen.GetAtomPairGenerator()
torsions = gen.GetTopologicalTorsionGenerator()
pairs_chiral = gen.GetAtomPairGenerator(includeChirality=True)
torsions_chiral = gen.GetTopologicalTorsionGenerator(includeChirality=True)

print(f"# RDKit {rdkit.__version__}")
for name, smiles in molecules():
    mol = Chem.MolFromSmiles(smiles)
    stereo = any(c in smiles for c in "@/\\")
    print(
        name,
        smiles,
        ",".join(str(rdMolDescriptors.GetAtomPairAtomCode(atom)) for atom in mol.GetAtoms()),
        counts(pairs.GetSparseCountFingerprint(mol)),
        counts(pairs.GetCountFingerprint(mol)),
        bits(pairs.GetFingerprint(mol)),
        counts(torsions.GetSparseCountFingerprint(mol)),
        counts(torsions.GetCountFingerprint(mol)),
        bits(torsions.GetFingerprint(mol)),
        counts(pairs_chiral.GetSparseCountFingerprint(mol)) if stereo else "-",
        counts(torsions_chiral.GetSparseCountFingerprint(mol)) if stereo else "-",
        sep="\t",
    )
