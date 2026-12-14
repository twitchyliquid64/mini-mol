"""Writes the s-cis class of each conjugated diene, measured on 3D
conformers from RDKit, as tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/react/tests/data/dienes_conformers.py \
        > crates/react/tests/data/dienes_conformers.tsv

The run takes some minutes.

# Method

1. The SMILES is read with its explicit hydrogen atoms, so that the
   positions are those of mini-mol. Each double bond in a ring of 8 or more
   atoms that has no stated geometry is made cis. Each other stereocentre or
   double bond with no stated stereo gets the first stereoisomer of
   EnumerateStereoisomers (onlyUnassigned, tryEmbedding). Field 5 gives the SMILES of the
   stereoisomer that was used.
2. RDKit adds the hydrogens and makes CONFORMERS conformers with ETKDGv3
   (random seed SEED, random start coordinates, so that each conformer has
   its own start). ETKDG makes a conjugated diene exactly planar, and a
   planar diene is a stationary point of MMFF94 by symmetry. The method
   therefore moves each coordinate by a random amount of at most NOISE
   angstrom. MMFF94 then optimises each conformer (at most 10000 steps).
3. For each diene, the dihedral angle phi is the angle a-b-c-d of the four
   carbons. phi = 0 is planar s-cis and phi = 180 is planar s-trans.
4. The method also optimises the CONSTRAINED lowest conformers with an
   MMFF94 torsion constraint that keeps phi between -S_CIS and +S_CIS
   (force constant FORCE kcal/mol/rad2 outside that range). The energy of
   the result is calculated again without the constraint.
5. ETKDG puts the single bond of an open-chain diene at 0 or 180 degrees
   only. For a single bond that is not in a ring, the method therefore also
   turns the bond of the lowest conformer to each angle of SCAN, and
   MMFF94 optimises the result with no constraint. These structures count
   as conformers of step 2 for this diene.
6. A strong constraint can turn a C=C from Z to E or invert a
   stereocentre. RDKit therefore assigns the stereo of each structure from
   its 3D coordinates. Each structure with stereo other than that of the
   stereoisomer of step 1 is discarded. The script writes the number of
   discarded conformers of step 2 to the standard error.
7. The reference energy is the lowest energy of all structures of steps 2
   to 5. dE_cis is the lowest energy of a structure with |phi| <= S_CIS,
   from step 2, 4 or 5, minus the reference energy. dE_trans is the lowest
   energy of a conformer of step 2 or 5 with |phi| >= S_TRANS, minus the
   reference energy. It is "inf" if no conformer has |phi| >= S_TRANS.

# Thresholds

- S_CIS = 40 degrees. A diene with |phi| <= 40 is s-cis. Cyclohexa-1,3-diene
  has phi near 10 degrees in MMFF94.
- S_TRANS = 90 degrees. A diene with |phi| >= 90 is on the s-trans side. A
  diene with phi between 40 and 90 degrees is twisted: a ring of 8 or 9
  atoms and 1,2-dimethylenecyclohexane hold their dienes near 50 degrees.
- WINDOW = 5 kcal/mol. A structure is reachable if its energy is at most
  WINDOW above the lowest structure. No diene of the molecules has a value
  of dE_cis or dE_trans between 4.7 and 5.5, so each window from 4.7 to 5.4
  gives the same classes.

The class is:

- L (locked): dE_cis <= WINDOW and dE_trans > WINDOW. No conformer in the
  window is on the s-trans side.
- I (impossible): dE_cis > WINDOW. No structure in the window is s-cis.
- R (reachable): dE_cis <= WINDOW and dE_trans <= WINDOW. Both forms are
  in the window.

# Output

The first line is a comment with the RDKit version. Each other line is one
molecule with at least one diene, with five fields. Atoms are given by
their position in the SMILES, from 0.

1. The name.
2. The SMILES.
3. The dienes. An item is "a-b-c-d:code", where b-c is the single bond,
   b < c, and the code is L, I or R. The dienes are those of
   alkenes_rdkit.py: two C=C bonds that are not aromatic, joined by a
   single bond between carbons.
4. The numbers. An item is "a-b-c-d:phi:dE_cis:dE_trans:range". phi is the
   angle in the lowest conformer of step 2, the energies are in kcal/mol,
   and range is the smallest and the largest |phi| of the conformers of
   step 2 in the window.
5. The SMILES of the stereoisomer that was used, without hydrogens.

A molecule that MMFF94 cannot type, or that ETKDG cannot embed, is left
out. The script writes its name to the standard error.

The test dienes_conformers.rs compares mm_react::dienes with field 3.

# Molecules

The dienes of alkenes_rdkit.py (its own cases and those of
crates/descriptors/tests/data/descriptors_rdkit.py), then the cases below:
open-chain dienes with and without steric hindrance, dienes in one ring
from 5 to 16 atoms, dienes that a ring holds s-trans, steroids, terpenes,
and the dienes of the Diels-Alder reaction in textbooks.
"""
import ast
import math
import pathlib
import random
import sys
import warnings

import rdkit
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdMolTransforms

# RDKit 2026.09 marks this module as deprecated, but its replacement does not
# have EnumerateStereoisomers.
with warnings.catch_warnings():
    warnings.simplefilter("ignore", DeprecationWarning)
    from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions

DATA = pathlib.Path(__file__).parent
DESCRIPTORS = DATA.parents[2] / "descriptors/tests/data/descriptors_rdkit.py"

CONFORMERS = 200
SEED = 0xD1E
CONSTRAINED = 10
S_CIS = 40.0
S_TRANS = 90.0
NOISE = 0.05
FORCE = 100.0
SCAN = (-135.0, -90.0, -45.0, 0.0, 45.0, 90.0, 135.0)
WINDOW = 5.0

CASES = {
    # Open chains.
    "(Z)-1,3-pentadiene": r"C/C=C\C=C",
    "(E,E)-2,4-hexadiene": r"C/C=C/C=C/C",
    "(E,Z)-2,4-hexadiene": r"C/C=C/C=C\C",
    "(Z,Z)-2,4-hexadiene": r"C/C=C\C=C/C",
    "4-methyl-1,3-pentadiene": "CC(C)=CC=C",
    "2,4-dimethyl-1,3-pentadiene": "CC(C)=CC(C)=C",
    "2,5-dimethyl-2,4-hexadiene": "CC(C)=CC=C(C)C",
    "(E)-2-methyl-1,3-pentadiene": r"C/C=C/C(C)=C",
    "(Z)-3-methyl-1,3-pentadiene": r"C/C=C(/C)C=C",
    "(E,E)-3,4-dimethyl-2,4-hexadiene": r"C/C=C(\C)/C(C)=C/C",
    "2-tert-butyl-1,3-butadiene": "CC(C)(C)C(=C)C=C",
    "2,3-di-tert-butyl-1,3-butadiene": "C=C(C(C)(C)C)C(=C)C(C)(C)C",
    "2,3-diphenyl-1,3-butadiene": "C=C(c1ccccc1)C(=C)c1ccccc1",
    "(E)-1-phenyl-1,3-butadiene": r"C=C/C=C/c1ccccc1",
    "(E,E)-1,4-diphenyl-1,3-butadiene": r"c1ccc(cc1)/C=C/C=C/c1ccccc1",
    "1,1-diphenyl-1,3-butadiene": "C=CC=C(c1ccccc1)c1ccccc1",
    "(E)-1-methoxy-1,3-butadiene": r"CO/C=C/C=C",
    "(E)-1-acetoxy-1,3-butadiene": r"CC(=O)O/C=C/C=C",
    "(E)-1-(trimethylsilyloxy)-1,3-butadiene": r"C[Si](C)(C)O/C=C/C=C",
    "2-(trimethylsilyloxy)-1,3-butadiene": "C=CC(=C)O[Si](C)(C)C",
    "(E)-Danishefsky diene": r"CO/C=C/C(=C)O[Si](C)(C)C",
    "(E)-Rawal diene": r"CN(C)/C=C/C(=C)O[Si](C)(C)C(C)(C)C",
    "chloroprene": "C=CC(Cl)=C",
    "hexachlorobutadiene": "ClC(Cl)=C(Cl)C(Cl)=C(Cl)Cl",
    "methyl (E,E)-sorbate": r"C/C=C/C=C/C(=O)OC",
    "methyl (E)-penta-2,4-dienoate": r"C=C/C=C/C(=O)OC",
    "(E)-1,3,5-hexatriene": r"C=C/C=C/C=C",
    "(Z)-1,3,5-hexatriene": r"C=C/C=C\C=C",
    "alloocimene": r"C/C=C(\C)/C=C/C=C(C)C",
    "(Z)-beta-ocimene": r"CC(C)=CC/C=C(/C)C=C",
    "1-vinylcyclopentene": "C=CC1=CCCC1",
    "1-vinylcyclooctene": r"C=CC1=C\CCCCCC/1",
    "1,1'-bi(cyclopentenyl)": "C1CC=C(C1)C1=CCCC1",
    "2-methyl-1-vinylcyclohexene": "C=CC1=C(C)CCCC1",
    "1-isopropenylcyclohexene": "CC(=C)C1=CCCCC1",
    "beta-ionone": r"CC1=C(/C=C/C(C)=O)C(C)(C)CCC1",
    "previtamin D3": r"C[C@H](CCCC(C)C)[C@H]1CC[C@H]2C(=CC[C@]12C)/C=C\C1=C(C)CC[C@H](O)C1",
    "tachysterol3": r"C[C@H](CCCC(C)C)[C@H]1CC[C@H]2C(=CC[C@]12C)/C=C/C1=C(C)CC[C@H](O)C1",
    # In one ring.
    "1-methylcyclopentadiene": "CC1=CC=CC1",
    "5-methylcyclopentadiene": "CC1C=CC=C1",
    "5,5-dimethylcyclopentadiene": "CC1(C)C=CC=C1",
    "pentamethylcyclopentadiene": "CC1C(C)=C(C)C(C)=C1C",
    "hexachlorocyclopentadiene": "ClC1=C(Cl)C(Cl)(Cl)C(Cl)=C1Cl",
    "spiro[2.4]hepta-4,6-diene": "C1CC12C=CC=C2",
    "spiro[4.4]nona-1,3-diene": "C1=CC2(C=C1)CCCC2",
    "tetraphenylcyclopentadienone": "O=C1C(c2ccccc2)=C(c2ccccc2)C(c2ccccc2)=C1c1ccccc1",
    "1-methoxy-1,3-cyclohexadiene": "COC1=CC=CCC1",
    "5,5-dimethyl-1,3-cyclohexadiene": "CC1(C)CC=CC=C1",
    "methyl cyclohexa-1,3-dienecarboxylate": "COC(=O)C1=CC=CCC1",
    "2H-pyran": "C1OC=CC=C1",
    "methyl 1,2-dihydropyridine-1-carboxylate": "COC(=O)N1CC=CC=C1",
    "1,3,5-cycloheptatriene, 7-methyl": "CC1C=CC=CC=C1",
    "(Z,Z)-1,3-cyclooctadiene": r"C1CC/C=C\C=C/C1",
    "(Z,Z,Z)-1,3,5-cyclooctatriene": r"C1C/C=C\C=C/C=C\1",
    "(Z,Z)-1,3-cyclononadiene": r"C1CCC/C=C\C=C/C1",
    "(Z,Z)-1,3-cyclodecadiene": r"C1CCCC/C=C\C=C/C1",
    "(E,Z)-1,3-cyclodecadiene": r"C1CCCC/C=C/C=C\C1",
    "(E,E)-1,3-cyclodecadiene": r"C1CCCC/C=C/C=C/C1",
    "(Z,Z)-1,3-cyclododecadiene": r"C1CCCCCC/C=C\C=C/C1",
    "(E,E)-1,3-cyclododecadiene": r"C1CCCCCC/C=C/C=C/C1",
    "(E,Z)-1,3-cyclododecadiene": r"C1CCCCCC/C=C/C=C\C1",
    "1,2-dimethylenecyclobutane": "C=C1CCC1=C",
    "1,2-dimethylenecyclopentane": "C=C1CCCC1=C",
    "1,2-dimethylenecycloheptane": "C=C1CCCCCC1=C",
    "1,2-dimethylenecyclooctane": "C=C1CCCCCCC1=C",
    "1,2-dimethylenecyclodecane": "C=C1CCCCCCCCC1=C",
    "1,2-dimethylenecyclododecane": "C=C1CCCCCCCCCCC1=C",
    "(Z,Z)-1,3-cyclotetradecadiene": r"C1CCCCCCCC/C=C\C=C/C1",
    "(E,E)-1,3-cyclotetradecadiene": r"C1CCCCCCCC/C=C/C=C/C1",
    "(E,E)-1,3-cyclohexadecadiene": r"C1CCCCCCCCCC/C=C/C=C/C1",
    "2,3-dimethylenenorbornane": "C=C1C2CCC(C2)C1=C",
    "2,3-dimethylenebicyclo[2.2.2]octane": "C=C1C2CCC(CC2)C1=C",
    "4,5-dimethylenecyclohexene": "C=C1CC=CCC1=C",
    # Held s-trans by a ring.
    "3-methylenecyclobutene": "C=C1CC=C1",
    "3-methylenecyclopentene": "C=C1CCC=C1",
    "3-methylenecycloheptene": "C=C1CCCCC=C1",
    "(Z)-3-methylenecyclooctene": r"C=C1CCCCC/C=C\1",
    "(Z)-3-methylenecyclodecene": r"C=C1CCCCCCC/C=C\1",
    "(Z)-3-methylenecyclododecene": r"C=C1CCCCCCCCC/C=C\1",
    "(Z)-3-methylenecyclotetradecene": r"C=C1CCCCCCCCCCC/C=C\1",
    "3-isopropylidenecyclohexene": "CC(C)=C1CCCC=C1",
    "1,2,3,4,6,7-hexahydronaphthalene": "C1CC=C2CCCC=C2C1",
    "2,3,4,4a,5,6-hexahydronaphthalene": "C1CC2CCC=CC2=CC1",
    "3,4,4a,5,6,7-hexahydronaphthalene": "C1CC2CCCC=C2C=C1",
    "3,4,5,6-tetrahydro-2H-naphthalene, 1(8a),4a(5)": "C1CCC2=CCCCC2=C1",
    "2-methylene-bicyclo[2.2.2]oct-5-ene": "C=C1CC2CCC1C=C2",
    # Steroids.
    "7-dehydrocholesterol": r"C[C@H](CCCC(C)C)[C@H]1CC[C@H]2C3=CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
    "cholesta-2,4-diene": r"C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3CCC4=CC=CC[C@]4(C)[C@H]3CC[C@]12C",
    "cholesta-3,5-diene, stereo": r"C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3CC=C4C=CCC[C@]4(C)[C@H]3CC[C@]12C",
    "cholesta-4,6-diene": r"C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3C=CC4=CCCC[C@]4(C)[C@H]3CC[C@]12C",
    "cholesta-4,6-dien-3-one": r"C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3C=CC4=CC(=O)CC[C@]4(C)[C@H]3CC[C@]12C",
    "cholesta-5,7-dien-3-one": r"C[C@H](CCCC(C)C)[C@H]1CC[C@H]2C3=CC=C4CC(=O)CC[C@]4(C)[C@H]3CC[C@]12C",
    "cholesta-8,14-diene": r"C[C@H](CCCC(C)C)[C@H]1CC=C2C3CC[C@H]4CCCC[C@]4(C)C=3CC[C@]12C",
    # Terpenes and other natural products.
    "levopimaric acid, corrected": r"CC(C)C1=CC[C@@H]2C(=C1)CC[C@H]1[C@](C)(CCC[C@@]21C)C(=O)O",
    "palustric acid": r"CC(C)C1=CC2=C(CC1)[C@@]1(C)CCC[C@@](C)([C@@H]1CC2)C(=O)O",
    "neoabietic acid": r"CC(C)=C1CC[C@H]2C(=C1)CC[C@H]1[C@](C)(CCC[C@@]21C)C(=O)O",
    "alpha-phellandrene, (R)": "CC(C)[C@H]1CC=C(C)C=C1",
    "alpha-terpinene, again with a methyl group": "CC1=CC=C(C(C)C)CC1",
    "safranal": "CC1=C(C=O)C(C)(C)CC=C1",
    "thebaine": r"CN1CC[C@]23[C@@H]4C(=CC=C2[C@H]1CC1=C3C(=C(C=C1)OC)O4)OC",
    "zingiberene": r"CC(C)=CCC[C@H](C)[C@@H]1CC=C(C)C=C1",
    "1,3-cyclohexadiene-1-methanol": "OCC1=CC=CCC1",
}

SINGLE = Chem.BondType.SINGLE
DOUBLE = Chem.BondType.DOUBLE


def module_table(path, name):
    """Returns the dict literal assigned to name in the script at path,
    without running that script."""
    tree = ast.parse(path.read_text())
    for node in tree.body:
        if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", None) == name:
            return ast.literal_eval(node.value)
    raise ValueError(f"no {name} table in {path}")


def read(smiles):
    params = Chem.SmilesParserParams()
    params.removeHs = False
    mol = Chem.MolFromSmiles(smiles, params)
    Chem.SetBondStereoFromDirections(mol)
    return mol


def is_alkene(bond):
    return (
        bond.GetBondType() == DOUBLE
        and bond.GetBeginAtom().GetAtomicNum() == 6
        and bond.GetEndAtom().GetAtomicNum() == 6
    )


def dienes(mol):
    """Returns the dienes as tuples (a, b, c, d) with b < c."""
    found = []
    for single in mol.GetBonds():
        b, c = single.GetBeginAtom(), single.GetEndAtom()
        if single.GetBondType() != SINGLE or b.GetAtomicNum() != 6 or c.GetAtomicNum() != 6:
            continue
        if b.GetIdx() > c.GetIdx():
            b, c = c, b
        for first in b.GetBonds():
            if not is_alkene(first):
                continue
            for second in c.GetBonds():
                if is_alkene(second):
                    a, d = first.GetOtherAtom(b), second.GetOtherAtom(c)
                    found.append((a.GetIdx(), b.GetIdx(), c.GetIdx(), d.GetIdx()))
    return found


def make_ring_double_bonds_cis(mol):
    """Makes each double bond in a ring with no stated geometry cis about
    its ring neighbours."""
    info = mol.GetRingInfo()
    for bond in mol.GetBonds():
        if bond.GetBondType() != DOUBLE or not bond.IsInRing():
            continue
        if bond.GetStereo() not in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
            continue
        ring = min((r for r in info.BondRings() if bond.GetIdx() in r), key=len)
        # RDKit gives no stereo to a double bond in a ring of fewer than 8
        # atoms, and ETKDG makes it cis.
        if len(ring) < 8:
            continue
        ring_atoms = {mol.GetBondWithIdx(i).GetBeginAtomIdx() for i in ring} | {
            mol.GetBondWithIdx(i).GetEndAtomIdx() for i in ring
        }
        ends = []
        for atom, other in ((bond.GetBeginAtom(), bond.GetEndAtom()), (bond.GetEndAtom(), bond.GetBeginAtom())):
            ends.append(
                next(
                    n.GetIdx()
                    for n in atom.GetNeighbors()
                    if n.GetIdx() != other.GetIdx() and n.GetIdx() in ring_atoms
                )
            )
        bond.SetStereoAtoms(*ends)
        bond.SetStereo(Chem.BondStereo.STEREOCIS)


def stereoisomer(mol):
    """Returns mol with each unassigned stereo element assigned."""
    make_ring_double_bonds_cis(mol)
    options = StereoEnumerationOptions(onlyUnassigned=True, unique=True, tryEmbedding=True)
    return next(iter(EnumerateStereoisomers(mol, options=options)))


def conformers(mol):
    """Returns the molecule with hydrogens and its MMFF94 conformers, and
    the energy of each conformer, or None."""
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    params.useRandomCoords = True
    params.numThreads = 0
    ids = list(AllChem.EmbedMultipleConfs(mol, CONFORMERS, params))
    if not ids or not AllChem.MMFFHasAllMoleculeParams(mol):
        return None
    shake(mol)
    results = AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=0, maxIters=10000)
    return mol, {cid: energy for cid, (_, energy) in zip(ids, results)}


def shake(mol):
    """Moves each coordinate of each conformer by a random amount of at
    most NOISE angstrom."""
    rng = random.Random(SEED)
    for conformer in mol.GetConformers():
        for i in range(mol.GetNumAtoms()):
            p = conformer.GetAtomPosition(i)
            conformer.SetAtomPosition(i, [v + rng.uniform(-NOISE, NOISE) for v in (p.x, p.y, p.z)])


def dihedral(mol, cid, atoms):
    return rdMolTransforms.GetDihedralDeg(mol.GetConformer(cid), *atoms)


def stereo_key(mol):
    """Returns the SMILES of the first conformer of mol, with the stereo
    that its 3D coordinates give."""
    copy = Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(copy)
    return Chem.MolToSmiles(Chem.RemoveHs(copy))


def constrained_cis(mol, cid, atoms, props):
    """Returns the MMFF94 energy of conformer cid after an optimisation
    that keeps |phi| <= S_CIS, the angle phi, and the stereo key."""
    copy = Chem.Mol(mol, confId=cid)
    ff = AllChem.MMFFGetMoleculeForceField(copy, props)
    ff.MMFFAddTorsionConstraint(*atoms, False, -S_CIS, S_CIS, FORCE)
    ff.Minimize(maxIts=10000)
    energy = AllChem.MMFFGetMoleculeForceField(copy, props).CalcEnergy()
    return energy, rdMolTransforms.GetDihedralDeg(copy.GetConformer(), *atoms), stereo_key(copy)


def scanned(mol, cid, atoms, props):
    """Returns the energy, the angle phi and the stereo key of each
    structure of the scan of the single bond from conformer cid."""
    found = []
    for angle in SCAN:
        copy = Chem.Mol(mol, confId=cid)
        rdMolTransforms.SetDihedralDeg(copy.GetConformer(), *atoms, angle)
        ff = AllChem.MMFFGetMoleculeForceField(copy, props)
        ff.Minimize(maxIts=10000)
        found.append((ff.CalcEnergy(), rdMolTransforms.GetDihedralDeg(copy.GetConformer(), *atoms), stereo_key(copy)))
    return found


def classify(mol, energies, keys, reference, atoms, props):
    energies = {cid: energy for cid, energy in energies.items() if keys[cid] == reference}
    angles = {cid: dihedral(mol, cid, atoms) for cid in energies}
    best = min(energies, key=energies.get)
    free = [(energies[cid], angles[cid]) for cid in energies]
    if not mol.GetBondBetweenAtoms(atoms[1], atoms[2]).IsInRing():
        free += [(e, a) for e, a, key in scanned(mol, best, atoms, props) if key == reference]
    cis = [energy for energy, angle in free if abs(angle) <= S_CIS]
    trans = [energy for energy, angle in free if abs(angle) >= S_TRANS]
    constrained = [
        (energy, angle)
        for energy, angle, key in (
            constrained_cis(mol, cid, atoms, props) for cid in sorted(energies, key=energies.get)[:CONSTRAINED]
        )
        if key == reference
    ]
    cis += [energy for energy, angle in constrained if abs(angle) <= S_CIS + 0.5]
    lowest = min(energy for energy, _ in free + constrained)
    d_cis = min(cis) - lowest if cis else math.inf
    d_trans = min(trans) - lowest if trans else math.inf
    if d_cis > WINDOW:
        code = "I"
    elif d_trans > WINDOW:
        code = "L"
    else:
        code = "R"
    window = [abs(angles[cid]) for cid in energies if energies[cid] - lowest <= WINDOW] or [abs(angles[best])]
    numbers = f"{angles[best]:.0f}:{d_cis:.1f}:{d_trans:.1f}:{min(window):.0f}-{max(window):.0f}"
    return code, numbers


def main():
    print(f"# RDKit {rdkit.__version__}")
    molecules = module_table(DESCRIPTORS, "MOLECULES")
    molecules.update(module_table(DATA / "alkenes_rdkit.py", "CASES"))
    molecules.update(CASES)
    for name, smiles in molecules.items():
        mol = read(smiles)
        found = dienes(mol)
        if not found:
            continue
        mol = stereoisomer(mol)
        made = conformers(mol)
        if made is None:
            print(f"left out: {name}", file=sys.stderr)
            continue
        with_h, energies = made
        props = AllChem.MMFFGetMoleculeProperties(with_h)
        keys = {cid: stereo_key(Chem.Mol(with_h, confId=cid)) for cid in energies}
        reference = Chem.MolToSmiles(mol)
        kept = sum(key == reference for key in keys.values())
        if kept < len(keys):
            print(f"{name}: {len(keys) - kept} of {len(keys)} conformers have other stereo", file=sys.stderr)
        if kept == 0:
            print(f"left out: {name}", file=sys.stderr)
            continue
        codes, numbers = [], []
        for atoms in found:
            code, detail = classify(with_h, energies, keys, reference, atoms, props)
            label = "-".join(map(str, atoms))
            codes.append(f"{label}:{code}")
            numbers.append(f"{label}:{detail}")
        used = Chem.MolToSmiles(Chem.RemoveHs(mol))
        print("\t".join([name, smiles, " ".join(sorted(codes)), " ".join(sorted(numbers)), used]))
        sys.stdout.flush()


main()
