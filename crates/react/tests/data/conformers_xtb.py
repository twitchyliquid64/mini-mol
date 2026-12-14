"""Checks the MMFF94 energies of some dienes and beta hydrogens near the
windows of dienes_conformers.py and anti_hydrogen_conformers.py with
GFN2-xTB, as tab-separated values.

Run from the repository root:

    uv run --with rdkit --with tblite --with ase python -I \
        crates/react/tests/data/conformers_xtb.py > crates/react/tests/data/conformers_xtb.tsv

The run takes some minutes. No test reads the output. The differences in
tests/dienes_conformers.rs and tests/anti_hydrogen_conformers.rs cite it.

# Method

1. RDKit makes 60 conformers with ETKDGv3 (random seed 11) and MMFF94
   optimises them. A conformer whose stereo from 3D differs from the
   SMILES is discarded.
2. For a diene, MMFF94 optimises the 5 lowest conformers with a torsion
   constraint that keeps the angle a-b-c-d between -40 and 40 degrees. For
   a beta carbon B of the carbon C of the leaving atom X, MMFF94 optimises
   the 5 lowest conformers once for each hydrogen H of B, with a torsion
   constraint that keeps H-B-C-X between 160 and 200 degrees.
3. GFN2-xTB (tblite, through ASE, BFGS to a largest force of 0.03 eV/A)
   optimises the 3 lowest conformers of step 1 with no constraint, and the
   2 lowest structures of step 2 with the dihedral angle fixed.
4. The value is the lowest energy of the structures of step 3 that have
   the constraint, minus the lowest energy of all structures of step 3.
   The MMFF94 value is the same difference for the structures of steps 1
   and 2.

# Output

The first line is a comment with the versions. Each other line has the
name, the MMFF94 value, the GFN2-xTB value (both in kcal/mol), and the
dihedral angle of the constrained GFN2-xTB structure, in degrees.
"""

import sys

from importlib.metadata import version

import rdkit
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms as T
from ase import Atoms
from ase.constraints import FixInternals
from ase.optimize import BFGS
from tblite.ase import TBLite

EV = 23.0605
CASES = [
    # name, smiles, atoms, kind ('cis': |phi|<=40 for a diene, 'anti': |theta|>=160 for H-B-C-X; atoms for anti are (B, C, X))
    ("vitamin D3 C5=C6-C7=C8", r"C[C@H](CCCC(C)C)[C@H]1CC[C@H]2/C(=C/C=C3/C[C@@H](O)CCC3=C)CCC[C@]12C", (12, 13, 14, 15), "cis"),
    ("hexachlorobutadiene", "ClC(Cl)=C(Cl)C(Cl)=C(Cl)Cl", (1, 3, 5, 7), "cis"),
    ("2,3-di-tert-butylbutadiene", "C=C(C(C)(C)C)C(=C)C(C)(C)C", (0, 1, 6, 7), "cis"),
    ("(Z,Z)-1,3-cyclodecadiene", r"C1CCCC/C=C\C=C/C1", (5, 6, 7, 8), "cis"),
    ("(E,E)-1,3-cyclodecadiene", r"C1CCCC/C=C/C=C/C1", (5, 6, 7, 8), "cis"),
    ("(Z,Z)-1,3-cyclononadiene", r"C1CCC/C=C\C=C/C1", (4, 5, 6, 7), "cis"),
    ("butadiene", "C=CC=C", (0, 1, 2, 3), "cis"),
    ("trans-4-tert-butylcyclohexyl bromide, C2", "Br[C@H]1CC[C@H](C(C)(C)C)CC1", (2, 1, 0), "anti"),
    ("menthyl chloride, C6 (atom 8)", "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1Cl", (8, 9, 10), "anti"),
    ("cis-decalin-1-yl bromide, Br trans to H-8a, C2", r"Br[C@@H]1CCC[C@@H]2CCCC[C@H]12", (2, 1, 0), "anti"),
    ("3-beta-chloro-5-alpha-cholestane, C4 (atom 16)", r"C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3CC[C@H]4C[C@@H](Cl)CC[C@]4(C)[C@H]3CC[C@]12C", (16, 17, 18), "anti"),
]

def conformers(smiles, n=60):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    p = AllChem.ETKDGv3(); p.randomSeed = 11; p.useRandomCoords = True; p.numThreads = 0
    ids = list(AllChem.EmbedMultipleConfs(m, n, p))
    res = AllChem.MMFFOptimizeMoleculeConfs(m, numThreads=0, maxIters=10000)
    return m, {i: e for i, (_, e) in zip(ids, res)}

def key(m):
    c = Chem.Mol(m); Chem.AssignStereochemistryFrom3D(c); return Chem.MolToSmiles(Chem.RemoveHs(c))

def constrained(m, cid, dih, lo, hi, props):
    c = Chem.Mol(m, confId=cid)
    ff = AllChem.MMFFGetMoleculeForceField(c, props)
    ff.MMFFAddTorsionConstraint(*dih, False, lo, hi, 100.0); ff.Minimize(maxIts=10000)
    return c, AllChem.MMFFGetMoleculeForceField(c, props).CalcEnergy()

def xtb(mol, fix=None):
    conf = mol.GetConformer()
    atoms = Atoms([a.GetSymbol() for a in mol.GetAtoms()], positions=conf.GetPositions())
    if fix is not None:
        atoms.set_constraint(FixInternals(dihedrals_deg=[[atoms.get_dihedral(*fix), list(fix)]]))
    atoms.calc = TBLite(method="GFN2-xTB", verbosity=0)
    BFGS(atoms, logfile=None).run(fmax=0.03, steps=1000)
    return atoms.get_potential_energy() * EV, (atoms.get_dihedral(*fix) if fix else None)

print(f"# RDKit {rdkit.__version__}, tblite {version('tblite')}")
for name, smi, at, kind in CASES:
    m, en = conformers(smi)
    ref = Chem.MolToSmiles(Chem.MolFromSmiles(smi))
    en = {c: e for c, e in en.items() if key(Chem.Mol(m, confId=c)) == ref}
    props = AllChem.MMFFGetMoleculeProperties(m)
    order = sorted(en, key=en.get)
    if kind == "cis":
        dih = at
        lo, hi = -40.0, 40.0
    else:
        b, c, x = at
        hs = [n.GetIdx() for n in m.GetAtomWithIdx(b).GetNeighbors() if n.GetAtomicNum() == 1]
        lo, hi = 160.0, 200.0
    best = []
    for cid in order[:5]:
        dihs = [at] if kind == "cis" else [(h, b, c, x) for h in hs]
        for d in dihs:
            mc, e = constrained(m, cid, d, lo, hi, props)
            if key(mc) == ref:
                ang = T.GetDihedralDeg(mc.GetConformer(), *d)
                ok = abs(ang) <= 40.5 if kind == "cis" else abs(ang) >= 159.5
                if ok:
                    best.append((e, mc, d))
    best.sort(key=lambda t: t[0])
    e_min = min(en.values())
    # xTB: lowest of the 3 lowest free MMFF conformers, and of the 2 lowest constrained structures
    free = min(xtb(Chem.Mol(m, confId=cid))[0] for cid in order[:3])
    cons = []
    for e, mc, d in best[:2]:
        ex, ang = xtb(mc, fix=d)
        cons.append((ex, ang))
    ex, ang = min(cons)
    lowest = min(free, ex)
    print(f"{name}\t{best[0][0] - e_min:.1f}\t{ex - lowest:.1f}\t{ang:.0f}", flush=True)
