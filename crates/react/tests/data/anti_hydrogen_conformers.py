"""Writes, for each beta carbon of a halide or a sulfonate, whether a
hydrogen of that carbon can be anti-periplanar to the leaving group,
measured on 3D conformers from RDKit, as tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/react/tests/data/anti_hydrogen_conformers.py \
        > crates/react/tests/data/anti_hydrogen_conformers.tsv

The run takes some minutes.

# Method

1. The SMILES is read with its explicit hydrogen atoms, so that the
   positions are those of mini-mol. Every molecule has its stereo stated.
2. RDKit adds the hydrogens as atoms and makes CONFORMERS conformers with
   ETKDGv3 (random seed SEED, random start coordinates). MMFF94 optimises
   each conformer (at most 10000 steps).
3. The leaving groups are a halogen with one bond, and the oxygen of a
   sulfonate (an oxygen bonded to a sulfur with two or more oxo groups),
   on a carbon with single bonds only. A beta carbon is a carbon next to
   that carbon, with single bonds only and at least one hydrogen.
4. For each hydrogen H of a beta carbon B, on the carbon C of the leaving
   atom X, the angle theta is the dihedral angle H-B-C-X. The hydrogen is
   anti-periplanar if |theta| >= ANTI.
5. The method also optimises the CONSTRAINED lowest conformers with an
   MMFF94 torsion constraint that keeps theta between ANTI and 360 - ANTI
   (force constant FORCE kcal/mol/rad2 outside that range). The energy of
   the result is calculated again without the constraint. This finds an
   anti-periplanar structure that is not a minimum, for example a ring in
   a twist form.
6. A constraint can invert a stereocentre. RDKit therefore assigns the
   stereo of each structure from its 3D coordinates. Each structure with
   stereo other than that of the SMILES is discarded. The script writes
   the number of discarded conformers of step 2 to the standard error.
7. dE_anti of a hydrogen is the lowest energy of an anti-periplanar
   structure, from step 2 or step 5, minus the lowest energy of all
   structures of steps 2 and 5. dE_anti of a beta carbon is the lowest dE_anti of its
   hydrogens.

# Thresholds

- ANTI = 160 degrees: within 20 degrees of 180.
- WINDOW = 4 kcal/mol. The beta carbon is P (present) if dE_anti <= WINDOW,
  and A (absent) otherwise. At 298 K, a conformer 4 kcal/mol above the
  lowest has a population near 0.1 percent. No beta carbon of the
  molecules has a value between 3.6 and 4.2, so each window from 3.6 to 4.1
  gives the same classes. The fourth field gives dE_anti, so that the class for another
  window can be read from the file.

# Output

The first line is a comment with the RDKit version. Each other line is one
molecule, with four fields. Atoms are given by their position in the
SMILES, from 0.

1. The name.
2. The SMILES.
3. The beta carbons. An item is "c-x-b:code": c is the carbon of the
   leaving group, x is the leaving atom, b is the beta carbon, and the code
   is P or A.
4. The numbers. An item is "c-x-b:dE_anti:theta", with dE_anti in kcal/mol
   ("inf" if no structure is anti-periplanar) and theta the largest |theta|
   of the hydrogens of b in the lowest conformer.

The test anti_hydrogen_conformers.rs compares the anti_hydrogen of the
beta carbons of mm_react::leaving_groups with field 3.

# Molecules

Halides and sulfonates on cyclohexane, cyclopentane, cyclobutane, rings of
7 to 12 atoms, norbornane, decalin and 5-alpha-cholestane, and acyclic
halides, each with its stereo stated. The names of the cis and trans
isomers, of the exo and endo isomers, and of the ring fusions were checked
on a 3D structure from RDKit. For a decalin, the name also says whether
the bromine is cis or trans to the hydrogen on the ring fusion carbon 8a.
"""
import math
import sys

import rdkit
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdMolTransforms

CONFORMERS = 300
SEED = 0xA471
CONSTRAINED = 10
FORCE = 100.0
ANTI = 160.0
WINDOW = 4.0

# 5-alpha-cholestane with the ring A written last: the atom before the
# placeholder is C4 and the atom after it is C2.
CHOLESTANE = r"C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3CC[C@H]4C{C3}CC[C@]4(C)[C@H]3CC[C@]12C"


def cholestane(c3):
    return CHOLESTANE.replace("{C3}", c3)


CASES = {
    # Cyclohexane.
    "bromocyclohexane": "BrC1CCCCC1",
    "cyclohexyl tosylate": "Cc1ccc(cc1)S(=O)(=O)OC1CCCCC1",
    "cyclohexyl mesylate": "CS(=O)(=O)OC1CCCCC1",
    "1-bromo-1-methylcyclohexane": "CC1(Br)CCCCC1",
    "cis-4-tert-butylcyclohexyl bromide": "Br[C@H]1CC[C@@H](C(C)(C)C)CC1",
    "trans-4-tert-butylcyclohexyl bromide": "Br[C@H]1CC[C@H](C(C)(C)C)CC1",
    "cis-4-tert-butylcyclohexyl tosylate": "Cc1ccc(cc1)S(=O)(=O)O[C@H]1CC[C@@H](C(C)(C)C)CC1",
    "trans-4-tert-butylcyclohexyl tosylate": "Cc1ccc(cc1)S(=O)(=O)O[C@H]1CC[C@H](C(C)(C)C)CC1",
    "menthyl chloride": "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1Cl",
    "neomenthyl chloride": "CC(C)[C@@H]1CC[C@@H](C)C[C@@H]1Cl",
    "menthyl tosylate": "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1OS(=O)(=O)c1ccc(C)cc1",
    "neomenthyl tosylate": "CC(C)[C@@H]1CC[C@@H](C)C[C@@H]1OS(=O)(=O)c1ccc(C)cc1",
    "trans-2-methylcyclohexyl bromide": "C[C@@H]1CCCC[C@H]1Br",
    "cis-2-methylcyclohexyl bromide": "C[C@@H]1CCCC[C@@H]1Br",
    "trans-2-methylcyclohexyl tosylate": "C[C@@H]1CCCC[C@H]1OS(=O)(=O)c1ccc(C)cc1",
    "cis-2-methylcyclohexyl tosylate": "C[C@@H]1CCCC[C@@H]1OS(=O)(=O)c1ccc(C)cc1",
    "trans-2-phenylcyclohexyl bromide": "c1ccc(cc1)[C@@H]1CCCC[C@H]1Br",
    "cis-2-phenylcyclohexyl bromide": "c1ccc(cc1)[C@@H]1CCCC[C@@H]1Br",
    "trans-1,2-dibromocyclohexane": "Br[C@@H]1CCCC[C@H]1Br",
    "cis-1,2-dibromocyclohexane": "Br[C@@H]1CCCC[C@@H]1Br",
    "cis-3-methylcyclohexyl bromide": "C[C@@H]1CCC[C@H](Br)C1",
    "trans-3-methylcyclohexyl bromide": "C[C@@H]1CCC[C@@H](Br)C1",
    "cis-2-tert-butylcyclohexyl bromide": "CC(C)(C)[C@@H]1CCCC[C@@H]1Br",
    "trans-2-tert-butylcyclohexyl bromide": "CC(C)(C)[C@@H]1CCCC[C@H]1Br",
    "beta-hexachlorocyclohexane": "Cl[C@H]1[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H]1Cl",
    "lindane": "Cl[C@H]1[C@H](Cl)[C@@H](Cl)[C@@H](Cl)[C@H](Cl)[C@H]1Cl",
    "trans-2-bromo-5-tert-butyl-1,1-dimethylcyclohexane": "CC1(C)C[C@@H](C(C)(C)C)CC[C@@H]1Br",
    # Cyclopentane and cyclobutane.
    "bromocyclopentane": "BrC1CCCC1",
    "cyclopentyl tosylate": "Cc1ccc(cc1)S(=O)(=O)OC1CCCC1",
    "trans-2-methylcyclopentyl bromide": "C[C@@H]1CCC[C@H]1Br",
    "cis-2-methylcyclopentyl bromide": "C[C@@H]1CCC[C@@H]1Br",
    "trans-2-methylcyclopentyl tosylate": "C[C@@H]1CCC[C@H]1OS(=O)(=O)c1ccc(C)cc1",
    "cis-2-methylcyclopentyl tosylate": "C[C@@H]1CCC[C@@H]1OS(=O)(=O)c1ccc(C)cc1",
    "trans-1,2-dibromocyclopentane": "Br[C@@H]1CCC[C@H]1Br",
    "cis-1,2-dibromocyclopentane": "Br[C@@H]1CCC[C@@H]1Br",
    "trans-2-phenylcyclopentyl tosylate": "c1ccc(cc1)[C@@H]1CCC[C@H]1OS(=O)(=O)c1ccc(C)cc1",
    "bromocyclobutane": "BrC1CCC1",
    "trans-2-methylcyclobutyl bromide": "C[C@@H]1CC[C@H]1Br",
    "cis-2-methylcyclobutyl bromide": "C[C@@H]1CC[C@@H]1Br",
    # Rings of 7 to 12 atoms.
    "bromocycloheptane": "BrC1CCCCCC1",
    "trans-2-methylcycloheptyl bromide": "C[C@@H]1CCCCC[C@H]1Br",
    "cis-2-methylcycloheptyl bromide": "C[C@@H]1CCCCC[C@@H]1Br",
    "bromocyclooctane": "BrC1CCCCCCC1",
    "trans-2-methylcyclooctyl bromide": "C[C@@H]1CCCCCC[C@H]1Br",
    "cis-2-methylcyclooctyl bromide": "C[C@@H]1CCCCCC[C@@H]1Br",
    "cis-1,2-dibromocyclooctane": "Br[C@@H]1CCCCCC[C@@H]1Br",
    "trans-2-methylcyclononyl bromide": "C[C@@H]1CCCCCCC[C@H]1Br",
    "cis-2-methylcyclononyl bromide": "C[C@@H]1CCCCCCC[C@@H]1Br",
    "cyclodecyl tosylate": "Cc1ccc(cc1)S(=O)(=O)OC1CCCCCCCCC1",
    "trans-2-methylcyclodecyl bromide": "C[C@@H]1CCCCCCCC[C@H]1Br",
    "cis-2-methylcyclodecyl bromide": "C[C@@H]1CCCCCCCC[C@@H]1Br",
    "cis-1,2-dibromocyclodecane": "Br[C@@H]1CCCCCCCC[C@@H]1Br",
    "trans-2-methylcyclododecyl bromide": "C[C@@H]1CCCCCCCCCC[C@H]1Br",
    "cis-2-methylcyclododecyl bromide": "C[C@@H]1CCCCCCCCCC[C@@H]1Br",
    # Norbornane.
    "endo-2-norbornyl bromide": "Br[C@@H]1C[C@@H]2CC[C@H]1C2",
    "exo-2-norbornyl bromide": "Br[C@H]1C[C@@H]2CC[C@H]1C2",
    "endo-2-norbornyl tosylate": "Cc1ccc(cc1)S(=O)(=O)O[C@@H]1C[C@@H]2CC[C@H]1C2",
    "exo-2-norbornyl tosylate": "Cc1ccc(cc1)S(=O)(=O)O[C@H]1C[C@@H]2CC[C@H]1C2",
    "exo-3-methyl-endo-2-norbornyl bromide": "C[C@H]1[C@@H]2CC[C@@H](C2)[C@@H]1Br",
    "endo-3-methyl-endo-2-norbornyl bromide": "C[C@@H]1[C@@H]2CC[C@@H](C2)[C@@H]1Br",
    # Decalin.
    "trans-decalin-2-yl bromide, Br cis to H-8a": r"Br[C@@H]1CC[C@@H]2CCCC[C@H]2C1",
    "trans-decalin-2-yl bromide, Br trans to H-8a": r"Br[C@H]1CC[C@@H]2CCCC[C@H]2C1",
    "cis-decalin-2-yl bromide, Br trans to H-8a": r"Br[C@@H]1CC[C@@H]2CCCC[C@@H]2C1",
    "cis-decalin-2-yl bromide, Br cis to H-8a": r"Br[C@H]1CC[C@@H]2CCCC[C@@H]2C1",
    "cis-decalin-1-yl bromide, Br trans to H-8a": r"Br[C@@H]1CCC[C@@H]2CCCC[C@H]12",
    "cis-decalin-1-yl bromide, Br cis to H-8a": r"Br[C@H]1CCC[C@@H]2CCCC[C@H]12",
    "trans-decalin-1-yl bromide, Br cis to H-8a": r"Br[C@@H]1CCC[C@@H]2CCCC[C@@H]12",
    "trans-decalin-1-yl bromide, Br trans to H-8a": r"Br[C@H]1CCC[C@@H]2CCCC[C@@H]12",
    # 5-alpha-cholestane.
    "3-beta-chloro-5-alpha-cholestane": cholestane("[C@@H](Cl)"),
    "3-alpha-chloro-5-alpha-cholestane": cholestane("[C@H](Cl)"),
    "5-alpha-cholestan-3-beta-yl tosylate": cholestane("[C@@H](OS(=O)(=O)c5ccc(C)cc5)"),
    "5-alpha-cholestan-3-alpha-yl tosylate": cholestane("[C@H](OS(=O)(=O)c5ccc(C)cc5)"),
    "2-beta,3-alpha-dibromo-5-alpha-cholestane": cholestane("[C@H](Br)[C@@H](Br)").replace(
        "[C@@H](Br)CC[C@]4", "[C@@H](Br)C[C@]4"
    ),
    # Acyclic.
    "2-bromobutane": "CC[C@@H](C)Br",
    "2-bromo-2-methylbutane": "CCC(C)(C)Br",
    "3-bromo-2,4-dimethylpentane": "CC(C)C(Br)C(C)C",
    "3-bromo-2,2,4-trimethylpentane": "CC(C)[C@@H](Br)C(C)(C)C",
    "3-bromo-3-isopropyl-2,4-dimethylpentane": "CC(C)C(Br)(C(C)C)C(C)C",
    "meso-2,3-dibromobutane": "C[C@@H](Br)[C@H](C)Br",
    "(2R,3R)-2,3-dibromobutane": "C[C@@H](Br)[C@@H](C)Br",
    "meso-1,2-dibromo-1,2-diphenylethane": "Br[C@@H](c1ccccc1)[C@H](Br)c1ccccc1",
    "(1R,2R)-1,2-dibromo-1,2-diphenylethane": "Br[C@@H](c1ccccc1)[C@@H](Br)c1ccccc1",
    "(1R,2S)-1-bromo-1,2-diphenylpropane": "C[C@H](c1ccccc1)[C@@H](Br)c1ccccc1",
    "(1R,2R)-1-bromo-1,2-diphenylpropane": "C[C@@H](c1ccccc1)[C@@H](Br)c1ccccc1",
    "2-butyl tosylate": "CC[C@@H](C)OS(=O)(=O)c1ccc(C)cc1",
    "2-bromo-3,3-dimethylbutane": "C[C@@H](Br)C(C)(C)C",
}

SINGLE = Chem.BondType.SINGLE
HALOGENS = {9, 17, 35, 53}


def read(smiles):
    params = Chem.SmilesParserParams()
    params.removeHs = False
    mol = Chem.MolFromSmiles(smiles, params)
    Chem.SetBondStereoFromDirections(mol)
    return mol


def is_saturated_carbon(atom):
    return (
        atom.GetAtomicNum() == 6
        and not atom.GetIsAromatic()
        and all(bond.GetBondType() == SINGLE for bond in atom.GetBonds())
    )


def is_sulfonate_oxygen(atom):
    if atom.GetAtomicNum() != 8:
        return False
    for sulfur in atom.GetNeighbors():
        if sulfur.GetAtomicNum() != 16:
            continue
        oxo = sum(
            1
            for bond in sulfur.GetBonds()
            if bond.GetBondType() == Chem.BondType.DOUBLE and bond.GetOtherAtom(sulfur).GetAtomicNum() == 8
        )
        if oxo >= 2:
            return True
    return False


def is_leaving(atom):
    return (atom.GetAtomicNum() in HALOGENS and atom.GetDegree() == 1) or is_sulfonate_oxygen(atom)


def beta_carbons(mol):
    """Returns the tuples (c, x, b, hydrogens) of the molecule with
    hydrogens. The hydrogens are the hydrogen atoms of b."""
    found = []
    for c in mol.GetAtoms():
        if not is_saturated_carbon(c):
            continue
        for x in c.GetNeighbors():
            if not is_leaving(x):
                continue
            for b in c.GetNeighbors():
                if b.GetIdx() == x.GetIdx() or not is_saturated_carbon(b):
                    continue
                hydrogens = [n.GetIdx() for n in b.GetNeighbors() if n.GetAtomicNum() == 1]
                if hydrogens:
                    found.append((c.GetIdx(), x.GetIdx(), b.GetIdx(), hydrogens))
    return found


def conformers(mol):
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    params.useRandomCoords = True
    params.numThreads = 0
    ids = list(AllChem.EmbedMultipleConfs(mol, CONFORMERS, params))
    if not ids or not AllChem.MMFFHasAllMoleculeParams(mol):
        return None
    results = AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=0, maxIters=10000)
    return mol, {cid: energy for cid, (_, energy) in zip(ids, results)}


def theta(mol, cid, atoms):
    return rdMolTransforms.GetDihedralDeg(mol.GetConformer(cid), *atoms)


def stereo_key(mol):
    """Returns the SMILES of the first conformer of mol, with the stereo
    that its 3D coordinates give."""
    copy = Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(copy)
    return Chem.MolToSmiles(Chem.RemoveHs(copy))


def constrained_anti(mol, cid, atoms, props):
    """Returns the MMFF94 energy of conformer cid after an optimisation
    that keeps |theta| >= ANTI, the angle theta, and the stereo key."""
    copy = Chem.Mol(mol, confId=cid)
    ff = AllChem.MMFFGetMoleculeForceField(copy, props)
    ff.MMFFAddTorsionConstraint(*atoms, False, ANTI, 360.0 - ANTI, FORCE)
    ff.Minimize(maxIts=10000)
    energy = AllChem.MMFFGetMoleculeForceField(copy, props).CalcEnergy()
    return energy, rdMolTransforms.GetDihedralDeg(copy.GetConformer(), *atoms), stereo_key(copy)


def anti_energy(mol, energies, reference, atoms, props):
    """Returns dE_anti of one hydrogen. atoms is (H, B, C, X). energies
    has the conformers with the reference stereo only."""
    lowest = min(energies.values())
    anti = [energies[cid] for cid in energies if abs(theta(mol, cid, atoms)) >= ANTI]
    for cid in sorted(energies, key=energies.get)[:CONSTRAINED]:
        energy, angle, key = constrained_anti(mol, cid, atoms, props)
        if key == reference and abs(angle) >= ANTI - 0.5:
            anti.append(energy)
            lowest = min(lowest, energy)
    return min(anti) - lowest if anti else math.inf


def main():
    print(f"# RDKit {rdkit.__version__}")
    for name, smiles in CASES.items():
        made = conformers(read(smiles))
        if made is None:
            print(f"left out: {name}", file=sys.stderr)
            continue
        mol, energies = made
        props = AllChem.MMFFGetMoleculeProperties(mol)
        reference = Chem.MolToSmiles(Chem.RemoveHs(read(smiles)))
        kept = {cid: e for cid, e in energies.items() if stereo_key(Chem.Mol(mol, confId=cid)) == reference}
        if len(kept) < len(energies):
            print(f"{name}: {len(energies) - len(kept)} of {len(energies)} conformers have other stereo", file=sys.stderr)
        if not kept:
            print(f"left out: {name}", file=sys.stderr)
            continue
        energies = kept
        best = min(energies, key=energies.get)
        codes, numbers = [], []
        for c, x, b, hydrogens in beta_carbons(mol):
            d_anti = min(anti_energy(mol, energies, reference, (h, b, c, x), props) for h in hydrogens)
            widest = max(abs(theta(mol, best, (h, b, c, x))) for h in hydrogens)
            code = "P" if d_anti <= WINDOW else "A"
            codes.append(f"{c}-{x}-{b}:{code}")
            numbers.append(f"{c}-{x}-{b}:{d_anti:.1f}:{widest:.0f}")
        print("\t".join([name, smiles, " ".join(sorted(codes)), " ".join(sorted(numbers))]))
        sys.stdout.flush()


main()
