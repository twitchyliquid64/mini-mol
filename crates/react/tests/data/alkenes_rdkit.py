"""Writes an independent classification of the C=C bonds, of the alkenes
that an elimination forms, and of the conjugated dienes of each molecule,
made from the RDKit graph, as tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/react/tests/data/alkenes_rdkit.py \
        > crates/react/tests/data/alkenes_rdkit.tsv

The first line is a comment with the RDKit version. Each other line is one
molecule, with five fields. The items of a field are separated by spaces,
and atoms are given by their position in the SMILES, from 0.

1. The name.
2. The SMILES.
3. The C=C bonds that are not aromatic. An item is "a-b:code", with a < b.
   The code is the substitution: U (unsubstituted), M (mono), G (geminal),
   C (cis), T (trans), V (vicinal, one substituent on each carbon with no
   known geometry), 3 (tri) or 4 (tetra). A substituent is a neighbour that
   is not hydrogen. The geometry comes from the stereo of the bond in
   RDKit. If the bond has no stereo and is in a ring of 7 atoms or fewer,
   it is C.
4. The alkenes that an elimination forms. An item is "c-x-b:code": c is a
   carbon with single bonds only, x is a neighbour of c that is a halogen,
   O, N or S, and b is another neighbour of c that is a carbon with single
   bonds only and at least one hydrogen. The code is the substitution of a
   C=C between c and b after x leaves. The product has no stated geometry,
   so it is C in a ring of 7 atoms or fewer and V otherwise.
5. The conjugated dienes: two C=C bonds that are not aromatic, joined by a
   single bond between carbons. An item is "a-b-c-d:code", where b-c is the
   single bond and b < c. The code is the s-cis possibility: R (reachable)
   if b-c is not in a ring. Otherwise the smallest ring with b-c decides.
   If it has more than 9 atoms, the code is R, because b-c can turn.
   Otherwise the code is L (locked) if a and d are both in that ring or
   both outside it, so that the ring holds them on the same side of b-c,
   and I (impossible) if only one of them is in that ring.

The test alkenes_rdkit.rs compares mm_react::alkenes, the beta carbons of
mm_react::leaving_groups and mm_react::dienes with this file. The rules
are written here from the docs of mm-react and from the plan. They use
only the RDKit graph, its aromaticity and its ring information.

The molecules are those of crates/descriptors/tests/data/descriptors_rdkit.py,
then the cases below: acyclic alkenes with and without stated E/Z, ring
alkenes from cyclopropene to cyclododecene, dienes in one ring, across two
rings and in open chains, and substrates of elimination. The SMILES are
read with their explicit hydrogen atoms, so that the positions are those of
mini-mol.
"""
import ast
import pathlib

import rdkit
from rdkit import Chem

DESCRIPTORS = pathlib.Path(__file__).parents[3] / "descriptors/tests/data/descriptors_rdkit.py"


def descriptor_molecules():
    """Returns the MOLECULES table of the descriptors script, without
    running that script."""
    tree = ast.parse(DESCRIPTORS.read_text())
    for node in tree.body:
        if isinstance(node, ast.Assign) and node.targets[0].id == "MOLECULES":
            return ast.literal_eval(node.value)
    raise ValueError("no MOLECULES table")


CASES = {
    # Acyclic alkenes.
    "propene": "CC=C",
    "isobutene": "CC(C)=C",
    "2-butene": "CC=CC",
    "(E)-2-butene": "C/C=C/C",
    "(Z)-2-butene": "C/C=C\\C",
    "(Z)-2-butene, other bond": "C\\C=C/C",
    "(E)-2-butene, written with a branch": "C(\\C)=C/C",
    "2-methyl-2-butene": "CC=C(C)C",
    "2,3-dimethyl-2-butene": "CC(C)=C(C)C",
    "(E)-3-methyl-2-pentene": "C/C=C(\\C)CC",
    "(Z)-3-methyl-2-pentene": "C/C=C(/C)CC",
    "(E)-1-chloropropene": "Cl/C=C/C",
    "(Z)-1,2-dichloroethene": "Cl/C=C\\Cl",
    "vinyl chloride": "C=CCl",
    "1,1-dichloroethene": "C=C(Cl)Cl",
    "tetrachloroethene": "ClC(Cl)=C(Cl)Cl",
    "(E)-stilbene": "c1ccc(cc1)/C=C/c1ccccc1",
    "(Z)-stilbene": "c1ccc(cc1)/C=C\\c1ccccc1",
    "styrene": "C=Cc1ccccc1",
    "alpha-methylstyrene": "CC(=C)c1ccccc1",
    "(E)-cinnamaldehyde": "O=C/C=C/c1ccccc1",
    "(E)-crotonic acid": "C/C=C/C(=O)O",
    "methyl methacrylate": "COC(=O)C(C)=C",
    "(E)-but-2-ene with explicit hydrogens": "[H]/C(C)=C(/[H])C",
    "allene": "C=C=C",
    "1,3-dimethylallene": "CC=C=CC",
    "tetramethylallene": "CC(C)=C=C(C)C",
    "ketene": "C=C=O",
    "(E)-oleic acid fragment": "CCCCCCCC/C=C/CCCCCCCC(=O)O",
    "(Z)-oleic acid": "CCCCCCCC/C=C\\CCCCCCCC(=O)O",
    "tamoxifen": "CC/C(c1ccccc1)=C(/c1ccccc1)c1ccc(OCCN(C)C)cc1",
    # Ring alkenes.
    "cyclopropene": "C1=CC1",
    "cyclobutene": "C1=CCC1",
    "cyclopentene": "C1=CCCC1",
    "cyclohexene": "C1=CCCCC1",
    "cycloheptene": "C1=CCCCCC1",
    "(Z)-cyclooctene": "C1=C\\CCCCCC/1",
    "(E)-cyclooctene": "C1CCC/C=C/CC1",
    "cyclooctene": "C1=CCCCCCC1",
    "cyclodecene": "C1=CCCCCCCCC1",
    "(E)-cyclododecene": "C1CCCC/C=C/CCCCC1",
    "1-methylcyclohexene": "CC1=CCCCC1",
    "1,2-dimethylcyclohexene": "CC1=C(C)CCCC1",
    "methylenecyclohexane": "C=C1CCCCC1",
    "ethylidenecyclohexane": "CC=C1CCCCC1",
    "isopropylidenecyclohexane": "CC(C)=C1CCCCC1",
    "cyclohexylidenecyclohexane": "C1CCC(CC1)=C1CCCCC1",
    "(E)-cycloheptene written trans": "C1CC/C=C/CC1",
    "norbornene": "C1=CC2CCC1C2",
    "bicyclo[2.2.2]octene": "C1=CC2CCC1CC2",
    "cyclohexene with an exocyclic double bond": "C=C1C=CCCC1",
    "alpha-pinene": "CC1=CCC2CC1C2(C)C",
    "limonene": "CC1=CCC(CC1)C(C)=C",
    "carvone": "CC1=CCC(CC1=O)C(C)=C",
    "cholesterol": "CC(C)CCCC(C)C1CCC2C3CC=C4CC(O)CCC4(C)C3CCC12C",
    "bicyclo[4.4.0]dec-1(6)-ene": "C1CCC2=C(C1)CCCC2",
    # Conjugated dienes.
    "1,3-butadiene": "C=CC=C",
    "isoprene": "CC(=C)C=C",
    "(E)-1,3-pentadiene": "C/C=C/C=C",
    "2,3-dimethylbutadiene": "CC(=C)C(C)=C",
    "1,3,5-hexatriene": "C=CC=CC=C",
    "3-methylenepenta-1,4-diene": "C=CC(=C)C=C",
    "myrcene": "CC(C)=CCCC(=C)C=C",
    "(E)-beta-ocimene": "CC(C)=CC/C=C(\\C)C=C",
    "cyclopentadiene": "C1=CCC=C1",
    "1,3-cyclohexadiene": "C1=CCCC=C1",
    "1,4-cyclohexadiene": "C1=CCC=CC1",
    "1,3-cycloheptadiene": "C1=CCCCC=C1",
    "1,3-cyclooctadiene": "C1=CCCCCC=C1",
    "cycloheptatriene": "C1=CCC=CC=C1",
    "fulvene": "C=C1C=CC=C1",
    "alpha-terpinene": "CC(C)C1=CC=C(C)CC1",
    "alpha-phellandrene": "CC(C)C1CC=C(C)C=C1",
    "beta-phellandrene": "CC(C)C1CCC(=C)C=C1",
    "3-methylenecyclohexene": "C=C1CCCC=C1",
    "1,2-dimethylenecyclohexane": "C=C1CCCCC1=C",
    "1-vinylcyclohexene": "C=CC1=CCCCC1",
    "1,1'-bi(cyclohexenyl)": "C1CCC(=CC1)C1=CCCCC1",
    "cholesta-3,5-diene": "CC(C)CCCC(C)C1CCC2C3CC=C4C=CCCC4(C)C3CCC12C",
    "ergosterol": "CC(C)C(C)/C=C/C(C)C1CCC2C3=CC=C4CC(O)CCC4(C)C3CCC12C",
    "levopimaric acid": "CC(C)C1=CC2=CCC3C(C)(CCCC3(C)C(=O)O)C2CC1",
    "abietic acid": "CC(C)C1=CC2=CCC3C(C)(CCCC3(C)C(=O)O)C2CC1",
    "vitamin D3": "CC(C)CCCC(C)C1CCC2/C(=C/C=C3/CC(O)CCC3=C)CCCC12C",
    "danishefsky diene": "COC=CC(=C)O[Si](C)(C)C",
    "2-methoxybutadiene": "COC(=C)C=C",
    "sorbic acid": "C/C=C/C=C/C(=O)O",
    "2-vinylnaphthalene": "C=Cc1ccc2ccccc2c1",
    "1,2-dihydronaphthalene": "C1=Cc2ccccc2CC1",
    "bicyclo[2.2.2]octa-2,5-diene": "C1=CC2C=CC1CC2",
    "spiro diene": "C1=CC2(C=C1)CCCC2",
    "exocyclic diene on two rings": "C=C1CCCC2(C1)CCCC2=C",
    "2,2'-bi(methylenecyclopentane)": "C=C1CCCC1C1CCCC1=C",
    # Substrates of elimination.
    "2-bromobutane": "CCC(C)Br",
    "2-bromo-2-methylbutane": "CCC(C)(C)Br",
    "2-bromo-2,3-dimethylbutane": "CC(C)C(C)(C)Br",
    "3-bromo-2-methylpentane": "CCC(Br)C(C)C",
    "bromocyclohexane": "BrC1CCCCC1",
    "1-bromo-1-methylcyclohexane": "CC1(Br)CCCCC1",
    "1-chloro-2-methylcyclohexane": "CC1CCCCC1Cl",
    "menthyl chloride": "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1Cl",
    "neomenthyl chloride": "CC(C)[C@@H]1CC[C@@H](C)C[C@@H]1Cl",
    "bromocyclooctane": "BrC1CCCCCCC1",
    "chlorocycloheptane": "ClC1CCCCCC1",
    "2-chlorobicyclo[2.2.1]heptane": "ClC1CC2CCC1C2",
    "cyclohexyl tosylate": "Cc1ccc(cc1)S(=O)(=O)OC1CCCCC1",
    "2-butyl mesylate": "CCC(C)OS(C)(=O)=O",
    "cyclohexanol": "OC1CCCCC1",
    "2-methyl-2-butanol": "CCC(C)(C)O",
    "tert-butyl methyl ether": "COC(C)(C)C",
    "2-methylcyclohexanol": "CC1CCCCC1O",
    "1-methylcyclopentanol": "CC1(O)CCCC1",
    "tetrahydrofuran": "C1CCOC1",
    "oxepane": "C1CCCOCC1",
    "piperidine": "C1CCNCC1",
    "2-aminobutane": "CCC(C)N",
    "trimethyl(2-butyl)ammonium": "CCC(C)[N+](C)(C)C",
    "dimethyl(2-butyl)sulfonium": "CCC(C)[S+](C)C",
    "2-butyl triflate": "CCC(C)OS(=O)(=O)C(F)(F)F",
    "1,2-dibromocyclohexane": "BrC1CCCCC1Br",
    "2-bromo-3-methylbut-1-ene allyl": "C=CC(C)(C)Br",
    "benzyl bromide": "BrCc1ccccc1",
    "1-bromo-1-phenylpropane": "CCC(Br)c1ccccc1",
    "4-bromo-cyclohexene": "BrC1CCC=CC1",
    "deuterated 2-bromobutane": "[2H]C([2H])(C)C(C)Br",
}

SINGLE = Chem.BondType.SINGLE
DOUBLE = Chem.BondType.DOUBLE
TRIPLE = Chem.BondType.TRIPLE
STEREO_CIS = Chem.BondStereo.STEREOCIS
STEREO_TRANS = Chem.BondStereo.STEREOTRANS
LARGEST_CIS_RING = 7
LARGEST_RIGID_RING = 9
LEAVING = {7, 8, 9, 16, 17, 35, 53}


def read(smiles):
    """Reads a SMILES, keeps the explicit hydrogen atoms, and gives each
    double bond with stated geometry the stereo STEREOCIS or STEREOTRANS
    about its stereo atoms."""
    params = Chem.SmilesParserParams()
    params.removeHs = False
    mol = Chem.MolFromSmiles(smiles, params)
    Chem.SetBondStereoFromDirections(mol)
    return mol


def is_alkene(bond):
    """Returns True for a C=C that is not aromatic."""
    return (
        bond.GetBondType() == DOUBLE
        and bond.GetBeginAtom().GetAtomicNum() == 6
        and bond.GetEndAtom().GetAtomicNum() == 6
    )


def is_saturated_carbon(atom):
    """Returns True for a carbon with single bonds only, not aromatic."""
    return (
        atom.GetAtomicNum() == 6
        and not atom.GetIsAromatic()
        and all(bond.GetBondType() == SINGLE for bond in atom.GetBonds())
    )


def substituents(atom, other):
    """Returns the neighbours of atom that are not hydrogen and are not
    other."""
    return [n for n in atom.GetNeighbors() if n.GetAtomicNum() != 1 and n.GetIdx() != other.GetIdx()]


def in_small_ring(mol, bond):
    return mol.GetRingInfo().MinBondRingSize(bond.GetIdx()) in range(1, LARGEST_CIS_RING + 1)


def substitution(first, second, geometry):
    """Returns the code for the given numbers of substituents. geometry is
    C, T or None for one substituent on each carbon."""
    pair = tuple(sorted((min(first, 2), min(second, 2))))
    return {
        (0, 0): "U",
        (0, 1): "M",
        (0, 2): "G",
        (1, 1): geometry or "V",
        (1, 2): "3",
        (2, 2): "4",
    }[pair]


def stated_geometry(bond, x, y):
    """Returns C or T for the substituents x and y of a double bond with
    stated geometry, or None."""
    stereo = bond.GetStereo()
    if stereo not in (STEREO_CIS, STEREO_TRANS):
        return None
    first, second = bond.GetStereoAtoms()
    # Each exchange of a stereo atom for the other neighbour of its carbon
    # changes cis to trans.
    flips = (x.GetIdx() != first) + (y.GetIdx() != second)
    cis = (stereo == STEREO_CIS) == (flips % 2 == 0)
    return "C" if cis else "T"


def alkene_code(mol, bond):
    a, b = bond.GetBeginAtom(), bond.GetEndAtom()
    on_a, on_b = substituents(a, b), substituents(b, a)
    geometry = None
    if len(on_a) == 1 and len(on_b) == 1:
        geometry = stated_geometry(bond, on_a[0], on_b[0])
        if geometry is None and in_small_ring(mol, bond):
            geometry = "C"
    return substitution(len(on_a), len(on_b), geometry)


def alkenes(mol):
    items = []
    for bond in mol.GetBonds():
        if is_alkene(bond):
            a, b = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
            items.append(f"{a}-{b}:{alkene_code(mol, bond)}")
    return items


def eliminations(mol):
    items = []
    for c in mol.GetAtoms():
        if not is_saturated_carbon(c):
            continue
        for x in c.GetNeighbors():
            if x.GetAtomicNum() not in LEAVING:
                continue
            for b in c.GetNeighbors():
                if b.GetIdx() == x.GetIdx() or not is_saturated_carbon(b):
                    continue
                if b.GetTotalNumHs(includeNeighbors=True) == 0:
                    continue
                on_c = [n for n in substituents(c, b) if n.GetIdx() != x.GetIdx()]
                on_b = substituents(b, c)
                bond = mol.GetBondBetweenAtoms(c.GetIdx(), b.GetIdx())
                geometry = "C" if in_small_ring(mol, bond) else None
                code = substitution(len(on_c), len(on_b), geometry)
                items.append(f"{c.GetIdx()}-{x.GetIdx()}-{b.GetIdx()}:{code}")
    return items


def smallest_ring_atoms(mol, bond):
    """Returns the atoms of the smallest ring that contains bond."""
    rings = [ring for ring in mol.GetRingInfo().BondRings() if bond.GetIdx() in ring]
    ring = min(rings, key=len)
    return {mol.GetBondWithIdx(i).GetBeginAtomIdx() for i in ring} | {
        mol.GetBondWithIdx(i).GetEndAtomIdx() for i in ring
    }


def dienes(mol):
    items = []
    for single in mol.GetBonds():
        b, c = single.GetBeginAtom(), single.GetEndAtom()
        if single.GetBondType() != SINGLE or b.GetAtomicNum() != 6 or c.GetAtomicNum() != 6:
            continue
        if b.GetIdx() > c.GetIdx():
            b, c = c, b
        for first in b.GetBonds():
            if not is_alkene(first):
                continue
            a = first.GetOtherAtom(b)
            for second in c.GetBonds():
                if not is_alkene(second):
                    continue
                d = second.GetOtherAtom(c)
                ring = smallest_ring_atoms(mol, single) if single.IsInRing() else None
                if ring is None or len(ring) > LARGEST_RIGID_RING:
                    code = "R"
                else:
                    code = "L" if (a.GetIdx() in ring) == (d.GetIdx() in ring) else "I"
                items.append(f"{a.GetIdx()}-{b.GetIdx()}-{c.GetIdx()}-{d.GetIdx()}:{code}")
    return items


print(f"# RDKit {rdkit.__version__}")
molecules = descriptor_molecules()
molecules.update(CASES)
for name, smiles in molecules.items():
    mol = read(smiles)
    fields = [" ".join(sorted(f(mol))) for f in (alkenes, eliminations, dienes)]
    print("\t".join([name, smiles, *fields]))
