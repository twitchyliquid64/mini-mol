"""Writes the relation of pairs of molecules, and whether each stereoisomer
is a meso compound, as RDKit finds them, as tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/algo/tests/data/isomers_rdkit.py \
        > crates/algo/tests/data/isomers_rdkit.tsv

The first line is a comment with the RDKit version. Each other line is a
pair or a meso line:

- "pair", the family, the SMILES of the two molecules, and the relation:
  Identical, Enantiomers, Diastereomers, ConstitutionalIsomers or
  Unrelated.
- "meso", the family, the SMILES, and "true" or "false".

The test isomers_rdkit.rs compares relation and is_meso of mm-algo with
this file.

For each family, StereoisomerEnumerator (the C++ form of
EnumerateStereoisomers) gives the stereoisomers of a SMILES with no
stereo. The script then writes each pair of two different
stereoisomers, and each stereoisomer with a second SMILES of itself in a
random atom order. Then come pairs of constitutional isomers, tautomers,
unrelated molecules, and molecules with stated stereo that gives no
stereoisomer.

The relation comes from canonical isomeric SMILES:

1. Two molecules with a different formula, charge or isotopes are
   Unrelated.
2. Two molecules with the same canonical isomeric SMILES are Identical.
3. Two molecules with a different canonical SMILES without stereo are
   ConstitutionalIsomers.
4. If the mirror image of the first molecule has the canonical isomeric
   SMILES of the second, they are Enantiomers. The mirror image inverts
   every chiral tag and keeps the geometry of each double bond.
5. Otherwise they are Diastereomers.

A stereoisomer is meso if its canonical isomeric SMILES has a chiral
centre and its mirror image has the same canonical isomeric SMILES.

The script uses the stereo perception of RDKit that is not the legacy one
(Chem.SetUseLegacyStereoPerception(False)), because the legacy one finds
no ring stereo, as in 1,4-dimethylcyclohexane.

Before it writes a canonical SMILES, the script removes each chiral tag
and each double bond geometry that has no label from the CIP labeler
(rdCIPLabeler). mini-mol also removes each stated configuration that
gives no stereoisomer before it compares two molecules. A centre or a
double bond that the labeler cannot label, because a configuration that
it depends on is not stated, is also removed.
"""
import random

import rdkit
from rdkit import Chem
from rdkit.Chem.rdEnumerateStereoisomers import StereoisomerEnumerator
from rdkit.Chem import rdCIPLabeler
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

Chem.SetUseLegacyStereoPerception(False)
random.seed(7)

FAMILIES = {
    "tartaric acid": "OC(=O)C(O)C(O)C(=O)O",
    "2,3-dibromobutane": "CC(Br)C(Br)C",
    "butane-2,3-diol": "CC(O)C(O)C",
    "2,3-dichloropentane": "CC(Cl)C(Cl)CC",
    "pentane-2,4-diol": "CC(O)CC(O)C",
    "pentane-2,3,4-triol": "CC(O)C(O)C(O)C",
    "3-methylpentane-2,4-diol": "CC(O)C(C)C(O)C",
    "aldotetrose": "O=CC(O)C(O)CO",
    "aldopentose": "O=CC(O)C(O)C(O)CO",
    "pentitol": "OCC(O)C(O)C(O)CO",
    "aldohexose": "O=CC(O)C(O)C(O)C(O)CO",
    "hexitol": "OCC(O)C(O)C(O)C(O)CO",
    "ketohexose": "OCC(=O)C(O)C(O)C(O)CO",
    "inositol": "OC1C(O)C(O)C(O)C(O)C1O",
    "cyclohexane-1,2-diol": "OC1CCCCC1O",
    "1,2-dimethylcyclohexane": "CC1CCCCC1C",
    "1,3-dimethylcyclohexane": "CC1CCCC(C)C1",
    "1,4-dimethylcyclohexane": "CC1CCC(C)CC1",
    "1,2-dichlorocyclopropane": "ClC1CC1Cl",
    "1,3-dichlorocyclobutane": "ClC1CC(Cl)C1",
    "2-methylcyclohexanol": "CC1CCCCC1O",
    "threonine": "CC(O)C(N)C(=O)O",
    "isoleucine": "CCC(C)C(N)C(=O)O",
    "ephedrine": "CNC(C)C(O)c1ccccc1",
    "but-2-ene": "CC=CC",
    "hexa-2,4-diene": "CC=CC=CC",
    "pent-3-en-2-ol": "CC=CC(C)O",
    "hepta-2,5-dien-4-ol": "CC=CC(O)C=CC",
    "1,2-dichloroethene": "ClC=CCl",
    "acetaldehyde oxime": "CC=NO",
    "4-hydroxyhex-2-enoic acid": "OC(=O)C=CC(O)CC",
    "methyl ethyl sulfoxide": "CS(=O)CC",
}

# Pairs of molecules with the same formula and a different constitution.
CONSTITUTIONAL = [
    ("butane and isobutane", "CCCC", "CC(C)C"),
    ("ethanol and dimethyl ether", "CCO", "COC"),
    ("propan-1-ol and propan-2-ol", "CCCO", "CC(C)O"),
    ("propanal and acetone", "CCC=O", "CC(C)=O"),
    ("2,3- and 1,2-dibromobutane", "C[C@@H](Br)[C@H](C)Br", "CCC(Br)CBr"),
    ("1,2- and 1,3-dimethylcyclohexane", "C[C@@H]1CCCC[C@H]1C", "C[C@@H]1CCC[C@H](C)C1"),
    ("1,3- and 1,4-dimethylcyclohexane", "C[C@@H]1CCC[C@H](C)C1", "C[C@H]1CC[C@@H](C)CC1"),
    ("glucose and fructose, open chains",
     "O=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO",
     "OCC(=O)[C@@H](O)[C@H](O)[C@H](O)CO"),
    ("o- and p-xylene", "Cc1ccccc1C", "Cc1ccc(C)cc1"),
    ("but-1-ene and cyclobutane", "C=CCC", "C1CCC1"),
    ("E-but-2-ene and but-1-ene", "C/C=C/C", "C=CCC"),
    ("alanine and sarcosine", "C[C@H](N)C(=O)O", "CNCC(=O)O"),
    # Tautomers.
    ("acetone and its enol", "CC(C)=O", "C=C(C)O"),
    ("cyclohexanone and its enol", "O=C1CCCCC1", "OC1=CCCCC1"),
    ("2-pyridone and 2-hydroxypyridine", "O=c1cccc[nH]1", "Oc1ccccn1"),
    ("4-pyridone and 4-hydroxypyridine", "O=c1cc[nH]cc1", "Oc1ccncc1"),
    ("acetamide and acetimidic acid", "CC(N)=O", "CC(O)=N"),
    ("nitrosomethane and formaldoxime", "CN=O", "C=NO"),
    ("acetaldehyde and vinyl alcohol", "CC=O", "C=CO"),
    ("imine and enamine", "CC(C)=NC", "C=C(C)NC"),
    ("1H- and 3H-indole", "c1ccc2[nH]ccc2c1", "C1C=Nc2ccccc21"),
    ("uracil, lactam and lactim", "O=c1cc[nH]c(=O)[nH]1", "Oc1ccnc(O)n1"),
]

# Pairs that differ in formula, charge or isotopes.
UNRELATED = [
    ("ethanol and methanol", "CCO", "CO"),
    ("acetic acid and acetate", "CC(=O)O", "CC(=O)[O-]"),
    ("ammonia and ammonium", "N", "[NH4+]"),
    ("methyl cation and methyl anion", "[CH3+]", "[CH3-]"),
    ("ethanol and deuterated ethanol", "CCO", "[2H]C(C)O"),
    ("(R)-ethanol-1-d and ethanol-1-t", "[2H][C@@H](C)O", "[3H][C@@H](C)O"),
    ("L-alanine and L-serine", "C[C@H](N)C(=O)O", "OC[C@H](N)C(=O)O"),
    ("benzene and cyclohexane", "c1ccccc1", "C1CCCCC1"),
]

# Pairs where stated stereo gives no stereoisomer, or where only some
# stereo is stated.
STATED = [
    ("centre with two methyl groups", "C[C@H](C)O", "CC(C)O"),
    ("centre with two methyl groups, both ways", "C[C@H](C)O", "C[C@@H](C)O"),
    ("double bond with two methyl groups on one end", "C/C(C)=C/C", "CC(C)=CC"),
    ("terminal double bond", "C/C=C(/F)F", "CC=C(F)F"),
    ("ring centre with two equal ring branches", "C[C@H]1CCCCC1", "CC1CCCCC1"),
    ("tertiary centre with three equal groups", "C[C@](O)(C)C", "CC(C)(C)O"),
    ("stated centre and no stated centre", "C[C@H](O)C(=O)O", "CC(O)C(=O)O"),
    ("stated centre and its mirror image", "C[C@H](O)C(=O)O", "C[C@@H](O)C(=O)O"),
    ("one of two centres stated, and both stated",
     "C[C@@H](Br)C(C)Br", "C[C@@H](Br)[C@H](C)Br"),
    ("one of two centres stated, the other one",
     "C[C@@H](Br)C(C)Br", "CC(Br)[C@@H](C)Br"),
    ("one of two centres stated, the other one inverted",
     "C[C@@H](Br)C(C)Br", "CC(Br)[C@H](C)Br"),
    ("stated double bond and no stated double bond", "C/C=C/C", "CC=CC"),
    ("cis-1,4-dimethylcyclohexane and no stated stereo", "C[C@H]1CC[C@@H](C)CC1", "CC1CCC(C)CC1"),
    ("pseudo-asymmetric centre between like centres, both ways",
     "C[C@@H](O)[C@H](O)[C@@H](C)O", "C[C@@H](O)[C@@H](O)[C@@H](C)O"),
    ("pseudo-asymmetric centre between like centres, and not stated",
     "C[C@@H](O)[C@H](O)[C@@H](C)O", "C[C@@H](O)C(O)[C@@H](C)O"),
]

# Molecules that are not stereoisomers of a family, for is_meso.
MESO = [
    ("no stereo", "OC(=O)C(O)C(O)C(=O)O"),
    ("centre with two methyl groups", "C[C@H](C)O"),
    ("one of two centres stated", "C[C@@H](Br)C(C)Br"),
    ("pseudo-asymmetric centre only", "CC(O)[C@H](O)C(C)O"),
    ("double bond only", "C/C=C/C"),
    ("achiral sulfoxide", "C[S@](C)=O"),
]


def canonical(mol):
    """Returns the canonical isomeric SMILES of `mol`, without each chiral
    tag and double bond geometry that has no CIP label.

    The canonical SMILES of RDKit alone can keep a chiral tag that gives no
    stereoisomer. An example is the tag on C3 of arabinitol, between two
    centres with the same configuration. The SMILES then depends on the
    atom order. The CIP labeler gives no label to such a centre, so the
    function removes the tag first."""
    mol = Chem.MolFromSmiles(Chem.MolToSmiles(mol))
    rdCIPLabeler.AssignCIPLabels(mol)
    for atom in mol.GetAtoms():
        if not atom.HasProp("_CIPCode"):
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for bond in mol.GetBonds():
        if not bond.HasProp("_CIPCode"):
            bond.SetStereo(Chem.BondStereo.STEREONONE)
    return Chem.MolToSmiles(mol)


def flat(mol):
    return Chem.MolToSmiles(mol, isomericSmiles=False)


def mirror(mol):
    copy = Chem.Mol(mol)
    for atom in copy.GetAtoms():
        tag = atom.GetChiralTag()
        if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW:
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        elif tag == Chem.ChiralType.CHI_TETRAHEDRAL_CCW:
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    return copy


def formula(mol):
    return CalcMolFormula(mol, separateIsotopes=True)


def relation(a, b):
    a = Chem.MolFromSmiles(a)
    b = Chem.MolFromSmiles(b)
    if formula(a) != formula(b):
        return "Unrelated"
    if canonical(a) == canonical(b):
        return "Identical"
    if flat(a) != flat(b):
        return "ConstitutionalIsomers"
    if canonical(mirror(a)) == canonical(b):
        return "Enantiomers"
    return "Diastereomers"


def is_meso(smiles):
    mol = Chem.MolFromSmiles(canonical(Chem.MolFromSmiles(smiles)))
    centres = any(
        atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for atom in mol.GetAtoms()
    )
    return centres and canonical(mirror(mol)) == canonical(mol)


def stereoisomers(smiles):
    """Returns the canonical isomeric SMILES of each stereoisomer of
    `smiles`."""
    enumerator = StereoisomerEnumerator(Chem.MolFromSmiles(smiles))
    found = set()
    while (isomer := enumerator.next()) is not None:
        found.add(canonical(isomer))
    return found


def random_smiles(smiles):
    """Returns a SMILES of the same molecule in a random atom order, with
    Kekule bonds."""
    mol = Chem.MolFromSmiles(smiles)
    order = list(range(mol.GetNumAtoms()))
    random.shuffle(order)
    mol = Chem.RenumberAtoms(mol, order)
    return Chem.MolToSmiles(mol, canonical=False)


print(f"# RDKit {rdkit.__version__}")
for family, smiles in FAMILIES.items():
    isomers = sorted(stereoisomers(smiles))
    for i, a in enumerate(isomers):
        print(f"meso\t{family}\t{a}\t{str(is_meso(a)).lower()}")
        again = random_smiles(a)
        print(f"pair\t{family}\t{a}\t{again}\t{relation(a, again)}")
        for b in isomers[i + 1:]:
            print(f"pair\t{family}\t{a}\t{b}\t{relation(a, b)}")
for name, a, b in CONSTITUTIONAL + UNRELATED + STATED:
    print(f"pair\t{name}\t{a}\t{b}\t{relation(a, b)}")
for name, smiles in MESO:
    print(f"meso\t{name}\t{smiles}\t{str(is_meso(smiles)).lower()}")
