"""Writes an SDF file of molecules in three forms, for the test molfile_rdkit.rs
of the Molfile reader.

Run from the repository root:

    uv run --with rdkit python -I crates/parse/tests/data/molfile_rdkit.py \
        > crates/parse/tests/data/molfile_rdkit.sdf

For each molecule there are up to three records, each with a Molfile that
RDKit writes:

- `none`: no coordinates. Every coordinate is zero.
- `2d`: 2D coordinates from Compute2DCoords, with the wedges of
  WedgeMolBonds.
- `3d`: 3D coordinates from EmbedMolecule (ETKDG, with a fixed seed),
  with every hydrogen as an atom. A molecule that RDKit cannot embed has
  no 3D record.

The comment line of each record gives the RDKit version. The data fields
of each record are:

- `kind`: `none`, `2d` or `3d`.
- `smiles`: the source SMILES.
- `rdkit`: the SMILES of the molecule that RDKit reads back from the
  record, with the stereo that RDKit perceives. Hydrogen atoms are
  removed.
- `hydrogens`: for each atom of the record, in order, the number of
  hydrogens that RDKit gives it when it reads the record back
  (GetTotalNumHs, without neighbouring hydrogen atoms).

RDKit uses the stereo perception that is not the legacy one, as in the
other reference scripts.
"""
import rdkit
from rdkit import Chem
from rdkit.Chem import AllChem, rdDepictor
from rdkit.Chem.rdEnumerateStereoisomers import StereoisomerEnumerator

Chem.SetUseLegacyStereoPerception(False)

MOLECULES = [
    # Small molecules, functional groups, charges and isotopes.
    "CCO", "CC(=O)O", "CC(=O)[O-]", "OCC(O)CO", "CC(C)(C)C", "CC(=O)C",
    "CCOC(=O)C", "CC(N)=O", "CCN(CC)CC", "C[NH3+]", "CC#N", "C=CC=C",
    "CS(C)=O", "CS(N)(=O)=O", "OC(=O)C(F)(F)F", "[2H]C([2H])([2H])[2H]",
    "[13CH3]CO", "[Na+].[Cl-]", "NC(N)=O", "NC(N)=N", "C#C", "O=C=O",
    "CC(Cl)Br", "C[N+](=O)[O-]", "C[S+](C)C", "CP(C)C", "C[N+](C)(C)C",
    "CC=NO", "CN=C=O", "CC=C=CC", "OB(O)c1ccccc1", "C[Si](C)(C)Cl",
    "O=P(O)(O)O", "COP(=O)(OC)OC", "CSSC", "[O-][n+]1ccccc1",
    "C[n+]1ccccc1", "[NH4+].[Cl-]", "[K+].[OH-]", "CCO.O", "[OH3+]",
    "[CH3-]", "[BH4-].[Na+]", "[Cu+2].[O-]S(=O)(=O)[O-]", "[Fe+2]",
    "[18OH2]", "[13CH3]C#[15N]", "C[Se]C", "Br[Mg]C", "[Li]CCCC",
    # Aromatic rings.
    "c1ccccc1", "Cc1ccccc1", "Oc1ccccc1", "Nc1ccccc1",
    "[O-][N+](=O)c1ccccc1", "c1ccc2ccccc2c1", "c1ccncc1", "c1cc[nH]c1",
    "c1ccoc1", "c1ccsc1", "c1cnc[nH]1", "c1ccc2[nH]ccc2c1",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "O=c1cccc[nH]1", "c1nn[nH]n1",
    "c1ccc2c(c1)[nH]c1ccccc12", "C1=CC=CC=CC=C1", "[cH-]1cccc1",
    "Nc1ncnc2[nH]cnc12", "Cc1c[nH]c(=O)[nH]c1=O",
    # Rings and cages.
    "C1CCCCC1", "C1CC1", "C1CC2CCC1C2", "C12C3C4C1C5C2C3C45",
    "C1CN2CCC1CC2", "C1CC2CC3CC1CC(C2)C3", "C1=CCCCCCC1", "CN1CC1",
    "C1CCC2(CC1)OCCO2",
    # Drugs and natural products.
    "CC(=O)Oc1ccccc1C(=O)O", "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
    "CC(=O)Nc1ccc(O)cc1", "CN1CCC[C@H]1c1cccnc1",
    "C[C@H](N)Cc1ccccc1", "CN[C@@H](C)Cc1ccccc1",
    "CC(C)NC[C@H](O)COc1cccc2ccccc12",
    "CCN(CC)C(=O)[C@H]1C=C2c3cccc4[nH]cc(c34)C[C@@H]2N(C)C1",
    "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5",
    "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O", "CC1=CC[C@@H](CC1)C(C)=C",
    "CC(C)=CCC/C(C)=C/CO", "CC(C)=CCC/C(C)=C\\CO", "C/C=C/C(=O)O",
    "C/C=C\\C(=O)O", "OC(=O)/C=C/C(=O)O", "OC(=O)/C=C\\C(=O)O",
    "c1ccc(cc1)/C=C/c1ccccc1", "c1ccc(cc1)/C=C\\c1ccccc1",
    "CC1=C(/C=C/C(C)=C/C=C/C(C)=C/C=O)C(C)(C)CCC1",
    "CCCCC/C=C\\C/C=C\\CCCCCCCC(=O)O",
    "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    "OC[C@@H](O)[C@@H](O)[C@H](O)[C@H](O)C=O",
    "OC[C@H]1O[C@@](CO)(O[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@@H](O)[C@@H]1O",
    "C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@@]43C)[C@@H]1CC[C@@H]2O",
    "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
    "C[C@]12CC[C@H]3c4ccc(O)cc4CC[C@H]3[C@@H]1CC[C@@H]2O",
    "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O",
    "CC(=O)N[C@@H](CS)C(=O)O", "N[C@@H](CSSC[C@H](N)C(=O)O)C(=O)O",
    "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O", "N[C@@H](CCCNC(=N)N)C(=O)O",
    "C[C@@H](O)[C@H](N)C(=O)O", "CC[C@H](C)[C@H](N)C(=O)O",
    "COC(=O)[C@@H](Cc1ccccc1)NC(=O)[C@@H](N)CC(=O)O",
    "O=C1O[C@H]([C@@H](O)CO)C(O)=C1O",
    "Cc1cc2nc3c(=O)[nH]c(=O)nc-3n(C[C@H](O)[C@H](O)[C@H](O)CO)c2cc1C",
    "NC(=O)c1ccc[n+]([C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c1",
    "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O",
    "Nc1ccn([C@H]2C[C@H](O)[C@@H](CO)O2)c(=O)n1",
    "CC(C)C[C@H](NC(=O)[C@@H](Cc1ccccc1)NC(=O)c1cnccn1)B(O)O",
    "COc1cc2c(cc1OC)C(=O)[C@@H](CC1CCN(Cc3ccccc3)CC1)C2",
    "C[C@@H]1CC[C@H]2C[C@@H]1C2(C)C", "CC1=CC[C@H]2C[C@@H]1C2(C)C",
    "C[C@@]12CC[C@@H](C1)C(C)(C)C2=O",
    "O=C1N[C@@H](Cc2ccccc2)C(=O)N[C@H]1Cc1ccccc1",
    # Stereo that needs care.
    "C[S@](=O)CC", "C[S@@](=O)c1ccccc1", "C[P@](=O)(OC)c1ccccc1",
    "C[N@@+](CC)(CCC)c1ccccc1", "C[C@H]1CN1C", "C[C@@H]([2H])O",
    "[2H][C@@H](C)C(=O)O", "C/C=C/[C@@H](O)Cl", "C/C=C\\[C@@H](O)Cl",
    "Cl/C(Br)=C/F", "Cl/C(Br)=C\\F", "C/C(Cl)=C(/C)Cl", "C/C=N/O",
    "C/C=N\\O", "C[C@H](O)/C=C/[C@@H](C)O", "C[C@H](O)/C=C/[C@H](C)O",
    "OC[C@@H]1C[C@H]1CO", "OC[C@@H]1C[C@@H]1CO",
    "C[C@]1(O)CC[C@](C)(O)CC1", "C[C@]1(O)CC[C@@](C)(O)CC1",
    "N[C@@H]1CC[C@H](CC1)C(=O)O", "N[C@H]1CC[C@H](CC1)C(=O)O",
    "C[C@H]1CCCC[C@@H]1C", "C[C@H]1CCCC[C@H]1C",
    "c1ccc(cc1)[C@H](O)[C@@H](O)c1ccccc1",
    "c1ccc(cc1)[C@H](O)[C@H](O)c1ccccc1", "O=C(O)[C@H]1C[C@@H](O)CN1",
    "C1C[C@H]2CC[C@@H]1C2", "C[C@H]1C[C@@H]2CC[C@H]1C2",
    "C[C@H]1CC/C=C/CCC1", "C1CCC/C=C/CCC1", "C1CCC/C=C\\CCC1",
    "C[C@H](O)CN1CCC(C)CC1", "CC1CCC(=CC(=O)O)CC1",
    "C[C@H]1CC/C(=C/C(=O)O)CC1", "F[C@H]1[C@@H](F)[C@H](F)[C@@H](F)[C@H](F)[C@@H]1F",
    # Molecules with stereo left unspecified.
    "CC(O)CC", "CC=CC", "CC(Cl)C=CC",
]

# Families of stereoisomers. Each isomer is a molecule of its own.
FAMILIES = [
    "OC(=O)C(O)C(O)C(=O)O",
    "OC1C(O)C(O)C(O)C(O)C1O",
    "CC1CCC(C)CC1",
    "CC=CC=CC",
    "OC(=O)C(O)C(O)C(O)C(=O)O",
    "CC(O)C(O)C(O)C",
    "CC1C(C)C1C",
]

SEED = 0xF00D


def isomers(smiles):
    enumerator = StereoisomerEnumerator(Chem.MolFromSmiles(smiles))
    found = set()
    while (isomer := enumerator.next()) is not None:
        found.add(Chem.MolToSmiles(isomer))
    return sorted(found)


def record(mol, kind, smiles):
    block = Chem.MolToMolBlock(mol)
    lines = block.split("\n")
    lines[2] = f"RDKit {rdkit.__version__}. Generated by molfile_rdkit.py."
    block = "\n".join(lines)
    back = Chem.MolFromMolBlock(block, removeHs=False)
    if back is None:
        return None
    hydrogens = ",".join(str(atom.GetTotalNumHs()) for atom in back.GetAtoms())
    read = Chem.MolToSmiles(Chem.RemoveHs(back, sanitize=False))
    fields = [("kind", kind), ("smiles", smiles), ("rdkit", read), ("hydrogens", hydrogens)]
    data = "".join(f"> <{name}>\n{value}\n\n" for name, value in fields)
    return f"{block}{data}$$$$\n"


def records(smiles):
    mol = Chem.MolFromSmiles(smiles)
    out = []

    flat = Chem.Mol(mol)
    flat.RemoveAllConformers()
    conformer = Chem.Conformer(flat.GetNumAtoms())
    conformer.Set3D(False)
    flat.AddConformer(conformer)
    out.append(record(flat, "none", smiles))

    drawn = Chem.Mol(mol)
    rdDepictor.Compute2DCoords(drawn)
    Chem.WedgeMolBonds(drawn, drawn.GetConformer())
    out.append(record(drawn, "2d", smiles))

    space = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    if AllChem.EmbedMolecule(space, params) == 0:
        out.append(record(space, "3d", smiles))
    return [r for r in out if r is not None]


molecules = list(MOLECULES)
for family in FAMILIES:
    molecules.extend(isomers(family))

seen = set()
for smiles in molecules:
    if smiles in seen:
        continue
    seen.add(smiles)
    for text in records(smiles):
        print(text, end="")
