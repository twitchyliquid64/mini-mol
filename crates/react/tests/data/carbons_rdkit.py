"""Writes an independent classification of each carbon atom, made from the
RDKit graph, and the bridgehead and spiro atoms of RDKit, as tab-separated
values.

Run from the repository root:

    uv run --with rdkit python -I crates/react/tests/data/carbons_rdkit.py \
        > crates/react/tests/data/carbons_rdkit.tsv

The first line is a comment with the RDKit version. Each other line is one
molecule, with five fields:

1. The name.
2. The SMILES.
3. The class of each carbon, separated by spaces. An item is the position
   of the atom in the SMILES, from 0, a colon and a code. The code is Y for
   a carbon with a triple bond, A for an aromatic carbon, H for a carbon
   with a double bond to an atom that is not carbon, V for a carbon with a
   double bond to carbon, and S for a carbon with single bonds only. After
   S come the number of carbon neighbours (4 at most) and the letters of
   the groups on the neighbours: a (allylic), b (benzylic), p
   (propargylic), c (alpha to C=O) and h (alpha to a heteroatom with a lone
   pair).
4. The bridgehead atoms of rdMolDescriptors.CalcNumBridgeheadAtoms that
   are carbons with single bonds only, by position, separated by spaces.
5. The spiro atoms of rdMolDescriptors.CalcNumSpiroAtoms, by position.

The test carbons_rdkit.rs compares mm-react with this file.

The classification is written here from the definitions in the docs of
mm_react::carbons. It uses only the RDKit graph: RDKit's aromaticity, its
bond orders and its valences. It does not follow the code of mm-react.

The molecules are those of crates/descriptors/tests/data/descriptors_rdkit.py,
then the cases below: bridged, fused and spiro ring systems, cages, the
skeletons of natural products, and textbook examples of each group on a
neighbour. The SMILES are read with their explicit hydrogen atoms, so that
the positions are those of mini-mol.
"""
import ast
import pathlib

import rdkit
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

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
    # Bridged ring systems.
    "norbornane": "C1CC2CCC1C2",
    "norbornene": "C1=CC2CCC1C2",
    "norbornadiene": "C1=CC2C=CC1C2",
    "7-oxanorbornane": "C1CC2CCC1O2",
    "bicyclo[1.1.1]pentane": "C1C2CC1C2",
    "bicyclo[2.1.1]hexane": "C1CC2CC1C2",
    "bicyclo[3.2.1]octane": "C1CC2CCC(C1)C2",
    "bicyclo[3.3.1]nonane": "C1CC2CCCC(C1)C2",
    "bicyclo[3.3.3]undecane": "C12CCCC(CCC1)CCC2",
    "bicyclo[4.4.1]undecane": "C1CCC2CCCCC(C1)C2",
    "bicyclo[2.2.2]oct-2-ene": "C1=CC2CCC1CC2",
    "bicyclo[1.1.0]butane": "C1C2C1C2",
    "tricyclo[3.3.1.1]decanone (adamantanone)": "O=C1C2CC3CC(C2)CC1C3",
    "1-adamantanol": "OC12CC3CC(CC(C3)C1)C2",
    "camphor": "CC1(C)C2CCC1(C)C(=O)C2",
    "borneol": "CC1(C)C2CCC1(C)C(O)C2",
    "alpha-pinene": "CC1=CCC2CC1C2(C)C",
    "beta-pinene": "C=C1CCC2CC1C2(C)C",
    "camphene": "CC1(C)C2CCC(C2)C1=C",
    "1,8-cineole": "CC12CCC(CC1)C(C)(C)O2",
    "tropine": "CN1C2CCC1CC(O)C2",
    "cocaine": "COC(=O)C1C(OC(=O)c2ccccc2)CC2CCC1N2C",
    "atropine": "CN1C2CCC1CC(C2)OC(=O)C(CO)c1ccccc1",
    "scopolamine": "CN1C2CC(OC(=O)C(CO)c3ccccc3)CC1C1OC12",
    "epibatidine": "Clc1ccc(cn1)C1CC2CCC1N2",
    "quinine": "COc1ccc2nccc(C(O)C3CC4CCN3CC4C=C)c2c1",
    "morphine": "CN1CCC23C4Oc5c3c(CC1C2C=CC4O)ccc5O",
    "codeine": "CN1CCC23C4Oc5c3c(CC1C2C=CC4O)ccc5OC",
    "naloxone": "C=CCN1CCC23C4Oc5c3c(CC1(O)C2CCC4=O)ccc5O",
    "strychnine": "O=C1CC2OCC=C3CN4CCC56C4CC3C2C6N1c1ccccc15",
    "sparteine": "C1CCN2CC3CC(C2C1)CN1CCCCC13",
    "cytisine": "O=c1cccc2n1CC1CNCC2C1",
    "caryophyllene": "CC1=CCCC(=C)C2CC(C)(C)C2CC1",
    "tricyclo[4.4.0.0(3,8)]decane (twistane)": "C1CC2CC3CCC2CC13",
    "triquinacene": "C1=CC2C=CC3C=CC1C23",
    "hexamethylenetetramine methyl": "C[N+]12CN3CN(CN(C3)C1)C2",
    "DABCO salt": "C1C[NH+]2CCN1CC2",
    # Fused ring systems: no bridgehead.
    "decalin": "C1CCC2CCCCC2C1",
    "hydrindane": "C1CCC2CCCC2C1",
    "bicyclo[3.3.0]octane": "C1CC2CCCC2C1",
    "bicyclo[4.2.0]octane": "C1CCC2CCC2C1",
    "bicyclo[2.2.0]hexane": "C1CC2CCC12",
    "perhydroanthracene": "C1CCC2CC3CCCCC3CC2C1",
    "perhydrophenalene": "C1CC2CCCC3CCCC(C1)C23",
    "cholestane": "CC(C)CCCC(C)C1CCC2C3CCC4CCCCC4(C)C3CCC12C",
    "cholesterol": "CC(C)CCCC(C)C1CCC2C3CC=C4CC(O)CCC4(C)C3CCC12C",
    "testosterone": "CC12CCC3C(CCC4=CC(=O)CCC34C)C1CCC2O",
    "estradiol": "CC12CCC3c4ccc(O)cc4CCC3C1CCC2O",
    "triquinane": "C1CC2CCC3CCC1C23",
    # Spiro ring systems: no bridgehead.
    "spiro[2.2]pentane": "C1CC12CC2",
    "spiro[4.4]nonane": "C1CCC2(C1)CCCC2",
    "spiro[4.5]decane": "C1CCC2(CC1)CCCC2",
    "spiro[5.5]undecane": "C1CCC2(CC1)CCCCC2",
    "dispiro[4.1.4.1]dodecane": "C1CCC2(C1)CC1(CCCC1)C2",
    "spiro bicyclic": "C1CC2CCC1C21CCCC1",
    "griseofulvin": "COC1=CC(=O)CC(C)C12Oc1c(Cl)c(OC)cc(OC)c1C2=O",
    "spironolactone": "CC(=O)SC1CC2=CC(=O)CCC2(C)C2CCC3(C)C(CCC34CCC(=O)O4)C12",
    "fenestrane": "C1CC2CCC3CCC4CCC1C234",
    "paddlane-like spiro ketal": "C1CCOC2(C1)CCCCO2",
    # Textbook examples of the groups on a neighbour.
    "propene": "CC=C",
    "1-butene": "C=CCC",
    "cyclohexene": "C1=CCCCC1",
    "toluene": "Cc1ccccc1",
    "ethylbenzene": "CCc1ccccc1",
    "diphenylmethane": "c1ccc(cc1)Cc1ccccc1",
    "allylbenzene": "C=CCc1ccccc1",
    "1-butyne": "C#CCC",
    "2-butyne": "CC#CC",
    "propargyl alcohol": "C#CCO",
    "propargyl bromide": "C#CCBr",
    "acetonitrile": "CC#N",
    "propionitrile": "CCC#N",
    "malononitrile": "N#CCC#N",
    "methyl isocyanide": "C[N+]#[C-]",
    "acetaldehyde": "CC=O",
    "butanone": "CCC(C)=O",
    "acetylacetone": "CC(=O)CC(C)=O",
    "diethyl malonate": "CCOC(=O)CC(=O)OCC",
    "propanoyl chloride": "CCC(Cl)=O",
    "N,N-dimethylacetamide": "CC(=O)N(C)C",
    "thioacetone": "CC(C)=S",
    "acetone imine": "CC(C)=N",
    "acetone oxime": "CC(C)=NO",
    "dimethyl sulfoxide": "CS(C)=O",
    "dimethyl sulfone": "CS(C)(=O)=O",
    "dimethyl sulfide": "CSC",
    "trimethylsulfonium": "C[S+](C)C",
    "tetramethylammonium": "C[N+](C)(C)C",
    "trimethylamine": "CN(C)C",
    "trimethylamine oxide": "C[N+](C)(C)[O-]",
    "nitromethane": "C[N+](=O)[O-]",
    "trimethyl phosphate": "COP(=O)(OC)OC",
    "trimethylphosphine": "CP(C)C",
    "trimethylphosphine oxide": "CP(C)(C)=O",
    "tetramethylphosphonium": "C[P+](C)(C)C",
    "trimethylborane": "CB(C)C",
    "tetramethylsilane": "C[Si](C)(C)C",
    "tetramethylstannane": "C[Sn](C)(C)C",
    "methyllithium": "[Li]C",
    "methylmagnesium bromide": "C[Mg]Br",
    "dimethylzinc": "C[Zn]C",
    "dimethyl selenide": "C[Se]C",
    "methyl iodide": "CI",
    "methylene chloride": "ClCCl",
    "tert-butyl chloride": "CC(C)(C)Cl",
    "neopentyl bromide": "CC(C)(C)CBr",
    "benzyl chloride": "ClCc1ccccc1",
    "allyl bromide": "C=CCBr",
    "2-cyclohexenone": "O=C1CCCC=C1",
    "mesityl oxide": "CC(C)=CC(C)=O",
    "methyl vinyl ether": "COC=C",
    "enamine": "CN(C)C(C)=C",
    "ethyl vinyl sulfide": "CCSC=C",
    "methoxide": "C[O-]",
    "ethoxide": "CC[O-]",
    "methylammonium": "C[NH3+]",
    "methyl carbocation": "[CH3+]",
    "tert-butyl cation": "C[C+](C)C",
    "isopropyl anion": "C[CH-]C",
    "methyl radical": "[CH3]",
    "carbene": "[CH2]",
    "cyclopentadienyl anion": "[cH-]1cccc1",
    "tropylium": "c1cc[cH+]ccc1",
    "cyclopropenyl cation": "C1=C[CH+]1",
    "allyl cation": "C=C[CH2+]",
    "benzyl anion": "[CH2-]c1ccccc1",
    "ketene dimethyl": "CC(C)=C=O",
    "allene": "C=C=C",
    "carbon dioxide": "O=C=O",
    "carbon disulfide": "S=C=S",
    "phosgene": "ClC(Cl)=O",
    "urea": "NC(N)=O",
    "dimethyl carbonate": "COC(=O)OC",
    "methyl isocyanate": "CN=C=O",
    "methyl isothiocyanate": "CN=C=S",
    "2-methylpyridine": "Cc1ccccn1",
    "3-methylthiophene": "Cc1ccsc1",
    "N-methylpyrrole": "Cn1cccc1",
    "N-methylpyridinium": "C[n+]1ccccc1",
    "2-methylfuran": "Cc1ccco1",
    "N-methylimidazole": "Cn1ccnc1",
    "1-methylnaphthalene": "Cc1cccc2ccccc12",
    "4-methyl-2-pyridone": "Cc1cc[nH]c(=O)c1",
    "methylcyclopentadiene": "CC1=CC=CC1",
    "5-methylcyclopentadiene": "CC1C=CC=C1",
    "methylcyclooctatetraene": "CC1=CC=CC=CC=C1",
    "methylazulene": "Cc1ccc2cccccc12",
    "2-methyltropone": "CC1=CC=CC=CC1=O",
    "methylbenzoquinone": "CC1=CC(=O)C=CC1=O",
    "squaric acid dimethyl ester": "COC1=C(OC)C(=O)C1=O",
    "fluorene 9-methyl": "CC1c2ccccc2-c2ccccc12",
    "indane": "C1Cc2ccccc2C1",
    "phenylacetylene methyl": "CC#Cc1ccccc1",
    "ethynylbenzyl": "C#Cc1ccc(CC)cc1",
    "acrylonitrile": "C=CC#N",
    "hex-2-yne": "CCCC#CC",
    "hexa-1,4-diyne": "C#CCC#CC",
    "pargyline": "C#CCN(C)Cc1ccccc1",
    "selegiline": "C#CCN(C)C(C)Cc1ccccc1",
    "rasagiline": "C#CCNC1CCc2ccccc21",
    "terbinafine": "CN(C/C=C/C#CC(C)(C)C)Cc1cccc2ccccc12",
    "norethindrone": "C#CC1(O)CCC2C3CCC4=CC(=O)CCC4C3CCC21C",
    "methacrylate": "COC(=O)C(C)=C",
    "dimethylamino propyne": "CN(C)CC#C",
    "ethyl diazoacetate": "CCOC(=O)C=[N+]=[N-]",
    "diazomethane": "C=[N+]=[N-]",
    "methyl azide": "CN=[N+]=[N-]",
    "nitrosomethane": "CN=O",
    "methylhydrazine": "CNN",
    "methanethiol": "CS",
    "methanesulfonyl chloride": "CS(Cl)(=O)=O",
    "methyl triflate": "COS(=O)(=O)C(F)(F)F",
    "trifluoromethylbenzene": "FC(F)(F)c1ccccc1",
    "hexafluoroethane": "FC(F)(F)C(F)(F)F",
    "tert-butyllithium": "CC(C)(C)[Li]",
    "trimethylaluminium": "C[Al](C)C",
    "methylpalladium": "C[Pd]Cl",
    "iodobenzene diacetate methyl": "CC(=O)OI(OC(C)=O)c1ccccc1",
    "dimethyl ether boron trifluoride": "C[O+](C)[B-](F)(F)F",
}

TRIPLE = Chem.BondType.TRIPLE
DOUBLE = Chem.BondType.DOUBLE
TABLE = Chem.GetPeriodicTable()

# Elements whose bonds to carbon are bonds to a metal: groups 1, 2 and 13
# from aluminium, the metals of groups 14 and 15, and the d and f blocks.
# An atom of these has no lone pair in the sense of a donor.
METALS = (
    {3, 4, 11, 12, 13, 19, 20, 31, 37, 38, 49, 50, 55, 56, 81, 82, 83, 87, 88}
    | set(range(21, 31))
    | set(range(39, 49))
    | set(range(57, 81))
    | set(range(89, 113))
)


def read(smiles):
    """Reads a SMILES and keeps the explicit hydrogen atoms."""
    params = Chem.SmilesParserParams()
    params.removeHs = False
    return Chem.MolFromSmiles(smiles, params)


def carbon_class(atom):
    """Returns the code of the class of a carbon, or None for another
    element."""
    if atom.GetAtomicNum() != 6:
        return None
    bonds = list(atom.GetBonds())
    if any(bond.GetBondType() == TRIPLE for bond in bonds):
        return "Y"
    if atom.GetIsAromatic():
        return "A"
    doubles = [bond.GetOtherAtom(atom).GetAtomicNum() for bond in bonds if bond.GetBondType() == DOUBLE]
    if any(z != 6 for z in doubles):
        return "H"
    if doubles:
        return "V"
    return "S"


def lone_pairs(atom):
    """Returns the number of lone pairs of an atom: the valence electrons,
    less the charge and the bonds, in pairs."""
    left = TABLE.GetNOuterElecs(atom.GetAtomicNum()) - atom.GetFormalCharge() - atom.GetTotalValence()
    return left // 2


def has_lone_pair_donor(atom):
    """Returns True for an atom other than carbon or hydrogen, not a metal,
    with a lone pair."""
    z = atom.GetAtomicNum()
    return z not in (1, 6) and z not in METALS and lone_pairs(atom) > 0


def neighbour_letter(neighbour):
    """Returns the letter of the group that a neighbour gives a saturated
    carbon, or None."""
    code = carbon_class(neighbour)
    if code is None:
        return "h" if has_lone_pair_donor(neighbour) else None
    if code == "V":
        return "a"
    if code == "A":
        return "b"
    others = [(bond.GetBondType(), bond.GetOtherAtom(neighbour).GetAtomicNum()) for bond in neighbour.GetBonds()]
    if code == "Y" and (TRIPLE, 6) in others:
        return "p"
    if code == "H" and (DOUBLE, 8) in others:
        return "c"
    return None


def code(atom):
    """Returns the full code of a carbon, or None for another element."""
    cls = carbon_class(atom)
    if cls != "S":
        return cls
    neighbours = list(atom.GetNeighbors())
    carbons = min(4, sum(1 for n in neighbours if n.GetAtomicNum() == 6))
    letters = {neighbour_letter(n) for n in neighbours}
    return "S" + str(carbons) + "".join(x for x in "abpch" if x in letters)


print(f"# RDKit {rdkit.__version__}")
molecules = descriptor_molecules()
molecules.update(CASES)
for name, smiles in molecules.items():
    mol = read(smiles)
    codes = [(atom.GetIdx(), code(atom)) for atom in mol.GetAtoms()]
    text = " ".join(f"{i}:{c}" for i, c in codes if c is not None)
    bridgeheads = []
    rdMolDescriptors.CalcNumBridgeheadAtoms(mol, bridgeheads)
    saturated = sorted(i for i in bridgeheads if codes[i][1] is not None and codes[i][1].startswith("S"))
    spiro = []
    rdMolDescriptors.CalcNumSpiroAtoms(mol, spiro)
    print(
        f"{name}\t{smiles}\t{text}\t{' '.join(map(str, saturated))}\t"
        f"{' '.join(map(str, sorted(spiro)))}"
    )
