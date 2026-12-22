"""Writes the number of unique substructure matches that RDKit finds for
each pattern in each molecule, as tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/parse/tests/data/smarts_rdkit.py \
        > crates/parse/tests/data/smarts_rdkit.tsv

The columns are: SMARTS, SMILES, the number of unique matches, and
whether stereo is tested ("stereo" or "-"). The test smarts_rdkit.rs
compares mm-query with this file.
"""
import rdkit
from rdkit import Chem

MOLECULES = {
    "ethanol": "CCO",
    "acetic acid": "CC(=O)O",
    "acetate": "CC(=O)[O-]",
    "glycerol": "OCC(O)CO",
    "isobutane": "CC(C)C",
    "neopentane": "CC(C)(C)C",
    "acetone": "CC(=O)C",
    "ethyl acetate": "CCOC(=O)C",
    "acetamide": "CC(N)=O",
    "triethylamine": "CCN(CC)CC",
    "methylammonium": "C[NH3+]",
    "acetonitrile": "CC#N",
    "but-2-yne": "CC#CC",
    "butadiene": "C=CC=C",
    "benzene": "c1ccccc1",
    "toluene": "Cc1ccccc1",
    "phenol": "Oc1ccccc1",
    "benzoic acid": "OC(=O)c1ccccc1",
    "aniline": "Nc1ccccc1",
    "nitrobenzene": "[O-][N+](=O)c1ccccc1",
    "chlorobenzene": "Clc1ccccc1",
    "naphthalene": "c1ccc2ccccc2c1",
    "biphenyl": "c1ccc(cc1)c1ccccc1",
    "pyridine": "c1ccncc1",
    "pyrrole": "c1cc[nH]c1",
    "furan": "c1ccoc1",
    "thiophene": "c1ccsc1",
    "imidazole": "c1cnc[nH]1",
    "indole": "c1ccc2[nH]ccc2c1",
    "purine": "c1ncc2[nH]cnc2n1",
    "caffeine": "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "cyclohexane": "C1CCCCC1",
    "cyclopropane": "C1CC1",
    "methylcyclopropane": "CC1CC1",
    "decalin": "C1CCC2CCCCC2C1",
    "norbornane": "C1CC2CCC1C2",
    "spiro[4.4]nonane": "C1CCC2(C1)CCCC2",
    "cyclohexene": "C1=CCCCC1",
    "tetrahydrofuran": "C1CCOC1",
    "glycine": "NCC(=O)O",
    "alanine": "N[C@@H](C)C(=O)O",
    "serine": "N[C@@H](CO)C(=O)O",
    "ala-gly": "N[C@@H](C)C(=O)NCC(=O)O",
    "aspirin": "CC(=O)Oc1ccccc1C(=O)O",
    "ibuprofen": "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
    "paracetamol": "CC(=O)Nc1ccc(O)cc1",
    "dimethyl sulfoxide": "CS(C)=O",
    "methanesulfonamide": "CS(N)(=O)=O",
    "trifluoroacetic acid": "OC(=O)C(F)(F)F",
    "deuterated methane": "[2H]C([2H])([2H])[2H]",
    "c13 ethanol": "[13CH3]CO",
    "methanol with hydrogens": "[H]C([H])([H])O[H]",
    "sodium chloride": "[Na+].[Cl-]",
    "ethylene glycol": "OCCO",
    "acetaldehyde": "CC=O",
    "formaldehyde": "C=O",
    "urea": "NC(N)=O",
    "guanidine": "NC(N)=N",
    "trans-2-butene": "C/C=C/C",
    "cis-2-butene": "C/C=C\\C",
    "difluoroethene trans": "F/C=C/F",
    "difluoroethene cis": "F/C=C\\F",
    "l-alanine reordered": "OC(=O)[C@@H](N)C",
    "d-alanine": "N[C@H](C)C(=O)O",
    "cholesterol": "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
    "adenine": "Nc1ncnc2[nH]cnc12",
    "2-pyridone": "O=c1cccc[nH]1",
    "cyclopentadiene": "C1=CCC=C1",
    "azulene": "c1ccc2cccc2cc1",
    "acetylene": "C#C",
    "ethene": "C=C",
    "carbon dioxide": "O=C=O",
    "zinc acetate": "CC(=O)[O-].CC(=O)[O-].[Zn+2]",
    "selenophene": "c1cc[se]c1",
    "tellurophene": "C1=C[Te]C=C1",
    # Molecules with wildcard atoms.
    "methyl with a wildcard": "*C",
    "methyl with a labelled wildcard": "[1*]C",
    "phenyl with a wildcard": "*c1ccccc1",
    "phenylene with two labels": "[1*]c1ccc([2*])cc1",
    "ring with a wildcard": "*1CCCCC1",
    "carbonyl with two wildcards": "*C(*)=O",
    "amine with a wildcard": "*N",
    "wildcard with hydrogens": "[*H2]C",
    "wildcard ions": "[*+]C.[*-]",
    "alanine residue with wildcards": "*N[C@@H](C)C(*)=O",
}

PATTERNS = [
    "C", "c", "[#6]", "*", "a", "A", "[C,N]", "[c,n]", "[!C]", "[!#6]",
    "O", "[OH]", "[OX2H]", "[OX2H][CX4]", "[OX2H]c", "[OX1]", "[O-]", "[#8;H0]",
    "[CH3]", "[CH2]", "[CH]", "[CH0]", "[CX4]", "[CX3]=O", "[CX3](=O)[OX2H1]",
    "[CX3](=O)[O;H1,-1]", "C(=O)O", "C=O", "[#6]=[#8]", "[#6]~[#8]", "C-O", "C~O",
    "[NX3;H2]", "[NX3;H2,H1;!$(NC=O)]", "[N;R]", "[n]", "[nH]", "[n;H0]",
    "N", "[N+]", "[+]", "[-]", "[+,-]", "[NX3][CX3]=[OX1]", "[$(C=O)]", "[$(C=O)O]",
    "[$([OH]C=O)]", "[C;$(C(=O)[OH])]", "[$(c1ccccc1)]", "[c;$(c[OH])]",
    "[R]", "[R0]", "[R1]", "[R2]", "[r5]", "[r6]", "[r3]", "[x2]", "[x3]", "[!R]",
    "[D1]", "[D2]", "[D3]", "[D4]", "[X1]", "[X2]", "[X3]", "[X4]",
    "[v4]", "[v3]", "[v2]", "[H1]", "[H2]", "[H3]", "[h3]", "[h1]", "[#1]", "[H]",
    "[2H]", "[13C]", "[13#6]", "[12C]",
    "c1ccccc1", "C1CCCCC1", "c1ccncc1", "c1ccc2ccccc2c1", "C1CC1", "*1**1", "*1****1",
    "[r6]~[r6]", "[R2]~[R2]", "c:c", "c-c", "c=c", "c~c", "C=C", "C#C", "C#N", "*#*",
    "c@c", "C@C", "*@*", "*!@*", "[!R]-[R]", "C!=C", "[C,c]~[C,c]",
    "CC", "CCC", "CCO", "CC(C)C", "C(C)(C)(C)C", "CC(=O)C", "OCCO", "O.O", "C.O",
    "[OH].[OH]", "[Cl-].[Na+]",
    "[^3]", "[^2]", "[^1]", "[C^3]", "[N^2]", "[O^2]",
    "[S](=O)(=O)", "[SX4](=O)(=O)N", "S=O", "[#7;a]", "[#7;A]", "[#16]",
    "[F,Cl,Br,I]", "C(F)(F)F", "[CX4](F)(F)F",
    "[N;!H0]", "[N,O;!H0]", "[!#1;!#6]", "[a;!c]", "[a&R1]", "[c&H1]", "[c;H0]",
    "[C&!R&X4]", "[#6;X3;R]", "[$([#6]=[#8]);!R]",
    "N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O", "C/C=C/C", "C/C=C\\C", "F/C=C/F", "F/C=C\\F",
    "[C@@H]", "[C@H](N)(C)C",
    "O=c", "[#8]=[#6;a]", "c(=O)", "C=CC=C",
    # Elements that mini-mol does not support match no atom.
    "[#43]", "[Ho]", "[C,Ho]", "[!#43;O]",
    # A two-letter symbol that starts with Z is an element.
    "[Zn]", "[Zn+2]", "[Zn,Fe]",
    # An uppercase symbol outside the organic subset is the element only.
    "[Se]", "[se]", "[Te]", "[As]", "[Se,Te;R]", "[Se;A]", "[#34;a]",
    # The atomic number 0 is a wildcard atom of the molecule.
    "[#0]", "[!#0]", "[*;!#0]", "[#0,#6]", "[C,#0]", "[1*]", "[1#0]", "[2#0]",
    "[#0;D1]", "[#0;R]", "[#0;H0]", "[#0;H2]", "[#0;X1]", "[#0;v1]", "[#0;+0]",
    "[#0;+]", "[#0]~*", "[#0]-c", "[#0]C", "[#0]~[#0]", "[$([#0])]",
    "[$(*[#0])]", "[z1]", "[z2]", "[#6;z1]",
]

CHIRAL = [
    ("N[C@@H](C)C(=O)O", "alanine"),
    ("N[C@@H](C)C(=O)O", "d-alanine"),
    ("N[C@@H](C)C(=O)O", "l-alanine reordered"),
    ("N[C@H](C)C(=O)O", "l-alanine reordered"),
    ("N[C@@H](C)C(=O)O", "glycine"),
    ("N[C@@H](C)C(=O)O", "ala-gly"),
    ("N[C@@H](CO)C(=O)O", "serine"),
    ("[C@@H](N)(C)C(=O)O", "alanine"),
    ("[C@H](N)(C)C(=O)O", "alanine"),
    ("C/C=C/C", "trans-2-butene"),
    ("C/C=C/C", "cis-2-butene"),
    ("C/C=C\\C", "cis-2-butene"),
    ("F/C=C/F", "difluoroethene trans"),
    ("F/C=C/F", "difluoroethene cis"),
    ("F/C=C\\F", "difluoroethene cis"),
    ("C/C=C/C", "butadiene"),
    ("[#0]N[C@@H](C)C([#0])=O", "alanine residue with wildcards"),
    ("[#0]N[C@H](C)C([#0])=O", "alanine residue with wildcards"),
    ("*N[C@@H](C)C(*)=O", "alanine"),
]

def count(pattern, smiles, chiral=False):
    p = Chem.MolFromSmarts(pattern)
    # Keep hydrogen atoms, as mm-query does. RDKit removes them by default.
    params = Chem.SmilesParserParams()
    params.removeHs = False
    m = Chem.MolFromSmiles(smiles, params)
    return len(m.GetSubstructMatches(p, uniquify=True, useChirality=chiral, maxMatches=100000))

print(f"# RDKit {rdkit.__version__}. Generated by smarts_rdkit.py.")
for name, smiles in MOLECULES.items():
    for pattern in PATTERNS:
        print(f"{pattern}\t{smiles}\t{count(pattern, smiles)}\t-")
for pattern, name in CHIRAL:
    smiles = MOLECULES[name]
    print(f"{pattern}\t{smiles}\t{count(pattern, smiles, True)}\tstereo")
