"""Writes random SMILES and the possible stereo of a set of molecules, as
tab-separated values, for the tests of the canonical SMILES and of
CheckedMolecule::possible_stereo.

Run from the repository root:

    uv run --with rdkit python -I crates/parse/tests/data/canonical_rdkit.py \
        > crates/parse/tests/data/canonical_rdkit.tsv

Each molecule is identified by its RDKit canonical SMILES (the key). There
are two kinds of rows:

- `random`, the key, and one random SMILES of the molecule. There are up
  to ten for each molecule. The test canonical.rs requires one mini-mol
  canonical SMILES for them. A random SMILES that RDKit itself does not
  read back as the key is left out: RDKit 2026.09 writes some
  hexasubstituted cyclohexanes with the wrong ring stereo. A comment row
  counts them.
- `stereo`, the key, the atoms that RDKit's FindPotentialStereo returns
  (indices of the atoms of the key, separated by commas), and the double
  bonds that it returns (each as the indices of its two atoms, "a-b").
"""
import rdkit
from rdkit import Chem
from rdkit.Chem.rdEnumerateStereoisomers import StereoisomerEnumerator

MOLECULES = [
    # Small molecules and functional groups.
    "CCO", "CC(=O)O", "CC(=O)[O-]", "OCC(O)CO", "CC(C)C", "CC(C)(C)C",
    "CC(=O)C", "CCOC(=O)C", "CC(N)=O", "CCN(CC)CC", "C[NH3+]", "CC#N",
    "CC#CC", "C=CC=C", "CS(C)=O", "CS(N)(=O)=O", "OC(=O)C(F)(F)F",
    "[2H]C([2H])([2H])[2H]", "[13CH3]CO", "[Na+].[Cl-]", "OCCO", "CC=O",
    "C=O", "NC(N)=O", "NC(N)=N", "C#C", "C=C", "O=C=O", "CC(C)O",
    "CCC(C)O", "CC(N)C(=O)O", "CC(O)CC(C)O", "CC(Cl)Br", "FC(Cl)Br",
    "C[N+](=O)[O-]", "CN(=O)=O", "C[S+](C)C", "CS(=O)CC", "CP(C)C",
    "CP(CC)c1ccccc1", "C[N+](C)(C)C", "CC[N+](C)(CC)CCC", "C[NH+](CC)CCC",
    "CC=NO", "CC(C)=NO", "CC=NC", "CN=C=O", "CC=C=CC", "CC=C=C(C)C",
    "OB(O)c1ccccc1", "C[Si](C)(C)Cl", "FS(F)(F)(F)(F)F", "O=P(O)(O)O",
    "COP(=O)(OC)OC", "CSSC", "CC(=O)OO", "[O-][n+]1ccccc1",
    "C[n+]1ccccc1", "[NH4+].[Cl-]", "[K+].[OH-]", "O.O.O", "CCO.O",
    "[Fe+2].[cH-]1cccc1.[cH-]1cccc1", "[Cu+2].[O-]S(=O)(=O)[O-]",
    # Aromatic and heteroaromatic rings.
    "c1ccccc1", "Cc1ccccc1", "Oc1ccccc1", "OC(=O)c1ccccc1", "Nc1ccccc1",
    "[O-][N+](=O)c1ccccc1", "Clc1ccccc1", "c1ccc2ccccc2c1",
    "c1ccc(cc1)c1ccccc1", "c1ccncc1", "c1cc[nH]c1", "c1ccoc1", "c1ccsc1",
    "c1cnc[nH]1", "c1ccc2[nH]ccc2c1", "c1ncc2[nH]cnc2n1",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "c1ccc2cc3ccccc3cc2c1",
    "c1ccc2c(c1)ccc1ccccc12", "c1cc2ccc3cccc4ccc(c1)c2c34",
    "c1ccc2cccc2cc1", "O=c1cccc[nH]1", "Oc1ccccn1", "c1cn[nH]c1",
    "c1nn[nH]n1", "c1ncncn1", "c1ccc2ncccc2c1", "c1ccc2occc2c1",
    "c1ccc2sccc2c1", "Cc1ccc(C)cc1", "Cc1cccc(C)c1", "Cc1ccccc1C",
    "Cc1cc(C)cc(C)c1", "CC(C)(C)c1cc(C(C)(C)C)cc(C(C)(C)C)c1",
    "Oc1ccc(O)cc1", "O=C1C=CC(=O)C=C1", "c1ccc2c(c1)[nH]c1ccccc12",
    "C1=CC=CC=CC=C1", "C1=CC=CC1", "C=C1C=CC=CC1", "CC1=CC=CC1",
    "[cH-]1cccc1", "c1cc[cH+]ccc1", "O=c1ccoc2ccccc12",
    "Nc1ncnc2[nH]cnc12", "Nc1nc2[nH]cnc2c(=O)[nH]1",
    "Cc1c[nH]c(=O)[nH]c1=O", "O=c1cc[nH]c(=O)[nH]1",
    # Rings and cages without aromaticity.
    "C1CCCCC1", "C1CC1", "CC1CC1", "C1CCC2CCCCC2C1", "C1CC2CCC1C2",
    "C1CCC2(C1)CCCC2", "C1=CCCCC1", "C1CCOC1", "C12C3C4C1C5C2C3C45",
    "C1CC2CC1CC2", "C1CN2CCC1CC2", "C1CC2CCC1CC2", "CN1C2CCC1CC(O)C2",
    "C1CC2CC3CC1CC(C2)C3", "C1C2CC3CC1CC(C2)C3", "C1CCCCCCC1",
    "C1=CCCCCCC1", "C1=CCCCCCCCC1", "C1CCC=CC=CCC1", "CC1CCCCC1",
    "CC1CCC(C)CC1", "CC1CCCC(C)C1", "CC1CC(C)C1", "CC1CC(C)(C)C1",
    "CC1CCC(CC1)C(C)C", "OC1CCCCC1O", "CN1CC1", "C1CO1", "CC1CO1",
    "C1CCNCC1", "C1COCCN1", "C1CNCCN1", "CC12CCC(CC1)CC2",
    # Drugs and natural products.
    "CC(=O)Oc1ccccc1C(=O)O", "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
    "CC(=O)Nc1ccc(O)cc1", "CN1CCC[C@H]1c1cccnc1",
    "COc1ccc2[nH]cc(CCNC(C)=O)c2c1", "CN(C)CCc1c[nH]c2ccc(O)cc12",
    "NCCc1ccc(O)c(O)c1", "C[C@H](N)Cc1ccccc1", "CN[C@@H](C)Cc1ccccc1",
    "O=C(O)c1ccccc1O", "CC(C)NCC(O)COc1cccc2ccccc12",
    "CC(C)NC[C@H](O)COc1cccc2ccccc12", "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21",
    "CCN(CC)C(=O)[C@H]1C=C2c3cccc4[nH]cc(c34)C[C@@H]2N(C)C1",
    "CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5",
    "COc1ccc2c(c1)[C@]13CCN(C)[C@@H](C2)[C@@H]1CCCC3",
    "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O", "CC1=CC[C@@H](CC1)C(C)=C",
    "CC(C)=CCC/C(C)=C/CO", "CC(C)=CCC/C(C)=C\\CO", "C/C=C/C(=O)O",
    "C/C=C\\C(=O)O", "OC(=O)/C=C/C(=O)O", "OC(=O)/C=C\\C(=O)O",
    "C/C=C/C=C/C(=O)O", "c1ccc(cc1)/C=C/c1ccccc1", "c1ccc(cc1)/C=C\\c1ccccc1",
    "CC1=C(/C=C/C(C)=C/C=C/C(C)=C/C=O)C(C)(C)CCC1",
    "CCCCCCCC/C=C\\CCCCCCCC(=O)O", "CCCCC/C=C\\C/C=C\\CCCCCCCC(=O)O",
    "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
    "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    "OC[C@@H](O)[C@@H](O)[C@H](O)[C@H](O)C=O",
    "OC[C@H]1O[C@@](CO)(O[C@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@@H](O)[C@@H]1O",
    "C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@@]43C)[C@@H]1CC[C@@H]2O",
    "C[C@]12CC[C@H]3[C@@H](CC=C4C[C@@H](O)CC[C@@]43C)[C@@H]1CC[C@@H]2C(C)=O",
    "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
    "C[C@]12CC[C@H]3c4ccc(O)cc4CC[C@H]3[C@@H]1CC[C@@H]2O",
    "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O",
    "CC1(C)S[C@@H]2[C@H](NC(=O)[C@H](N)c3ccccc3)C(=O)N2[C@H]1C(=O)O",
    "CO[C@H]1/C=C/O[C@@]2(C)Oc3c(C)c(O)c4c(O)c(c(/C=N/N5CCN(C)CC5)c(O)c4c3C2=O)NC(=O)/C(C)=C\\C=C\\[C@H](C)[C@H](O)[C@@H](C)[C@@H](O)[C@@H](C)[C@H](OC(C)=O)[C@@H]1C",
    "CN1C(=O)N(C)c2nc[nH]c2C1=O", "Cn1c(=O)c2[nH]cnc2n(C)c1=O",
    "CC(=O)N[C@@H](CS)C(=O)O", "N[C@@H](CS)C(=O)O", "N[C@@H](CSSC[C@H](N)C(=O)O)C(=O)O",
    "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O", "N[C@@H](Cc1cnc[nH]1)C(=O)O",
    "N[C@@H](CCCNC(=N)N)C(=O)O", "N[C@@H](CC(=O)O)C(=O)O",
    "C[C@@H](O)[C@H](N)C(=O)O", "C[C@H](O)[C@H](N)C(=O)O",
    "CC[C@H](C)[C@H](N)C(=O)O", "CC[C@@H](C)[C@H](N)C(=O)O",
    "N[C@@H](Cc1ccccc1)C(=O)N[C@@H](CC(=O)O)C(=O)O",
    "COC(=O)[C@@H](Cc1ccccc1)NC(=O)[C@@H](N)CC(=O)O",
    "CC(=O)OC1=CC=CC=C1C(=O)O", "O=C(O)CC(O)(CC(=O)O)C(=O)O",
    "OC(=O)C[C@H](O)C(=O)O", "C[C@H](O)C(=O)O", "C[C@@H](O)C(=O)O",
    "O=C1O[C@H]([C@@H](O)CO)C(O)=C1O", "Cc1ncc(CO)c(CO)c1O",
    "Cc1cc2nc3c(=O)[nH]c(=O)nc-3n(C[C@H](O)[C@H](O)[C@H](O)CO)c2cc1C",
    "NC(=O)c1ccc[n+]([C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c1",
    "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O",
    "Nc1ccn([C@H]2C[C@H](O)[C@@H](CO)O2)c(=O)n1",
    "CC(C)(C)NC[C@H](O)c1ccc(O)c(CO)c1", "OCCN1CCN(CCCN2c3ccccc3Sc3ccc(Cl)cc32)CC1",
    "CN(C)CCCN1c2ccccc2CCc2ccccc21", "Clc1ccc2c(c1)C(=NCC(=O)N2)c1ccccc1",
    "CC(C)C[C@H](NC(=O)[C@@H](Cc1ccccc1)NC(=O)c1cnccn1)B(O)O",
    "COc1cc2c(cc1OC)C(=O)[C@@H](CC1CCN(Cc3ccccc3)CC1)C2",
    "CS(=O)(=O)c1ccc(cc1)C1=C(C(=O)OC1)c1ccccc1",
    "Cc1ccc(cc1)S(=O)(=O)NC(=O)NN1CCCCCC1", "O=C(c1ccccc1)c1ccccc1",
    "O=C1c2ccccc2C(=O)c2ccccc12", "c1ccc2c(c1)-c1cccc3cccc-2c13",
    "C[C@@H]1CC[C@H]2C[C@@H]1C2(C)C", "CC1=CC[C@H]2C[C@@H]1C2(C)C",
    "C[C@@]12CC[C@@H](C1)C(C)(C)C2=O", "O=C1N[C@@H](Cc2ccccc2)C(=O)N[C@H]1Cc1ccccc1",
    "C[C@H]1O[C@H](C)O[C@@H](C)O1", "C[C@H]1CC[C@H](C)CC1",
    "C[C@H]1CC[C@@H](C)CC1", "C[C@@H]1C[C@H](C)C[C@@H](C)C1",
    "F[C@H]1[C@@H](F)[C@H](F)[C@@H](F)[C@H](F)[C@@H]1F",
    "Cl[C@H]1[C@H](Cl)[C@@H](Cl)[C@H](Cl)[C@@H](Cl)[C@@H]1Cl",
    "C1=CC2=CC=C1C=C2", "C1CCC2(CC1)OCCO2", "O=C1CCCCC1=O", "CC(=O)C(C)=O",
    "C[C@@H](c1ccccc1)N", "C[C@H](c1ccccc1)N", "C[C@H](Cl)[C@@H](C)Cl",
    "C[C@@H](Cl)[C@@H](C)Cl", "C/C(Cl)=C(/C)Cl", "C/C(Cl)=C(\\C)Cl",
    "C/C=C/[C@@H](O)Cl", "C/C=C\\[C@@H](O)Cl", "Cl/C(Br)=C/F", "Cl/C(Br)=C\\F",
    "C[C@H](O)/C=C/[C@@H](C)O", "C[C@H](O)/C=C/[C@H](C)O",
    "OC[C@@H]1C[C@H]1CO", "OC[C@@H]1C[C@@H]1CO", "C[C@]1(O)CC[C@](C)(O)CC1",
    "C[C@]1(O)CC[C@@](C)(O)CC1", "N[C@@H]1CC[C@H](CC1)C(=O)O",
    "N[C@H]1CC[C@H](CC1)C(=O)O", "C[C@H]1CCCC[C@@H]1C", "C[C@H]1CCCC[C@H]1C",
    "c1ccc(cc1)[C@H](O)[C@@H](O)c1ccccc1", "c1ccc(cc1)[C@H](O)[C@H](O)c1ccccc1",
    "O=C(O)[C@@H]1CCCN1", "O=C(O)[C@H]1C[C@@H](O)CN1", "OC1CC2CCC(C1)N2",
    "C1C[C@H]2CC[C@@H]1C2", "C[C@H]1C[C@@H]2CC[C@H]1C2",
    # A centre in a chain on a ring does not make a ring atom a centre.
    "CC(O)CN1CCC(C)CC1", "C[C@H](O)CN1CCC(C)CC1", "CC1CCC(CC1)CC(C)O",
    "CC(C)(C(=O)O)c1ccc(cc1)C(O)CCCN1CCC(CC1)C(O)(c1ccccc1)c1ccccc1",
    # An exocyclic double bond and a ring centre make each other possible.
    "CC1CCC(=CC(=O)O)CC1",
    # Wildcard atoms, with and without isotope labels. No ring here needs
    # a double bond to a wildcard: mini-mol does not read such a ring.
    "*", "**", "*C", "*CC", "*=C", "[*H2]C", "[*+]C", "*.*C", "[1*]C.[2*]C",
    "*c1ccccc1", "[1*]c1ccccc1", "*c1ccc(*)cc1", "[1*]c1ccc([2*])cc1",
    "[1*]c1ccc(*)cc1", "*c1ccccc1*", "*c1cccc(*)c1", "[1*]C(=O)N[2*]",
    "[2*]C(=O)N[1*]", "*CC(=O)O", "[1*]CC[2*]", "*CC*", "*N(*)C",
    "*C(C)N", "*[C@H](C)N", "*[C@@H](C)N", "*C(*)N", "[1*]C([2*])N",
    "[1*][C@H]([2*])N", "[1*][C@@H]([2*])N", "[1*]C(*)N", "[1*][C@H](*)N",
    "*C(*)(*)C", "[1*]C([2*])([3*])C", "[1*][C@]([2*])([3*])C",
    "*C=C*", "*/C=C/*", "*/C=C\\*", "[1*]/C=C/[2*]", "[1*]/C=C\\[2*]",
    "*C(*)=CC", "[1*]C([2*])=CC", "[1*]/C([2*])=C/C", "*C=CC",
    "*1CCC(C)CC1", "*1CCCCC1", "*1CC*CC1", "C[C@H]1CC[C@@H](*)CC1",
    "C[C@H]1CC[C@H](*)CC1", "*1CCc2ccccc21", "*N1CCC(*)CC1",
    "*c1ccc2[nH]ccc2c1", "*n1cccc1", "*C(=O)N[C@@H](C)C(*)=O",
    "[1*]C(=O)N[C@@H](C)C([2*])=O", "*N[C@@H](Cc1ccccc1)C(*)=O",
    "[4*]c1ccc(cc1)C(=O)N[5*]", "[8*]CC([8*])C", "[16*]c1ccccc1[16*]",
]

# Families of stereoisomers. Each isomer is a molecule of its own.
FAMILIES = [
    # Tartaric acid.
    "OC(=O)C(O)C(O)C(=O)O",
    # Inositol.
    "OC1C(O)C(O)C(O)C(O)C1O",
    # 1,4- and 1,3-dimethylcyclohexane.
    "CC1CCC(C)CC1",
    "CC1CCCC(C)C1",
    # 2,4-hexadiene.
    "CC=CC=CC",
    # 2,3,4-trihydroxyglutaric acid, with a pseudo-asymmetric centre.
    "OC(=O)C(O)C(O)C(O)C(=O)O",
    # 2,3,4-pentanetriol and 2,4-dichloropentane.
    "CC(O)C(O)C(O)C",
    "CC(Cl)CC(C)Cl",
    # 1,2,3-trimethylcyclopropane.
    "CC1C(C)C1C",
    # 1,3-dimethylcyclobutane.
    "CC1CC(C)C1",
]


def isomers(smiles):
    enumerator = StereoisomerEnumerator(Chem.MolFromSmiles(smiles))
    found = set()
    while (isomer := enumerator.next()) is not None:
        found.add(Chem.MolToSmiles(isomer))
    return sorted(found)


def potential_stereo(mol):
    mol = Chem.Mol(mol)
    found = Chem.FindPotentialStereo(mol, cleanIt=True, flagPossible=True)
    atoms, bonds = [], []
    for info in found:
        if info.type == Chem.StereoType.Atom_Tetrahedral:
            atoms.append(info.centeredOn)
        elif info.type == Chem.StereoType.Bond_Double:
            bond = mol.GetBondWithIdx(info.centeredOn)
            a, b = sorted((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
            bonds.append((a, b))
    atoms = ",".join(str(a) for a in sorted(atoms)) or "-"
    bonds = ",".join(f"{a}-{b}" for a, b in sorted(bonds)) or "-"
    return atoms, bonds


molecules = list(MOLECULES)
for family in FAMILIES:
    molecules.extend(isomers(family))

keys = []
for smiles in molecules:
    key = Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
    if key not in keys:
        keys.append(key)

print(f"# RDKit {rdkit.__version__}. Generated by canonical_rdkit.py.")
for key in keys:
    mol = Chem.MolFromSmiles(key)
    randoms = Chem.MolToRandomSmilesVect(mol, 10, randomSeed=7)
    kept = [r for r in randoms if Chem.MolToSmiles(Chem.MolFromSmiles(r)) == key]
    if len(kept) < len(randoms):
        print(f"# {len(randoms) - len(kept)} random SMILES of {key} are not read back as it")
    for random in kept:
        print(f"random\t{key}\t{random}")
    atoms, bonds = potential_stereo(mol)
    print(f"stereo\t{key}\t{atoms}\t{bonds}")
