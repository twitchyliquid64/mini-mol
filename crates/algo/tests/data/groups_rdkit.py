"""Writes the counts of the functional group counters of RDKit
(rdkit.Chem.Fragments, the fr_* descriptors) for each molecule, as
tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/algo/tests/data/groups_rdkit.py \
        > crates/algo/tests/data/groups_rdkit.tsv

The first line is a comment with the RDKit version. The second line has
the column names. Each other line is one molecule: its name, its SMILES,
and one count for each counter. The test groups_rdkit.rs compares the
functional groups of mm-algo with this file.

The counters are those that have a clear match in GroupKind. Their SMARTS
are in rdkit/Data/FragmentDescriptors.csv of the RDKit source, at the tag
of the installed version.

The molecules are those of crates/descriptors/tests/data/descriptors_rdkit.py,
then the cases below: each functional group, alone and in combinations
where the definitions of the two programs can differ. A molecule that RDKit cannot read is not
written.
"""
import ast
import pathlib

import rdkit
from rdkit import Chem
from rdkit.Chem import Fragments

DESCRIPTORS = pathlib.Path(__file__).parents[3] / "descriptors/tests/data/descriptors_rdkit.py"


def descriptor_molecules():
    """Returns the MOLECULES table of the descriptors script, without
    running that script."""
    tree = ast.parse(DESCRIPTORS.read_text())
    for node in tree.body:
        if isinstance(node, ast.Assign) and node.targets[0].id == "MOLECULES":
            return ast.literal_eval(node.value)
    raise ValueError("no MOLECULES table")


COUNTERS = [
    "fr_Al_OH",
    "fr_Ar_OH",
    "fr_aldehyde",
    "fr_ketone",
    "fr_COO",
    "fr_ester",
    "fr_ether",
    "fr_epoxide",
    "fr_amide",
    "fr_urea",
    "fr_Imine",
    "fr_oxime",
    "fr_hdrzone",
    "fr_nitrile",
    "fr_nitro",
    "fr_azide",
    "fr_isocyan",
    "fr_SH",
    "fr_sulfide",
    "fr_sulfone",
    "fr_sulfonamd",
    "fr_halogen",
]

CASES = {
    # Alcohols, phenols and ethers.
    "cyclohexanol": "OC1CCCCC1",
    "tert-butanol": "CC(C)(C)O",
    "benzyl alcohol": "OCc1ccccc1",
    "1-naphthol": "Oc1cccc2ccccc12",
    "3-hydroxypyridine": "Oc1cccnc1",
    "catechol": "Oc1ccccc1O",
    "anisole": "COc1ccccc1",
    "diethyl ether": "CCOCC",
    "diphenyl ether": "c1ccc(Oc2ccccc2)cc1",
    "1,4-dioxane": "C1COCCO1",
    "oxetane": "C1COC1",
    "glucose, pyranose": "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
    "2,2-dimethoxypropane": "COC(C)(C)OC",
    # Carbonyl groups.
    "propanal": "CCC=O",
    "benzaldehyde": "O=Cc1ccccc1",
    "butanone": "CCC(C)=O",
    "cyclohexanone": "O=C1CCCCC1",
    "benzophenone": "O=C(c1ccccc1)c1ccccc1",
    "2,4-pentanedione": "CC(=O)CC(C)=O",
    "propanoic acid": "CCC(=O)O",
    "propanoate": "CCC(=O)[O-]",
    "oxalic acid": "OC(=O)C(=O)O",
    "methyl benzoate": "COC(=O)c1ccccc1",
    "phenyl acetate": "CC(=O)Oc1ccccc1",
    "vinyl acetate": "CC(=O)OC=C",
    "gamma-butyrolactone": "O=C1CCCO1",
    "methyl formate": "COC=O",
    "succinic anhydride": "O=C1CCC(=O)O1",
    "N-methylacetamide": "CNC(C)=O",
    "N,N-dimethylformamide": "CN(C)C=O",
    "benzamide": "NC(=O)c1ccccc1",
    "acetanilide": "CC(=O)Nc1ccccc1",
    "2-pyrrolidone": "O=C1CCCN1",
    "beta-lactam": "O=C1CCN1",
    "succinimide": "O=C1CCC(=O)N1",
    "phthalimide": "O=C1NC(=O)c2ccccc12",
    "N-acyl sulfonamide": "CC(=O)NS(=O)(=O)c1ccccc1",
    "tetramethylurea": "CN(C)C(=O)N(C)C",
    "hydroxyurea": "NC(=O)NO",
    "biuret": "NC(=O)NC(N)=O",
    "imidazolidinone": "O=C1NCCN1",
    "barbituric acid": "O=C1CC(=O)NC(=O)N1",
    "ethyl carbamate": "CCOC(N)=O",
    "Boc-glycine": "CC(C)(C)OC(=O)NCC(=O)O",
    "S-methyl thioacetate": "CSC(C)=O",
    "benzoyl chloride": "ClC(=O)c1ccccc1",
    # Nitrogen groups.
    "N-benzylidenemethylamine": "CN=Cc1ccccc1",
    "acetone imine": "CC(C)=N",
    "cyclohexanone oxime": "ON=C1CCCCC1",
    "O-methyl oxime": "CON=C(C)C",
    "acetone hydrazone": "CC(C)=NN",
    "phenylhydrazone": "CC(C)=NNc1ccccc1",
    "2,4-DNP hydrazone": "CC(C)=NNc1ccc(cc1[N+](=O)[O-])[N+](=O)[O-]",
    "N,N-dimethylhydrazone": "CC=NN(C)C",
    "amidine": "CC(=N)N",
    "guanidine": "NC(N)=N",
    "benzonitrile": "N#Cc1ccccc1",
    "malononitrile": "N#CCC#N",
    "nitroethane": "CC[N+](=O)[O-]",
    "nitroethane, pentavalent": "CCN(=O)=O",
    "nitrobenzene, pentavalent": "O=N(=O)c1ccccc1",
    "dinitrobenzene": "[O-][N+](=O)c1cccc(c1)[N+](=O)[O-]",
    "phenyl azide": "[N-]=[N+]=Nc1ccccc1",
    "azide, charge on first nitrogen": "C[N-][N+]#N",
    "phenyl isocyanate": "O=C=Nc1ccccc1",
    "hexamethylene diisocyanate": "O=C=NCCCCCCN=C=O",
    # Sulfur groups.
    "ethanethiol": "CCS",
    "thiophenol": "Sc1ccccc1",
    "cysteine": "N[C@@H](CS)C(=O)O",
    "diethyl sulfide": "CCSCC",
    "thioanisole": "CSc1ccccc1",
    "diphenyl sulfide": "c1ccc(Sc2ccccc2)cc1",
    "tetrahydrothiophene": "C1CCSC1",
    "dimethyl disulfide": "CSSC",
    "dimethyl sulfoxide": "CS(C)=O",
    "dimethyl sulfone": "CS(C)(=O)=O",
    "sulfolane": "O=S1(=O)CCCC1",
    "diphenyl sulfone": "O=S(=O)(c1ccccc1)c1ccccc1",
    "methanesulfonamide": "CS(N)(=O)=O",
    "N,N-dimethyl tosylamide": "CN(C)S(=O)(=O)c1ccc(C)cc1",
    "saccharin": "O=C1NS(=O)(=O)c2ccccc12",
    "sultam": "O=S1(=O)CCCN1",
    "methyl tosylate": "COS(=O)(=O)c1ccc(C)cc1",
    "sulfamide": "NS(N)(=O)=O",
    # Halogens.
    "fluoromethane": "CF",
    "dichloromethane": "ClCCl",
    "bromobenzene": "Brc1ccccc1",
    "iodobenzene": "Ic1ccccc1",
    "trifluorotoluene": "FC(F)(F)c1ccccc1",
    "vinyl bromide": "C=CBr",
    "tosyl chloride": "Cc1ccc(cc1)S(Cl)(=O)=O",
    "N-chlorosuccinimide": "ClN1C(=O)CCC1=O",
    "chloride ion with an amine": "C[NH3+].[Cl-]",
    "phosgene": "ClC(=O)Cl",
    "sulfonyl fluoride": "CS(F)(=O)=O",
    "trimethylsilyl chloride": "C[Si](C)(C)Cl",
    # Small molecules where the definitions of the two programs can differ.
    "formaldehyde": "C=O",
    "formic acid": "OC=O",
    "methyl formate": "COC=O",
    "acetic anhydride": "CC(=O)OC(C)=O",
    "dimethyl carbonate": "COC(=O)OC",
    "orthoformate": "COC(OC)OC",
    "acetal": "CC(OC)OC",
    "hemiacetal": "CC(O)OC",
    "hydrate of formaldehyde": "OCO",
    "enol": "C=CO",
    "methoxide": "C[O-]",
    "thiolate": "C[S-]",
    "cyanide": "[C-]#N",
    "hydrogen cyanide": "C#N",
    "isocyanic acid": "N=C=O",
    "methyl isocyanate": "CN=C=O",
    "carbodiimide": "CN=C=NC",
    "methyl isothiocyanate": "CN=C=S",
    "methyl thiocyanate": "CSC#N",
    "thioacetic acid": "CC(=O)S",
    "semicarbazide": "NNC(N)=O",
    "semicarbazone": "CC(C)=NNC(N)=O",
    "nitramine": "CN(C)[N+](=O)[O-]",
    "pyrylium": "c1cc[o+]cc1",
    "2-chloropyridine": "Clc1ccccn1",
    "2-chloropyridine, other Kekule form": "Clc1ncccc1",
    "2-methoxypyridine": "COc1ncccc1",
    "2-aminopyridine": "Nc1ncccc1",
    # Epoxides and three-membered rings.
    "propylene oxide": "CC1CO1",
    "styrene oxide": "C1OC1c1ccccc1",
    "cyclohexene oxide": "C1CCC2OC2C1",
    "aziridine": "C1CN1",
    "thiirane": "C1CS1",
}

print(f"# RDKit {rdkit.__version__}")
print("\t".join(["name", "smiles", *COUNTERS]))
molecules = descriptor_molecules()
molecules.update(CASES)
for name, smiles in molecules.items():
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        continue
    counts = [str(getattr(Fragments, counter)(mol)) for counter in COUNTERS]
    print("\t".join([name, smiles, *counts]))
