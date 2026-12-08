"""Writes the result of each standardisation operation of RDKit for each
input molecule, as tab-separated values.

Run from the repository root:

    uv run --with rdkit python -I crates/standardise/tests/data/standardise_rdkit.py \
        > crates/standardise/tests/data/standardise_rdkit.tsv

The first line is a comment with the RDKit version. Each other line is
one case: the operation, the input SMILES, and the SMILES of the molecule
that RDKit returns. The test rdkit.rs compares mm-standardise with this
file.

RDKit reads each input with its default sanitisation. A line that starts
with "# skipped" names an input that RDKit does not read.
"""
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize as std

RDLogger.DisableLog("rdApp.*")

# Salts, solvates and mixtures.
FRAGMENTS = [
    "CCO",
    "[Na+].[Cl-]",
    "[Na+].CC(=O)[O-]",
    "CC(=O)[O-].[Na+]",
    "CN(C)C.Cl",
    "CN(C)C.Cl.Cl.Br",
    "c1ccccc1C(=O)O.O",
    "c1ccccc1C(=O)O.O.O",
    "[NH4+].[Cl-]",
    "O.O",
    "CCO.O",
    "CCO.CCO",
    "CCCO.CCO",
    "CC(C)O.CC(=O)O",
    "Cc1ccccc1.c1ccccc1",
    "Cc1ccccc1C.Cc1ccccc1",
    "OC(=O)C(F)(F)F.NCc1ccccc1",
    "CS(=O)(=O)O.CN1CCC[C@H]1c1cccnc1",
    "OS(=O)(=O)O.NCCc1ccccc1.NCCc1ccccc1",
    "[O-][N+](=O)[O-].[Ag+]",
    "[O-][N+](=O)[O-].[K+]",
    "OP(=O)(O)O.CN1CCCC1",
    "F[P-](F)(F)(F)(F)F.CCCC[n+]1ccn(C)c1",
    "ClCCl.CC(=O)Nc1ccc(O)cc1",
    "ClC(Cl)Cl.c1ccc2ccccc2c1",
    "C1CCOC1.CC(C)(C)c1ccccc1",
    "C1COCCO1.OC(=O)c1ccccn1",
    "CC#N.CC(=O)c1ccccc1",
    "CN(C)C=O.Oc1ccccc1",
    "CS(C)=O.Nc1ccccc1",
    "CCOC(C)=O.O=C1CCCCC1",
    "c1ccncc1.OC(=O)c1ccccc1",
    "CCCCCC.CCCCCCC.CCCCCCCC",
    "[Li+].[Br-].CCOCC",
    "[Ca+2].CC(=O)[O-].CC(=O)[O-]",
    "[Mg+2].[Cl-].[Cl-].O.O.O.O.O.O",
    "[Zn+2].[O-]C(=O)CCC(=O)[O-]",
    "[Ba+2].[O-]S(=O)(=O)[O-]",
    "[Al+3].[OH-].[OH-].[OH-]",
    "[K+].[I-].II",
    "[H+].[Cl-]",
    "S.CCS",
    "CN.CNC",
    "CNC.Cl",
    "OC(=O)C(O)C(O)C(=O)O.CN(C)CCc1c[nH]c2ccccc12",
    "OC(=O)/C=C/C(=O)O.CC(C)NCC(O)c1ccc(O)c(O)c1",
    "OC(=O)/C=C\\C(=O)O.CN(C)CCCN1c2ccccc2CCc2ccccc12",
    "Cl.Cl.NCCN",
    "[Na+].[Na+].[O-]C(=O)C(=O)[O-]",
    "CC(=O)O.CC(=O)O",
    "CC(C)=O.CCC(C)=O",
    "COCCOC.COC(C)(C)C",
    "CN1CCCC1=O.CN(C)C(C)=O",
    "CC(C)OC(C)C.CCCCO.CC(C)(C)O",
    "ClCCCl.C1CCCCC1.C1CCCCCC1",
    "[Bi+3].[Sr+2].[F-]",
    "OS(=O)(=O)C(F)(F)F.CCN(CC)CC",
    "OC=O.CCN",
    "[13CH4].C",
    "[2H]O[2H].O",
]

# Functional groups that the normalisation rules change. The first group
# is the molecules of RDKit's own tests of the rules
# (Code/GraphMol/MolStandardize/test1.cpp, testNormalize and
# testNormalizeMultiFrags).
NORMALISE = [
    "C1(=CC=CC=C1)[N+](=O)[O-]",
    "O=[N](=O)c1ccccc1",
    "[O-][N+](=O)c1ccccc1",
    "[N](=O)(=O)O",
    "O[N+](=O)[O-]",
    "C1=[N](C=CC=C1)=O",
    "O=n1ccccc1",
    "C[S+2]([O-])([O-])C",
    "C[S+2]([O-])([O-])O",
    "CS(=O)C",
    "COC1=CC2=C(C=C1)[N]C(=N2)[S](=O)CC3=C(C(=C(C=N3)C)OC)C",
    "COc1ccc2c(c1)nc([nH]2)S(=O)Cc1ncc(c(c1C)OC)C",
    "C1(=CC=C(C=C1)N)N=[N]#N",
    "[N](#N)=C1C(NC(N=C1)=O)=O",
    "C1=NC=C([N]1)CO[P+]([O-])([O-])[O-]",
    "CNNC[N+]#N",
    "[C+](C)(N)N",
    "[Na]OC(=O)c1ccc(C[S+2]([O-])([O-]))cc1",
    "[Na+].[O-]C(=O)c1ccc(C[S+2]([O-])([O-]))cc1",
    "C[N-]C(C)=[N+](C)C",
    "[n-]1c(=[N+](C)C)cccc1",
    "C[n+]1c([N-](C))cccc1",
    "[O-]c1[n+](C)cccc1",
    "COc1cc2ccc3c4c(OC)cc(OC)c(OC)c4c([O-])[n+](C)c3c2cc1OC",
    "C[N-]C=CC=[N+](C)C",
    "[n-]1ccc(=[N+](C)C)cc1",
    "C[n+]1ccc([N-]C)cc1",
    "CNC=[N+](C)C",
    "CNC=CC=[N+](C)C",
    "[nH]1ccc(=[N+](C)C)cc1",
    "[O-]C1=CC=CC2=CC=CC=[N+]12",
    "[nH]1c(=[N+](C)C)cccc1",
    # Nitro and related groups.
    "CN(=O)=O",
    "C[N+](=O)[O-]",
    "O=N(=O)c1ccc(cc1)N(=O)=O",
    "CP(=O)=O",
    "C[As](=O)=O",
    "CN(=O)=S",
    "CP(=O)=S",
    "C[As](=S)=O",
    "C[C+](NC)N",
    "CC[N+]([O-])(CC)CC",
    "C[N+]1([O-])CCCCC1",
    "[O-][n+]1ccccc1",
    "O=n1ccc(C)cc1",
    "Cc1cc[n+]([O-])cc1",
    # Sulfur in several oxidation states.
    "CS(C)(=O)=O",
    "C[S+]([O-])C",
    "C[S@](=O)c1ccccc1",
    "C[S@@](=O)CC",
    "CS(=O)O",
    "CS(=O)N",
    "O=S(c1ccccc1)c1ccccc1",
    "C[S+2]([O-])([O-])c1ccccc1",
    "CS(=O)(=O)O",
    "CS(=O)(=O)N",
    "CS(=O)(=N)C",
    "O=S1CCCC1",
    "O=S1(=O)CCCC1",
    "CS(=O)CCS(C)=O",
    # Azides and diazo compounds.
    "CN=N#N",
    "CN=[N+]=[N-]",
    "C[N-][N+]#N",
    "c1ccccc1N=N#N",
    "C=N#N",
    "C=[N+]=[N-]",
    "[CH2-][N+]#N",
    "CC(=O)C=N#N",
    "CC(=O)C(=N#N)C(C)=O",
    "N#N=C1C=CC=C1",
    # Phosphorus.
    "C[P+](C)(C)[O-]",
    "CO[P+]([O-])([O-])OC",
    "C[P+]([O-])([S-])C",
    "CP(C)(C)=O",
    "CP(=O)(O)O",
    "C[P+](N)(N)N",
    "C[P+](C)(N(C)C)NC",
    # Cations between two nitrogens.
    "C[C+](N)NC",
    "N[C+](N)N",
    "C[S+](N)N",
    "CN[C+](NC)N(C)C",
    "NC(N)=[NH2+]",
    "CC(N)=[NH2+]",
    "C[NH+]=C(C)N",
    # Charges that are 1,3 or 1,5 apart.
    "C[O-].C=[N+](C)C",
    "[O-]C=[N+](C)C",
    "[O-]C(C)=[N+](C)C",
    "[S-]C=[N+](C)C",
    "[O-]C=CC=[N+](C)C",
    "[O-]C(C)=CC(C)=[N+](C)C",
    "C[N-]C=[O+]C",
    "[O-]c1cccc[n+]1C",
    "[O-]c1cc[n+](C)cc1",
    "[S-]c1cccc[n+]1C",
    "C[N-]c1cc[n+](C)cc1",
    "[O-]c1ccc2ccccc2[n+]1C",
    "[O-]c1[n+](C)cnc2ccccc12",
    "[n-]1c(=[O+]C)cccc1",
    "[n-]1ccc(=[O+]C)cc1",
    "[O-]c1ccc[n+](C)c1",
    "C[n+]1ccccc1C[O-]",
    "[O-]C(=O)C[N+](C)(C)C",
    "[O-]C(=O)c1cccc[n+]1C",
    # Conjugated cations.
    "OC=[N+](C)C",
    "OC(C)=[N+](C)C",
    "NC=[N+](C)C",
    "NC(C)=CC(C)=[N+](C)C",
    "CNC(C)=[O+]C",
    "OC=CC=[N+](C)C",
    "CN(C)C=[N+](C)C",
    "CNC=[N+]([O-])C",
    "ONC=[N+](C)C",
    "[nH]1ccc(=[O+]C)cc1",
    "[nH]1c(=[O+]C)cccc1",
    "Cc1cc(=[N+](C)C)cc(C)[nH]1",
    "CN(C)c1cc[nH+]cc1",
    "C[NH+]=CN(C)C",
    "[nH]1cccc1C=[N+](C)C",
    # Halogen oxides and isocyanides.
    "[O-][Cl+3]([O-])([O-])[O-]",
    "O=[I-](=O)=O",
    "[N-]=[C+]C",
    "[N-]=[C+]c1ccccc1",
    "C[N+]#[C-]",
    # Molecules that no rule changes.
    "CC(=O)O",
    "CC(=O)[O-]",
    "C[NH3+]",
    "NCC(=O)O",
    "[NH3+]CC(=O)[O-]",
    "c1ccccc1",
    "Cn1ccccc1=O",
    "CN(C)c1ccncc1",
    "CC(=O)Nc1ccc(O)cc1",
    "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "O=C1NC(=O)c2ccccc12",
    "C[n+]1ccccc1",
    "CC(C)(C)[N+](C)(C)C",
    # Several groups in one molecule.
    "O=N(=O)c1ccc(cc1)S(C)=O",
    "CS(=O)c1ccc(cc1)N=N#N",
    "O=N(=O)CC[S+2]([O-])([O-])CCN=N#N",
    "[O-]c1cccc[n+]1CC[n+]1ccccc1[O-]",
    "C[S@](=O)CC[C@H](N)C(=O)O",
    "C/C=C/S(C)=O",
    "CS(=O)C.[O-]c1cccc[n+]1C.CN(=O)=O",
]

# Mixtures where the choice of the largest component is not trivial.
LARGEST = [
    "CCO.CCCO",
    "CCCO.CCO",
    "[Na+].CC(=O)[O-]",
    "CCCCCC.c1ccccc1Br",
    "OCCO.NCCN",
    "CCO.COC",
    "COC.CCO",
    "CC(C)C.CCCC",
    "CCCC.CC(C)C",
    "[Br-].[I-]",
    "O.[OH-]",
    "[OH-].O",
    "C.[13CH4]",
    "CC[NH3+].CCN",
    "c1ccccc1.C1CCCCC1",
    "ClC(Cl)(Cl)Cl.CCCCCC",
    "O=S(=O)(O)O.CCCCN",
    "[Hg+2].[Cl-].[Cl-]",
    "F[P-](F)(F)(F)(F)F.CCCC[n+]1ccn(C)c1",
    "NCC(=O)O.NCCC(=O)O.NC(C)C(=O)O",
    "C[C@H](N)C(=O)O.C[C@@H](N)C(=O)O",
    "OC(=O)/C=C/C(=O)O.OC(=O)/C=C\\C(=O)O",
]


OPERATIONS = [
    ("remove_fragments", FRAGMENTS + LARGEST, lambda m: std.FragmentRemover().remove(m)),
    (
        "largest_fragment",
        FRAGMENTS + LARGEST,
        lambda m: std.LargestFragmentChooser().choose(m),
    ),
    (
        "largest_fragment_organic",
        FRAGMENTS + LARGEST,
        lambda m: std.LargestFragmentChooser(preferOrganic=True).choose(m),
    ),
    ("normalise", NORMALISE + FRAGMENTS, lambda m: std.Normalizer().normalize(m)),
]


def main():
    print(f"# RDKit {rdkit.__version__}")
    for name, inputs, operation in OPERATIONS:
        for smiles in dict.fromkeys(inputs):
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                print(f"# skipped\t{name}\t{smiles}")
                continue
            print(name, smiles, Chem.MolToSmiles(operation(mol)), sep="\t")


main()
