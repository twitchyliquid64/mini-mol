"""Writes the energies of the C=C frontier orbitals of a set of alkenes,
calculated with PySCF, as tab-separated values.

Run from the repository root (about 40 minutes on a laptop):

    uv run --python 3.12 --no-build-package pyscf --with pyscf==2.12.1 \
        --with rdkit python -I crates/react/tests/data/polarity_pyscf.py \
        > crates/react/tests/data/polarity_pyscf.tsv

The option --no-build-package makes uv install a wheel. PySCF 2.15 has no
wheel for macOS on arm64.

# Method

1. RDKit reads the SMILES and adds the hydrogen atoms. ETKDGv3 embeds one
   conformer with the random seed 42. MMFF94 then optimises it, with at
   most 2000 iterations.
2. PySCF calculates the restricted Hartree-Fock wave function of that
   geometry with the 6-31G* basis set (Cartesian d functions, as Pople
   defined the basis set). The molecule is neutral and closed shell. The
   convergence limit of the energy is 1e-9 hartree.
3. The C=C is the first double bond between two carbons, not aromatic, in
   the order of the bonds of the SMILES. For each molecular orbital, the
   script calculates the Mulliken gross population of the orbital on
   these two carbons. The C=C HOMO is the
   occupied orbital of highest energy with a population of at least 0.2
   on the two carbons. The C=C LUMO is the virtual orbital of lowest
   energy with a population of at least 0.2. The limit skips the lone
   pairs of an oxygen or a halogen and the orbitals of a phenyl ring that
   have little density on the C=C.

The C=C HOMO energy is an estimate of the negative of the vertical
ionisation energy (Koopmans' theorem). A higher C=C HOMO means a better
nucleophile. A lower C=C LUMO means a better electrophile. An
electron-rich C=C has both orbitals high, and an electron-poor C=C has
both orbitals low.

# Classes

Each molecule has a group and a reference class. The class comes from
the definition in organic chemistry textbooks, not from the calculation:

- R (electron-rich): a π donor (the oxygen of an ether or an enol, the
  nitrogen of an amine, the sulfur of a sulfide) is bonded to a carbon of
  the C=C, and no π acceptor is conjugated with it.
- P (electron-poor): a π acceptor (C=O, C#N, NO2, a sulfonyl or a
  phosphoryl group) is bonded to a carbon of the C=C, and no π donor is
  bonded to it.
- N (neutral): no π donor and no π acceptor is bonded to the C=C. Alkyl,
  aryl, vinyl, silylmethyl and silyl groups and halogens are neutral. A
  halogen gives π electrons but takes σ electrons, and a vinyl halide is
  a weaker nucleophile than ethene.
- "-" (no class): a donor and an acceptor are both conjugated with the
  C=C (a push-pull alkene), or the donor is the oxygen of an ester or the
  nitrogen of an amide, which gives its pair mainly to its own C=O. The
  test uses these rows for the rank correlation only.

# Output

The first three lines are comments: the versions and the method, the
source and the licence, and the columns. Each other line is one alkene,
with these fields: the name, the SMILES, the positions of the two
carbons of the C=C in the SMILES (from 0, as "a-b" with a < b), the
group, the class, the energy of the C=C HOMO and of the C=C LUMO in eV,
and the Mulliken populations of these two orbitals on the two carbons.
"""
import sys

import numpy
import pyscf
import rdkit
from pyscf import gto, scf
from rdkit import Chem
from rdkit.Chem import AllChem

HARTREE_TO_EV = 27.211386245988
LEAST_POPULATION = 0.2

# (name, SMILES, group, class). The C=C is the first double bond between
# two carbons, not aromatic, in the order of the bonds of the SMILES.
MOLECULES = [
    # Alkyl alkenes.
    ("ethene", "C=C", "alkyl", "N"),
    ("propene", "C=CC", "alkyl", "N"),
    ("1-butene", "C=CCC", "alkyl", "N"),
    ("1-hexene", "C=CCCCC", "alkyl", "N"),
    ("3,3-dimethyl-1-butene", "C=CC(C)(C)C", "alkyl", "N"),
    ("isobutylene", "C=C(C)C", "alkyl", "N"),
    ("2-methyl-1-butene", "C=C(C)CC", "alkyl", "N"),
    ("cis-2-butene", "C(/C)=C\\C", "alkyl", "N"),
    ("trans-2-butene", "C(/C)=C/C", "alkyl", "N"),
    ("2-methyl-2-butene", "C(C)=C(C)C", "alkyl", "N"),
    ("tetramethylethylene", "C(C)(C)=C(C)C", "alkyl", "N"),
    ("vinylcyclopropane", "C=CC1CC1", "alkyl", "N"),
    ("allylbenzene", "C=CCc1ccccc1", "alkyl", "N"),
    ("allyl chloride", "C=CCCl", "alkyl", "N"),
    ("3,3,3-trifluoropropene", "C=CC(F)(F)F", "alkyl", "N"),
    # Cyclic alkenes.
    ("cyclopentene", "C1=CCCC1", "cyclic", "N"),
    ("cyclohexene", "C1=CCCCC1", "cyclic", "N"),
    ("cycloheptene", "C1=CCCCCC1", "cyclic", "N"),
    ("cis-cyclooctene", "C1=C\\CCCCCC/1", "cyclic", "N"),
    ("1-methylcyclopentene", "C1(C)=CCCC1", "cyclic", "N"),
    ("1-methylcyclohexene", "C1(C)=CCCCC1", "cyclic", "N"),
    ("norbornene", "C1=CC2CCC1C2", "cyclic", "N"),
    ("methylenecyclopentane", "C=C1CCCC1", "cyclic", "N"),
    ("methylenecyclohexane", "C=C1CCCCC1", "cyclic", "N"),
    ("alpha-pinene", "C1(C)=CCC2CC1C2(C)C", "cyclic", "N"),
    # Styrenes.
    ("styrene", "C=Cc1ccccc1", "styrene", "N"),
    ("alpha-methylstyrene", "C=C(C)c1ccccc1", "styrene", "N"),
    ("trans-beta-methylstyrene", "C(/C)=C/c1ccccc1", "styrene", "N"),
    ("trans-stilbene", "C(/c1ccccc1)=C/c1ccccc1", "styrene", "N"),
    ("1,1-diphenylethene", "C=C(c1ccccc1)c1ccccc1", "styrene", "N"),
    ("4-methylstyrene", "C=Cc1ccc(C)cc1", "styrene", "N"),
    ("4-methoxystyrene", "C=Cc1ccc(OC)cc1", "styrene", "N"),
    ("4-chlorostyrene", "C=Cc1ccc(Cl)cc1", "styrene", "N"),
    ("4-nitrostyrene", "C=Cc1ccc(cc1)[N+](=O)[O-]", "styrene", "N"),
    ("4-vinylpyridine", "C=Cc1ccncc1", "styrene", "N"),
    ("2-vinylfuran", "C=Cc1ccco1", "styrene", "N"),
    ("indene", "C1=Cc2ccccc2C1", "styrene", "N"),
    # Dienes and a triene.
    ("butadiene", "C=CC=C", "diene", "N"),
    ("isoprene", "C=C(C)C=C", "diene", "N"),
    ("2,3-dimethylbutadiene", "C=C(C)C(C)=C", "diene", "N"),
    ("trans-1,3-pentadiene", "C=C/C=C/C", "diene", "N"),
    ("cyclopentadiene", "C1=CCC=C1", "diene", "N"),
    ("1,3-cyclohexadiene", "C1=CCCC=C1", "diene", "N"),
    ("1,3,5-hexatriene", "C=CC=CC=C", "diene", "N"),
    # Vinyl halides.
    ("vinyl fluoride", "C=CF", "halide", "N"),
    ("vinyl chloride", "C=CCl", "halide", "N"),
    ("vinyl bromide", "C=CBr", "halide", "N"),
    ("2-chloropropene", "C=C(Cl)C", "halide", "N"),
    ("1,1-dichloroethene", "C=C(Cl)Cl", "halide", "N"),
    ("trans-1,2-dichloroethene", "C(/Cl)=C/Cl", "halide", "N"),
    ("trichloroethylene", "C(Cl)=C(Cl)Cl", "halide", "N"),
    ("tetrachloroethylene", "C(Cl)(Cl)=C(Cl)Cl", "halide", "N"),
    ("tetrafluoroethylene", "C(F)(F)=C(F)F", "halide", "N"),
    # Silicon.
    ("allyltrimethylsilane", "C=CC[Si](C)(C)C", "silicon", "N"),
    ("methallyltrimethylsilane", "C=C(C)C[Si](C)(C)C", "silicon", "N"),
    ("vinyltrimethylsilane", "C=C[Si](C)(C)C", "silicon", "N"),
    # Enol ethers and enols.
    ("methyl vinyl ether", "C=COC", "enol ether", "R"),
    ("ethyl vinyl ether", "C=COCC", "enol ether", "R"),
    ("2-methoxypropene", "C=C(C)OC", "enol ether", "R"),
    ("trans-1-methoxypropene", "C(/C)=C/OC", "enol ether", "R"),
    ("1-methoxycyclohexene", "C1(OC)=CCCCC1", "enol ether", "R"),
    ("2,3-dihydrofuran", "C1=COCC1", "enol ether", "R"),
    ("3,4-dihydro-2H-pyran", "C1=COCCC1", "enol ether", "R"),
    ("1,1-dimethoxyethene", "C=C(OC)OC", "enol ether", "R"),
    ("phenyl vinyl ether", "C=COc1ccccc1", "enol ether", "R"),
    ("vinyl alcohol", "C=CO", "enol ether", "R"),
    ("cyclohex-1-en-1-ol", "C1(O)=CCCCC1", "enol ether", "R"),
    # Silyl enol ethers and a silyl ketene acetal.
    ("trimethyl(vinyloxy)silane", "C=CO[Si](C)(C)C", "silyl enol ether", "R"),
    ("2-(trimethylsiloxy)propene", "C=C(C)O[Si](C)(C)C", "silyl enol ether", "R"),
    ("1-(trimethylsiloxy)cyclopentene", "C1=C(O[Si](C)(C)C)CCC1", "silyl enol ether", "R"),
    ("1-(trimethylsiloxy)cyclohexene", "C1=C(O[Si](C)(C)C)CCCC1", "silyl enol ether", "R"),
    (
        "1-methoxy-2-methyl-1-(trimethylsiloxy)propene",
        "C(C)(C)=C(OC)O[Si](C)(C)C",
        "silyl enol ether",
        "R",
    ),
    # Enamines.
    ("N,N-dimethylvinylamine", "C=CN(C)C", "enamine", "R"),
    ("1,1-bis(dimethylamino)ethene", "C=C(N(C)C)N(C)C", "enamine", "R"),
    ("1-(N-pyrrolidino)cyclopentene", "C1=C(N2CCCC2)CCC1", "enamine", "R"),
    ("1-(N-pyrrolidino)cyclohexene", "C1=C(N2CCCC2)CCCC1", "enamine", "R"),
    ("1-(N-piperidino)cyclohexene", "C1=C(N2CCCCC2)CCCC1", "enamine", "R"),
    ("1-(N-morpholino)cyclohexene", "C1=C(N2CCOCC2)CCCC1", "enamine", "R"),
    ("(E)-1-(N-morpholino)propene", "C(/C)=C/N1CCOCC1", "enamine", "R"),
    ("morpholinoisobutylene", "C(C)(C)=CN1CCOCC1", "enamine", "R"),
    ("alpha-(N-morpholino)styrene", "C=C(N1CCOCC1)c1ccccc1", "enamine", "R"),
    ("N-vinylcarbazole", "C=Cn1c2ccccc2c2ccccc21", "enamine", "R"),
    # Vinyl sulfides.
    ("methyl vinyl sulfide", "C=CSC", "sulfide", "R"),
    ("phenyl vinyl sulfide", "C=CSc1ccccc1", "sulfide", "R"),
    # Vinyl esters and enamides: the pair goes mainly to the C=O.
    ("vinyl acetate", "C=COC(C)=O", "ester or amide", "-"),
    ("isopropenyl acetate", "C=C(C)OC(C)=O", "ester or amide", "-"),
    ("N-vinylacetamide", "C=CNC(C)=O", "ester or amide", "-"),
    ("N-vinylpyrrolidinone", "C=CN1CCCC1=O", "ester or amide", "-"),
    # Push-pull alkenes.
    ("ethyl (E)-3-(dimethylamino)acrylate", "C(/N(C)C)=C/C(=O)OCC", "push-pull", "-"),
    ("(E)-4-methoxybut-3-en-2-one", "C(/OC)=C/C(C)=O", "push-pull", "-"),
    # Enals and enones.
    ("acrolein", "C=CC=O", "enone", "P"),
    ("crotonaldehyde", "C(/C)=C/C=O", "enone", "P"),
    ("methacrolein", "C=C(C)C=O", "enone", "P"),
    ("methyl vinyl ketone", "C=CC(C)=O", "enone", "P"),
    ("phenyl vinyl ketone", "C=CC(=O)c1ccccc1", "enone", "P"),
    ("mesityl oxide", "C(C)(C)=CC(C)=O", "enone", "P"),
    ("benzalacetone", "C(/c1ccccc1)=C/C(C)=O", "enone", "P"),
    ("chalcone", "C(/c1ccccc1)=C/C(=O)c1ccccc1", "enone", "P"),
    ("cyclopentenone", "C1=CC(=O)CC1", "enone", "P"),
    ("cyclohexenone", "C1=CC(=O)CCC1", "enone", "P"),
    ("cycloheptenone", "C1=CC(=O)CCCC1", "enone", "P"),
    ("3-methylcyclohexenone", "C1(C)=CC(=O)CCC1", "enone", "P"),
    ("2-methylcyclohexenone", "C1=C(C)C(=O)CCC1", "enone", "P"),
    ("p-benzoquinone", "C1=CC(=O)C=CC1=O", "enone", "P"),
    # Acrylates and other carboxylic derivatives.
    ("acrylic acid", "C=CC(=O)O", "acrylate", "P"),
    ("methyl acrylate", "C=CC(=O)OC", "acrylate", "P"),
    ("ethyl acrylate", "C=CC(=O)OCC", "acrylate", "P"),
    ("tert-butyl acrylate", "C=CC(=O)OC(C)(C)C", "acrylate", "P"),
    ("methyl methacrylate", "C=C(C)C(=O)OC", "acrylate", "P"),
    ("ethyl crotonate", "C(/C)=C/C(=O)OCC", "acrylate", "P"),
    ("ethyl cinnamate", "C(/c1ccccc1)=C/C(=O)OCC", "acrylate", "P"),
    ("acrylamide", "C=CC(N)=O", "acrylate", "P"),
    ("N,N-dimethylacrylamide", "C=CC(=O)N(C)C", "acrylate", "P"),
    ("furan-2(5H)-one", "C1=CC(=O)OC1", "acrylate", "P"),
    ("alpha-methylene-gamma-butyrolactone", "C=C1CCOC1=O", "acrylate", "P"),
    ("diethyl fumarate", "C(/C(=O)OCC)=C/C(=O)OCC", "acrylate", "P"),
    ("diethyl maleate", "C(/C(=O)OCC)=C\\C(=O)OCC", "acrylate", "P"),
    ("maleic anhydride", "C1=CC(=O)OC1=O", "acrylate", "P"),
    ("N-methylmaleimide", "C1=CC(=O)N(C)C1=O", "acrylate", "P"),
    # Nitriles.
    ("acrylonitrile", "C=CC#N", "nitrile", "P"),
    ("methacrylonitrile", "C=C(C)C#N", "nitrile", "P"),
    ("crotononitrile", "C(/C)=C/C#N", "nitrile", "P"),
    ("cinnamonitrile", "C(/c1ccccc1)=C/C#N", "nitrile", "P"),
    ("2-chloroacrylonitrile", "C=C(Cl)C#N", "nitrile", "P"),
    ("fumaronitrile", "C(/C#N)=C/C#N", "nitrile", "P"),
    ("vinylidene cyanide", "C=C(C#N)C#N", "nitrile", "P"),
    ("benzylidenemalononitrile", "C(c1ccccc1)=C(C#N)C#N", "nitrile", "P"),
    ("tetracyanoethylene", "C(C#N)(C#N)=C(C#N)C#N", "nitrile", "P"),
    # Nitroalkenes.
    ("nitroethylene", "C=C[N+](=O)[O-]", "nitro", "P"),
    ("2-nitropropene", "C=C(C)[N+](=O)[O-]", "nitro", "P"),
    ("trans-beta-nitrostyrene", "C(/c1ccccc1)=C/[N+](=O)[O-]", "nitro", "P"),
    # Sulfonyl and phosphoryl groups.
    ("methyl vinyl sulfone", "C=CS(C)(=O)=O", "sulfonyl", "P"),
    ("phenyl vinyl sulfone", "C=CS(=O)(=O)c1ccccc1", "sulfonyl", "P"),
    ("ethenesulfonyl fluoride", "C=CS(=O)(=O)F", "sulfonyl", "P"),
    ("dimethyl vinylphosphonate", "C=CP(=O)(OC)OC", "sulfonyl", "P"),
]


def geometry(smiles):
    """Returns the RDKit molecule with hydrogens and one MMFF94 conformer."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise ValueError(f"{smiles}: no conformer")
    if AllChem.MMFFOptimizeMolecule(mol, maxIters=2000) != 0:
        raise ValueError(f"{smiles}: MMFF94 did not converge")
    return mol


def frontier(mol, ends):
    """Returns (HOMO, LUMO, HOMO population, LUMO population) of the C=C
    between the two atoms of `ends`, with the energies in eV."""
    conformer = mol.GetConformer()
    atoms = [
        (atom.GetSymbol(), tuple(conformer.GetAtomPosition(atom.GetIdx())))
        for atom in mol.GetAtoms()
    ]
    molecule = gto.M(
        atom=atoms,
        unit="Angstrom",
        basis="6-31g*",
        cart=True,
        charge=0,
        spin=0,
        verbose=0,
    )
    hf = scf.RHF(molecule)
    hf.conv_tol = 1e-9
    hf.max_cycle = 200
    hf.kernel()
    if not hf.converged:
        raise ValueError("RHF did not converge")
    overlap = molecule.intor("int1e_ovlp")
    on_alkene = numpy.zeros(molecule.nao, dtype=bool)
    for index, label in enumerate(molecule.ao_labels(fmt=False)):
        on_alkene[index] = label[0] in ends
    coefficients = hf.mo_coeff
    # The Mulliken gross population of each orbital on the two carbons.
    population = numpy.einsum(
        "mi,mi->i", coefficients[on_alkene], (overlap @ coefficients)[on_alkene]
    )
    occupied = numpy.flatnonzero(hf.mo_occ > 0)
    virtual = numpy.flatnonzero(hf.mo_occ == 0)
    homo = max(
        (i for i in occupied if population[i] >= LEAST_POPULATION),
        key=lambda i: hf.mo_energy[i],
    )
    lumo = min(
        (i for i in virtual if population[i] >= LEAST_POPULATION),
        key=lambda i: hf.mo_energy[i],
    )
    return (
        hf.mo_energy[homo] * HARTREE_TO_EV,
        hf.mo_energy[lumo] * HARTREE_TO_EV,
        population[homo],
        population[lumo],
    )


def alkene(smiles):
    """Returns the positions of the two carbons of the first C=C that is
    not aromatic, smaller first."""
    mol = Chem.MolFromSmiles(smiles)
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtom(), bond.GetEndAtom()
        if (
            bond.GetBondType() == Chem.BondType.DOUBLE
            and a.GetSymbol() == "C"
            and b.GetSymbol() == "C"
        ):
            return tuple(sorted((a.GetIdx(), b.GetIdx())))
    raise ValueError(f"{smiles}: no C=C")


def main():
    print(
        f"# PySCF {pyscf.__version__}, RDKit {rdkit.__version__}, "
        "RHF/6-31G* on MMFF94 geometries"
    )
    print(
        "# Source: calculated for mini-mol by polarity_pyscf.py, which gives "
        "the method. The values have the licence of mini-mol (Apache-2.0)."
    )
    print(
        "# Columns: name, SMILES, C=C atoms, group, class, C=C HOMO (eV), "
        "C=C LUMO (eV), HOMO population, LUMO population"
    )
    for name, smiles, group, kind in MOLECULES:
        ends = alkene(smiles)
        homo, lumo, homo_population, lumo_population = frontier(geometry(smiles), ends)
        print(
            f"{name}\t{smiles}\t{ends[0]}-{ends[1]}\t{group}\t{kind}\t{homo:.2f}\t{lumo:.2f}"
            f"\t{homo_population:.2f}\t{lumo_population:.2f}"
        )
        sys.stdout.flush()


if __name__ == "__main__":
    main()
