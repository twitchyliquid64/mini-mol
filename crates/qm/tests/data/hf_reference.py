import sys, random
import numpy
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, scf

BOHR = 0.529177210544
smiles = ["[H][H]", "[He]", "[HH+][He]", "[Li][H]", "O", "[OH-]", "[OH3+]", "N", "C", "F", "[Ne]",
          "C=O", "C=C", "C#N", "CO", "[Na+].[Cl-]", "[SiH4]", "P", "S", "Cl", "[Ar]", "CS", "CC(=O)[O-]"]
out = []
for smi in smiles:
    if smi == "[HH+][He]":
        # RDKit will not have a helium with a bond.
        symbols, charges = ["He", "H"], [1, 0]
        points = [(0.0, 0.0, 0.0), (0.1, -0.2, 0.7743)]
    elif smi == "[Na+].[Cl-]":
        # Nor does it know how far apart to put two ions.
        symbols, charges = ["Na", "Cl"], [1, -1]
        points = [(0.3, 0.1, -0.2), (1.2, -1.4, 1.5)]
    else:
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        AllChem.EmbedMolecule(m, randomSeed=7)
        # Knock every atom a little out of place, so nothing is zero by symmetry.
        rng = random.Random(11)
        conf = m.GetConformer()
        symbols = [a.GetSymbol() for a in m.GetAtoms()]
        charges = [a.GetFormalCharge() for a in m.GetAtoms()]
        points = []
        for a in m.GetAtoms():
            p = conf.GetAtomPosition(a.GetIdx())
            points.append((p.x + rng.uniform(-.08, .08), p.y + rng.uniform(-.08, .08), p.z + rng.uniform(-.08, .08)))
    mol = gto.M(atom=[(s, tuple(x / BOHR for x in p)) for s, p in zip(symbols, points)],
                unit="Bohr", basis="sto-3g", charge=sum(charges), cart=True, verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-12
    energy = mf.kernel()
    assert mf.converged, smi
    dm = mf.make_rdm1()
    dipole = mf.dip_moment(mol, dm, unit="Debye", verbose=0)
    mulliken = mf.mulliken_pop(mol, dm, verbose=0)[1]
    # The potential a little way off the first atom, in hartree per unit of charge.
    at = numpy.array(points[0]) / BOHR + numpy.array([2.5, -1.5, 1.0])
    with mol.with_rinv_origin(at):
        electrons = numpy.einsum("ij,ij", dm, mol.intor("int1e_rinv"))
    nuclei = sum(z / numpy.linalg.norm(r - at) for z, r in zip(mol.atom_charges(), mol.atom_coords()))
    out.append(f"molecule {smi} {len(symbols)} {float(energy)!r} {float(mol.energy_nuc())!r} "
               f"{float(dipole[0])!r} {float(dipole[1])!r} {float(dipole[2])!r} {float(nuclei - electrons)!r}")
    for s, c, p, q in zip(symbols, charges, points, mulliken):
        out.append(f"atom {s} {c} {p[0]!r} {p[1]!r} {p[2]!r} {float(q)!r}")
    out.append("orbitals " + " ".join(repr(float(e)) for e in mf.mo_energy))
open(sys.argv[1], "w").write("\n".join(out) + "\n")
