# Calculates the reference values for a basis set other than STO-3G.
#
# Usage: hf_basis.py hf_reference.txt BASIS OUTPUT
#
# BASIS is the name of a basis set, or a file in the NWChem format. The
# functions are spherical if the BASIS line of the file contains SPHERICAL,
# and Cartesian otherwise, as in the crate.
#
# The molecules and their positions are those of hf_reference.txt. The
# output has the same format, with one more line for each molecule: the
# electron density at the probe point, in electrons per cubic bohr.
import sys
import numpy
from pyscf import gto, scf

BOHR = 0.529177210544
source, basis, target = sys.argv[1:4]
cartesian = not (basis.endswith(".nw") and any(
    line.split()[:1] == ["BASIS"] and "SPHERICAL" in line.split() for line in open(basis)))


def shells_of(symbols):
    # BASIS is the name of a basis set of PySCF, or a file in the NWChem
    # format. The tables of PySCF differ from those of the Basis Set
    # Exchange in the last digits, so use the file that the crate includes.
    if basis.endswith(".nw"):
        return {symbol: gto.basis.load(basis, symbol) for symbol in symbols}
    return basis


lines = open(source).read().splitlines()
out = []
i = 0
while i < len(lines):
    fields = lines[i].split()
    assert fields[0] == "molecule"
    smiles, count = fields[1], int(fields[2])
    atoms = [line.split() for line in lines[i + 1:i + 1 + count]]
    i += count + 2
    # A file that this script made also has a density line.
    if i < len(lines) and lines[i].startswith("density"):
        i += 1
    symbols = [a[1] for a in atoms]
    charges = [int(a[2]) for a in atoms]
    points = [tuple(float(x) for x in a[3:6]) for a in atoms]
    mol = gto.M(atom=[(s, tuple(x / BOHR for x in p)) for s, p in zip(symbols, points)],
                unit="Bohr", basis=shells_of(set(symbols)), charge=sum(charges), cart=cartesian, verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-12
    energy = mf.kernel()
    assert mf.converged, smiles
    dm = mf.make_rdm1()
    dipole = mf.dip_moment(mol, dm, unit="Debye", verbose=0)
    mulliken = mf.mulliken_pop(mol, dm, verbose=0)[1]
    # The probe point is 2.5, -1.5 and 1.0 bohr from the first atom.
    at = numpy.array(points[0]) / BOHR + numpy.array([2.5, -1.5, 1.0])
    with mol.with_rinv_origin(at):
        electrons = numpy.einsum("ij,ij", dm, mol.intor("int1e_rinv"))
    nuclei = sum(z / numpy.linalg.norm(r - at) for z, r in zip(mol.atom_charges(), mol.atom_coords()))
    values = mol.eval_gto("GTOval_cart" if cartesian else "GTOval_sph", at.reshape(1, 3))[0]
    density = values @ dm @ values
    out.append(f"molecule {smiles} {count} {float(energy)!r} {float(mol.energy_nuc())!r} "
               f"{float(dipole[0])!r} {float(dipole[1])!r} {float(dipole[2])!r} {float(nuclei - electrons)!r}")
    for s, c, p, q in zip(symbols, charges, points, mulliken):
        out.append(f"atom {s} {c} {p[0]!r} {p[1]!r} {p[2]!r} {float(q)!r}")
    out.append("orbitals " + " ".join(repr(float(e)) for e in mf.mo_energy))
    out.append(f"density {float(density)!r}")
open(target, "w").write("\n".join(out) + "\n")
