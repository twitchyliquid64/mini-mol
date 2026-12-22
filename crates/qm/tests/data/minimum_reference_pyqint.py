# Calculates the reference values of the minimum of the restricted
# Hartree-Fock energy with PyQInt, a program that has its own integrals, SCF
# procedure, gradient and minimiser. It shares no code with PySCF.
#
# Usage: minimum_reference_pyqint.py SOURCE BASIS OUTPUT
#
#   uv run --with pyqint==1.6.0 python -I minimum_reference_pyqint.py \
#       gradient_reference.txt sto3g minimum_reference_pyqint.txt
#
# SOURCE is a file in the format of gradient_reference.txt: the script reads
# the molecules and their start positions from it. It does not use the
# energies and the gradients of SOURCE. BASIS is the name of a basis set of
# PyQInt: sto3g, or p631 for 6-31G.
#
# The script writes only the singlets, because the minimiser of PyQInt uses
# restricted Hartree-Fock. It does not write the atoms, which have no minimum
# to find, and the molecules of SKIPPED, for the reason that SKIPPED gives.
#
# The first line of the output is a comment with the version. Each molecule
# has a header line and one line for each atom:
#
#   molecule SMILES ATOMS MULTIPLICITY START_ENERGY MINIMUM_ENERGY
#   atom SYMBOL CHARGE X Y Z GX GY GZ MX MY MZ
#
# X, Y and Z are the start position of the atom. GX, GY and GZ are the
# derivative of the energy at the start with respect to the position of the
# atom, in hartree for each bohr. MX, MY and MZ are the position of the atom
# at the minimum. Energies are in hartree and positions in angstroms.
import sys
import numpy
import pyqint
from pyqint import HF, GeometryOptimization, Molecule

BOHR = 0.529177210544
# The largest element of the gradient at a minimum, in hartree for each bohr.
GRADIENT_LIMIT = 2e-6
source, basis, target = sys.argv[1:4]

# The molecules that have no reference, with the reason.
SKIPPED = {
    # The positions at a minimum that is not sharp depend on the limits of
    # the minimisation.
    "CC(=O)[O-]": "the methyl group turns with almost no change of the energy",
}


def molecule_of(symbols, charges, points):
    """Returns the molecule of PyQInt with the atoms at `points`, in bohr."""
    mol = Molecule("reference")
    for symbol, point in zip(symbols, points):
        mol.add_atom(symbol, *(float(x) for x in point), unit="bohr")
    mol.set_charge(sum(charges))
    return mol


out = [f"# PyQInt {pyqint.__version__}"]
lines = [line.split() for line in open(source) if not line.startswith("#")]
while lines:
    _, smiles, count, multiplicity = lines.pop(0)[:4]
    count, multiplicity = int(count), int(multiplicity)
    atoms = [lines.pop(0) for _ in range(count)]
    if count == 1 or multiplicity != 1 or smiles in SKIPPED:
        continue
    symbols = [a[1] for a in atoms]
    charges = [int(a[2]) for a in atoms]
    points = numpy.array([[float(x) for x in a[3:6]] for a in atoms])
    start = HF(molecule_of(symbols, charges, points / BOHR), basis).rhf(
        calc_forces=True, tolerance=1e-12, tolerance_grad=1e-9, itermax=500)
    assert start["converged"], smiles
    # PyQInt names the derivative of the energy "forces".
    gradient = numpy.array(start["forces"])
    # The minimiser of PyQInt can stop before its limit, because its SCF
    # procedure has a larger limit than the calculations of this script. So
    # minimise again from the result until the gradient of a calculation
    # with small limits is zero.
    minimum = points / BOHR
    for _ in range(6):
        found = GeometryOptimization(molecule_of(symbols, charges, minimum), basis).run(gtol=1e-6)
        minimum = numpy.array(found["coordinates"][-1]).reshape(count, 3)
        end = HF(molecule_of(symbols, charges, minimum), basis).rhf(
            calc_forces=True, tolerance=1e-12, tolerance_grad=1e-9, itermax=500)
        assert end["converged"], smiles
        largest = numpy.abs(numpy.array(end["forces"])).max()
        if largest < GRADIENT_LIMIT:
            break
    else:
        raise SystemExit(f"{smiles}: the gradient at the end is {largest}")
    out.append(f"molecule {smiles} {count} 1 {float(start['energy'])!r} {float(end['energy'])!r}")
    for s, c, p, g, m in zip(symbols, charges, points, gradient, minimum * BOHR):
        numbers = [*p, *g, *m]
        out.append(f"atom {s} {c} " + " ".join(repr(float(x)) for x in numbers))
    print(smiles, float(start["energy"]), float(end["energy"]), largest, file=sys.stderr)
open(target, "w").write("\n".join(out) + "\n")
