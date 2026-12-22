# Calculates the reference values of the minimum of the Hartree-Fock energy:
# the positions of the atoms at which the gradient of the energy is zero.
#
# Usage: minimum_reference.py SOURCE BASIS OUTPUT
#
#   uv run --with pyscf==2.15.0 --with geometric==1.1.1 python -I \
#       minimum_reference.py gradient_reference.txt sto-3g minimum_reference.txt
#
# SOURCE is a file in the format of gradient_reference.txt: the script reads
# the molecules, their multiplicities and their start positions from it. It
# does not use the energies and the gradients of SOURCE. A singlet uses
# restricted Hartree-Fock. Every other multiplicity uses unrestricted
# Hartree-Fock. BASIS is the name of a basis set of PySCF, or a file in the
# NWChem format. The functions are spherical if the BASIS line of the file
# contains SPHERICAL, and Cartesian otherwise, as in the crate.
#
# The script does not write the atoms, which have no minimum to find, and
# the molecules of SKIPPED, for the reason that SKIPPED gives.
#
# geomeTRIC moves the atoms from the start positions to the nearest minimum
# of the energy of PySCF. The limits are smaller than the defaults of
# geomeTRIC, so that the energy at the minimum is exact to about 1e-9
# hartree.
#
# The first line of the output is a comment with the versions. Each molecule
# has a header line and one line for each atom:
#
#   molecule SMILES ATOMS MULTIPLICITY START_ENERGY MINIMUM_ENERGY
#   atom SYMBOL CHARGE X Y Z MX MY MZ
#
# X, Y and Z are the start position of the atom. MX, MY and MZ are its
# position at the minimum. Energies are in hartree and positions in
# angstroms.
import sys
import geometric
import numpy
import pyscf
from pyscf import gto, lib, scf
from pyscf.geomopt.geometric_solver import optimize

BOHR = 0.529177210544
source, basis, target = sys.argv[1:4]
cartesian = not (basis.endswith(".nw") and any(
    line.split()[:1] == ["BASIS"] and "SPHERICAL" in line.split() for line in open(basis)))

# The molecules that have no reference, with the reason.
SKIPPED = {
    # The positions at a minimum that is not sharp depend on the limits of
    # the minimisation.
    "CC(=O)[O-]": "the methyl group turns with almost no change of the energy",
}

# The limits of geomeTRIC, in atomic units.
LIMITS = {
    "convergence_energy": 1e-10,
    "convergence_grms": 3e-7,
    "convergence_gmax": 5e-7,
    "convergence_drms": 1e-5,
    "convergence_dmax": 2e-5,
}


def shells_of(symbols):
    # The tables of PySCF differ from those of the Basis Set Exchange in the
    # last digits, so use the file that the crate includes.
    if basis.endswith(".nw"):
        return {symbol: gto.basis.load(basis, symbol) for symbol in symbols}
    return basis


def solved(mol, multiplicity, smiles):
    """Returns the converged Hartree-Fock result of `mol`."""
    if multiplicity == 1:
        mf = scf.RHF(mol)
        mf.conv_tol = 1e-12
        mf.kernel()
        assert mf.converged, smiles
    else:
        # As in uhf_reference.py: keep the lower of two starts.
        runs = []
        for guess in ["1e", "minao"]:
            run = scf.UHF(mol)
            run.conv_tol = 1e-12
            run.init_guess = guess
            run.kernel()
            assert run.converged, (smiles, guess)
            runs.append(run)
        mf = min(runs, key=lambda run: run.e_tot)
        follow_instabilities(mf, smiles)
    # The gradient needs an accurate density, as in gradient_reference.py.
    mf.max_cycle = 500
    mf.conv_tol_grad = 1e-9
    mf.kernel(mf.make_rdm1())
    assert mf.converged, (smiles, "gradient limit")
    return mf


def follow_instabilities(mf, smiles):
    """Follows each internal instability of the unrestricted result `mf` to
    a lower result, as uhf_reference.py does. Returns True if the result
    changed."""
    changed = False
    for _ in range(3):
        try:
            orbitals, _, stable, _ = mf.stability(return_status=True)
        except lib.exceptions.LinearDependencyError:
            break
        if stable:
            break
        mf.max_cycle = 500
        mf.kernel(mf.make_rdm1(orbitals, mf.mo_occ))
        assert mf.converged, (smiles, "stability")
        changed = True
    return changed


out = [f"# PySCF {pyscf.__version__}, geomeTRIC {geometric.__version__}"]
lines = [line.split() for line in open(source) if not line.startswith("#")]
while lines:
    _, smiles, count, multiplicity = lines.pop(0)[:4]
    count, multiplicity = int(count), int(multiplicity)
    atoms = [lines.pop(0) for _ in range(count)]
    if count == 1 or smiles in SKIPPED:
        continue
    symbols = [a[1] for a in atoms]
    charges = [int(a[2]) for a in atoms]
    points = [tuple(float(x) for x in a[3:6]) for a in atoms]
    mol = gto.M(atom=[(s, tuple(x / BOHR for x in p)) for s, p in zip(symbols, points)],
                unit="Bohr", basis=shells_of(set(symbols)), charge=sum(charges),
                spin=multiplicity - 1, cart=cartesian, verbose=0)
    mf = solved(mol, multiplicity, smiles)
    start_energy = float(mf.e_tot)
    # Each step of geomeTRIC starts from the orbitals of the step before, so
    # the result stays on the same solution.
    for _ in range(4):
        mol = optimize(mf, maxsteps=500, **LIMITS)
        last = mf
        mf = solved(mol, multiplicity, smiles) if multiplicity == 1 else scf.UHF(mol)
        if multiplicity != 1:
            # Continue from the orbitals at the end of the minimisation, and
            # check that the result is still stable.
            mf.conv_tol = 1e-12
            mf.conv_tol_grad = 1e-9
            mf.max_cycle = 500
            mf.kernel(last.make_rdm1())
            assert mf.converged, (smiles, "minimum")
            if follow_instabilities(mf, smiles):
                # The result at the minimum was not stable. Minimise again
                # from the stable result.
                continue
        break
    else:
        raise SystemExit(f"{smiles}: no stable minimum")
    gradient = mf.nuc_grad_method().kernel()
    assert numpy.abs(gradient).max() < 2e-6, (smiles, numpy.abs(gradient).max())
    minimum = mol.atom_coords() * BOHR
    out.append(f"molecule {smiles} {count} {multiplicity} {start_energy!r} {float(mf.e_tot)!r}")
    for s, c, p, m in zip(symbols, charges, points, minimum):
        out.append(f"atom {s} {c} {p[0]!r} {p[1]!r} {p[2]!r} "
                   f"{float(m[0])!r} {float(m[1])!r} {float(m[2])!r}")
    print(smiles, multiplicity, start_energy, float(mf.e_tot), file=sys.stderr)
open(target, "w").write("\n".join(out) + "\n")
