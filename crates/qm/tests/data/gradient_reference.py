# Calculates the reference values of the gradient of the Hartree-Fock energy.
#
# Usage: gradient_reference.py SOURCE BASIS OUTPUT
#
#   uv run --with pyscf==2.15.0 python -I gradient_reference.py \
#       hf_reference.txt sto-3g closed.txt
#
# SOURCE is hf_reference.txt or uhf_reference.txt: the script reads the
# molecules and their positions from it. A molecule of hf_reference.txt is a
# singlet and uses restricted Hartree-Fock. A molecule of uhf_reference.txt
# uses unrestricted Hartree-Fock. BASIS is the name of a basis set of PySCF,
# or a file in the NWChem format. The functions are spherical if the BASIS
# line of the file contains SPHERICAL, and Cartesian otherwise, as in the
# crate.
#
# The first line of the output is a comment with the version of PySCF. Each
# molecule has a header line and one line for each atom:
#
#   molecule SMILES ATOMS MULTIPLICITY HF_ENERGY
#   atom SYMBOL CHARGE X Y Z GX GY GZ
#
# GX, GY and GZ are the derivative of the energy with respect to the
# position of the atom, in hartree for each bohr. Energies are in hartree
# and positions in angstroms.
import sys
import pyscf
from pyscf import gto, lib, scf

BOHR = 0.529177210544
source, basis, target = sys.argv[1:4]
cartesian = not (basis.endswith(".nw") and any(
    line.split()[:1] == ["BASIS"] and "SPHERICAL" in line.split() for line in open(basis)))


def shells_of(symbols):
    # The tables of PySCF differ from those of the Basis Set Exchange in the
    # last digits, so use the file that the crate includes.
    if basis.endswith(".nw"):
        return {symbol: gto.basis.load(basis, symbol) for symbol in symbols}
    return basis


lines = open(source).read().splitlines()
out = [f"# PySCF {pyscf.__version__}"]
i = 0
while i < len(lines):
    fields = lines[i].split()
    assert fields[0] == "molecule"
    smiles, count = fields[1], int(fields[2])
    # The header of uhf_reference.txt has the multiplicity and <S^2>.
    multiplicity = int(fields[3]) if len(fields) == 11 else 1
    atoms = [line.split() for line in lines[i + 1:i + 1 + count]]
    i += 1 + count
    while i < len(lines) and not lines[i].startswith("molecule"):
        i += 1
    symbols = [a[1] for a in atoms]
    charges = [int(a[2]) for a in atoms]
    points = [tuple(float(x) for x in a[3:6]) for a in atoms]
    mol = gto.M(atom=[(s, tuple(x / BOHR for x in p)) for s, p in zip(symbols, points)],
                unit="Bohr", basis=shells_of(set(symbols)), charge=sum(charges),
                spin=multiplicity - 1, cart=cartesian, verbose=0)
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
        # As in uhf_reference.py: follow each internal instability.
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
    # The gradient needs an accurate density. The default gradient limit of
    # PySCF leaves the density less accurate than the energy, so continue
    # from the result with a smaller limit.
    mf.max_cycle = 500
    mf.conv_tol_grad = 1e-9
    mf.kernel(mf.make_rdm1())
    assert mf.converged, (smiles, "gradient limit")
    gradient = mf.nuc_grad_method().kernel()
    out.append(f"molecule {smiles} {count} {multiplicity} {float(mf.e_tot)!r}")
    for s, c, p, g in zip(symbols, charges, points, gradient):
        out.append(f"atom {s} {c} {p[0]!r} {p[1]!r} {p[2]!r} "
                   f"{float(g[0])!r} {float(g[1])!r} {float(g[2])!r}")
open(target, "w").write("\n".join(out) + "\n")
