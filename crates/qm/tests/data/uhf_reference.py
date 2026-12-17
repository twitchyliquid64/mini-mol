# Calculates the reference values of unrestricted Hartree-Fock.
#
# Usage: uhf_reference.py BASIS OUTPUT
#
# BASIS is the name of a basis set of PySCF, or a file in the NWChem format.
# The functions are spherical if the BASIS line of the file contains
# SPHERICAL, and Cartesian otherwise, as in the crate.
#
# Each molecule has a header line, one line for each atom, the orbital
# energies of the alpha and the beta electrons, and the density and the
# spin density at the probe point:
#
#   molecule SMILES ATOMS MULTIPLICITY ENERGY REPULSION DX DY DZ POTENTIAL S2
#   atom SYMBOL CHARGE X Y Z MULLIKEN_CHARGE MULLIKEN_SPIN
#   alpha E1 E2 ...
#   beta E1 E2 ...
#   density DENSITY SPIN_DENSITY
#
# Energies are in hartree, positions in angstroms, the dipole about the
# origin in debye, and densities in electrons per cubic bohr. The probe
# point is 2.5, -1.5 and 1.0 bohr from the first atom.
import sys
import numpy
from pyscf import gto, lib, scf

BOHR = 0.529177210544
basis, target = sys.argv[1:3]
cartesian = not (basis.endswith(".nw") and any(
    line.split()[:1] == ["BASIS"] and "SPHERICAL" in line.split() for line in open(basis)))

# SMILES, multiplicity, and (symbol, formal charge, x, y, z) in angstroms.
# The positions are near the equilibrium geometries, with each atom moved a
# little so that nothing is zero by symmetry.
#
# There is no linear radical such as OH or NO: its unpaired electron is in
# one of two orbitals of the same energy, and the choice is arbitrary. The
# energy does not depend on the choice, but the density at a point does.
#
# There is no hydrogen atom: for one electron, PySCF replaces UHF by its
# HF1e class, whose virtual orbital energies are those of the core
# Hamiltonian.
MOLECULES = [
    ("[Li]", 2, [("Li", 0, -0.1, 0.05, 0.2)]),
    ("[N]", 4, [("N", 0, 0.0, 0.1, -0.1)]),
    ("[NH2]", 2, [("N", 0, 0.01, 0.0, -0.02), ("H", 0, 0.0, 0.80, 0.61),
                  ("H", 0, 0.03, -0.81, 0.58)]),
    ("[CH3]", 2, [("C", 0, 0.0, 0.02, 0.0), ("H", 0, 1.08, 0.0, 0.03),
                  ("H", 0, -0.53, 0.95, -0.02), ("H", 0, -0.55, -0.92, 0.04)]),
    ("[CH2]", 3, [("C", 0, 0.0, 0.0, 0.0), ("H", 0, 0.0, 0.99, 0.6),
                  ("H", 0, 0.02, -1.0, 0.58)]),
    ("O=O", 3, [("O", 0, 0.0, 0.0, 0.0), ("O", 0, 0.03, -0.02, 1.21)]),
    ("[O]O", 2, [("O", 0, 0.0, 0.0, 0.0), ("O", 0, 0.02, 0.01, 1.33),
                 ("H", 0, 0.94, 0.05, 1.55)]),
    ("[CH]=O", 2, [("C", 0, 0.0, 0.0, 0.0), ("O", 0, 0.01, -0.02, 1.18),
                   ("H", 0, 0.96, 0.03, -0.55)]),
    ("[NH3+]", 2, [("N", 1, 0.0, 0.0, 0.02), ("H", 0, 1.02, 0.0, 0.0),
                   ("H", 0, -0.5, 0.88, -0.03), ("H", 0, -0.51, -0.89, 0.0)]),
    ("[SiH3]", 2, [("Si", 0, 0.0, 0.0, 0.0), ("H", 0, 1.48, 0.0, 0.3),
                   ("H", 0, -0.74, 1.27, 0.32), ("H", 0, -0.73, -1.29, 0.28)]),
    ("[PH2]", 2, [("P", 0, 0.0, 0.01, 0.0), ("H", 0, 0.02, 1.02, 0.95),
                  ("H", 0, 0.0, -1.03, 0.93)]),
]


def shells_of(symbols):
    # The tables of PySCF differ from those of the Basis Set Exchange in the
    # last digits, so use the file that the crate includes.
    if basis.endswith(".nw"):
        return {symbol: gto.basis.load(basis, symbol) for symbol in symbols}
    return basis


out = []
for smiles, multiplicity, atoms in MOLECULES:
    symbols = [a[0] for a in atoms]
    charges = [a[1] for a in atoms]
    points = [a[2:5] for a in atoms]
    mol = gto.M(atom=[(s, tuple(x / BOHR for x in p)) for s, p in zip(symbols, points)],
                unit="Bohr", basis=shells_of(set(symbols)), charge=sum(charges),
                spin=multiplicity - 1, cart=cartesian, verbose=0)
    # UHF can converge to a state above the lowest state, and the state
    # depends on the start. Start from the core Hamiltonian and from the
    # default guess of PySCF, and keep the lower result.
    runs = []
    for guess in ["1e", "minao"]:
        run = scf.UHF(mol)
        run.conv_tol = 1e-12
        run.init_guess = guess
        run.kernel()
        assert run.converged, (smiles, guess)
        runs.append(run)
    mf = min(runs, key=lambda run: run.e_tot)
    # The result can be a saddle point of the energy. Follow each internal
    # instability to a lower result, as the crate does.
    for _ in range(3):
        try:
            orbitals, _, stable, _ = mf.stability(return_status=True)
        except lib.exceptions.LinearDependencyError:
            # PySCF finds no start for its eigenvalue solver when no
            # rotation is near an instability, as for the Li atom.
            break
        if stable:
            break
        mf.max_cycle = 500
        # The result converges slowly, so the default gradient limit of
        # PySCF leaves the density less accurate than the energy.
        mf.conv_tol_grad = 1e-9
        mf.kernel(mf.make_rdm1(orbitals, mf.mo_occ))
        assert mf.converged, (smiles, "stability")
    energy = mf.e_tot
    dm = mf.make_rdm1()
    total, spin = dm[0] + dm[1], dm[0] - dm[1]
    s = mol.intor("int1e_ovlp")
    dipole = mf.dip_moment(mol, dm, unit="Debye", verbose=0)
    # Mulliken populations: the diagonal of D S, summed over the functions
    # of each atom.
    slices = mol.aoslice_by_atom()

    def by_atom(d):
        held = (d @ s).diagonal()
        return [held[start:stop].sum() for _, _, start, stop in slices]

    electrons_on = by_atom(total)
    spin_on = by_atom(spin)
    at = numpy.array(points[0]) / BOHR + numpy.array([2.5, -1.5, 1.0])
    with mol.with_rinv_origin(at):
        electrons = numpy.einsum("ij,ij", total, mol.intor("int1e_rinv"))
    nuclei = sum(z / numpy.linalg.norm(r - at) for z, r in zip(mol.atom_charges(), mol.atom_coords()))
    values = mol.eval_gto("GTOval_cart" if cartesian else "GTOval_sph", at.reshape(1, 3))[0]
    s2 = mf.spin_square()[0]
    out.append(f"molecule {smiles} {len(atoms)} {multiplicity} {float(energy)!r} "
               f"{float(mol.energy_nuc())!r} {float(dipole[0])!r} {float(dipole[1])!r} "
               f"{float(dipole[2])!r} {float(nuclei - electrons)!r} {float(s2)!r}")
    for symbol, charge, point, z, n, m in zip(symbols, charges, points, mol.atom_charges(),
                                              electrons_on, spin_on):
        out.append(f"atom {symbol} {charge} {point[0]!r} {point[1]!r} {point[2]!r} "
                   f"{float(z - n)!r} {float(m)!r}")
    out.append("alpha " + " ".join(repr(float(e)) for e in mf.mo_energy[0]))
    out.append("beta " + " ".join(repr(float(e)) for e in mf.mo_energy[1]))
    out.append(f"density {float(values @ total @ values)!r} {float(values @ spin @ values)!r}")
open(target, "w").write("\n".join(out) + "\n")
