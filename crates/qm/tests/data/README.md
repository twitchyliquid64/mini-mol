# Fixtures

`hf_reference.txt` contains 23 small molecules and atoms. Every hydrogen
is an atom. RDKit made the positions, and the script then moved each atom
by a small amount, so that no value is zero because of symmetry. For each
molecule, the file gives the results of restricted Hartree–Fock in PySCF
in the STO-3G basis: the energy, the nuclear repulsion energy, the dipole
about the origin in debye, the electrostatic potential at a point 2.5,
−1.5 and 1.0 bohr along x, y and z from the first atom, the Mulliken
charge of each atom, and the orbital energies. Energies and the potential
are in hartree. Positions are in ångströms.

`hf_reference.py` made the file, with PySCF 2.15.0 and RDKit 2026.09.3.

`hf_reference_6-31g.txt`, `hf_reference_6-31g_star.txt`,
`hf_reference_cc-pvdz.txt`, `hf_reference_cc-pvtz.txt` and
`hf_reference_def2-tzvp.txt` contain the same molecules at the same
positions, with the results of PySCF in those basis sets.

Each molecule in all six files has a `density` line: the electron
density at the same point as the potential, in electrons per cubic bohr.

`hf_basis.py` calculates the values of a file with PySCF 2.15.0. It reads
the positions from `hf_reference.txt`. For each basis set other than
STO-3G, it reads the table in `src/basis`, so that PySCF and the crate use
the same exponents and coefficients:

```sh
python hf_basis.py hf_reference.txt sto-3g hf_reference.txt
python hf_basis.py hf_reference.txt ../../src/basis/6-31g_star.nw hf_reference_6-31g_star.txt
```

```sh
python hf_basis.py hf_reference.txt ../../src/basis/cc-pvtz.nw hf_reference_cc-pvtz.txt
```

The script uses the form of the functions that the `BASIS` line of the
table gives, as the crate does. The d functions of 6-31G* are Cartesian
(`cart=True`). The functions of cc-pVDZ, cc-pVTZ and def2-TZVP are
spherical (`cart=False`). The three tables are from the Basis Set
Exchange, for elements 1 to 18, in the NWChem format.

`uhf_reference.txt`, `uhf_reference_6-31g_star.txt` and
`uhf_reference_cc-pvdz.txt` contain 11 open-shell molecules and atoms
(radicals, triplet CH₂ and O₂, the nitrogen atom as a quartet), with the
results of unrestricted Hartree–Fock in PySCF 2.15.0. `uhf_reference.py`
has the positions, and its header describes the format:

```sh
python uhf_reference.py sto-3g uhf_reference.txt
python uhf_reference.py ../../src/basis/cc-pvdz.nw uhf_reference_cc-pvdz.txt
```

UHF can converge to a state above the lowest state. The script runs
PySCF from two starts, the core Hamiltonian and its default guess, and
keeps the lower energy. The result can still be a saddle point of the
energy, as for O₂ in STO-3G. The script then follows each internal
instability that the stability analysis of PySCF finds to a lower result,
as the crate does. `mp2_reference.py` uses the same unrestricted results. There is no linear radical such as OH or NO, and
no open-shell atom with a partly filled p shell other than nitrogen: the
unpaired electron of such a molecule is in one of several orbitals of the
same energy, so the density at a point depends on an arbitrary choice.
There is no hydrogen atom, because PySCF calculates one electron with its
`HF1e` class, whose empty orbitals have other energies.

`mp2_reference.txt`, `mp2_reference_6-31g_star.txt` and
`mp2_reference_cc-pvdz.txt` contain the 23 closed-shell molecules of
`hf_reference.txt` and the 11 open-shell molecules of
`uhf_reference.txt`, at the same positions, with the MP2 correlation
energy of PySCF 2.15.0 (`mp.MP2`) and its same-spin and opposite-spin
parts. Each molecule has two MP2 lines: all electrons, and the frozen
core. `mp2_reference.py` has the format in its header. It makes one file
from each source, so a file is two runs:

```sh
python mp2_reference.py hf_reference.txt sto-3g closed.txt
python mp2_reference.py uhf_reference.txt sto-3g open.txt
cat closed.txt open.txt > mp2_reference.txt
```

`ccsd_reference.txt`, `ccsd_reference_6-31g_star.txt` and
`ccsd_reference_cc-pvdz.txt` contain the same 34 molecules at the same
positions, with the coupled-cluster results of PySCF 2.15.0: the MP2 and
CCSD correlation energies and the energy of the perturbative triples
correction (`ccsd_t`). A closed-shell molecule uses `cc.RCCSD` and an
open-shell molecule `cc.UCCSD`, with the unrestricted results of
`mp2_reference.py`. Each molecule has two lines: all electrons, and the
frozen core. `ccsd_reference.py` has the format in its header. It makes
one file from each source, so a file is two runs:

```sh
uv run --with pyscf==2.15.0 python -I ccsd_reference.py \
    hf_reference.txt ../../src/basis/cc-pvdz.nw closed.txt
uv run --with pyscf==2.15.0 python -I ccsd_reference.py \
    uhf_reference.txt ../../src/basis/cc-pvdz.nw open.txt
cat closed.txt open.txt > ccsd_reference_cc-pvdz.txt
```

`gradient_reference.txt`, `gradient_reference_6-31g_star.txt` and
`gradient_reference_cc-pvdz.txt` contain the 23 closed-shell molecules of
`hf_reference.txt` and the 11 open-shell molecules of
`uhf_reference.txt`, at the same positions, with the gradient of the
Hartree–Fock energy of PySCF 2.15.0: the derivative of the energy with
respect to the position of each atom, in hartree for each bohr. The
closed-shell molecules use the restricted method. The open-shell
molecules use the unrestricted method, with the two starts and the
stability analysis of `uhf_reference.py`. `gradient_reference.py` has the
format in its header. The SCF of PySCF continues to a gradient limit of
10⁻⁹ (`conv_tol_grad`) before the gradient, because the error of the
gradient is proportional to the error of the density. The script makes
one file from each source, so a file is two runs. The second file loses
its first line, which is the comment with the version of PySCF:

```sh
uv run --with pyscf==2.15.0 python -I gradient_reference.py \
    hf_reference.txt ../../src/basis/cc-pvdz.nw closed.txt
uv run --with pyscf==2.15.0 python -I gradient_reference.py \
    uhf_reference.txt ../../src/basis/cc-pvdz.nw open.txt
(cat closed.txt; tail -n +2 open.txt) > gradient_reference_cc-pvdz.txt
```

`minimum_reference.txt` and `minimum_reference_6-31g_star.txt` contain
the minimum of the Hartree–Fock energy of 19 closed-shell and 9
open-shell molecules of `gradient_reference.txt`: the energy and the
position of each atom at the minimum that geomeTRIC 1.1.1 finds from the
start positions with the energy and the gradient of PySCF 2.15.0. The
closed-shell molecules use the restricted method, and the open-shell
molecules the unrestricted method. `minimum_reference.py` has the format
in its header. The files do not have the atoms and the acetate ion, whose
methyl group turns with almost no change of the energy. The limits of
geomeTRIC are smaller than its defaults: the largest element of the
gradient at each minimum is less than 2 × 10⁻⁶ hartree for each bohr. For
an open-shell molecule, the script checks that the result at the minimum
is stable. `tests/minimum.rs` minimises the energy of the crate from the
same start positions and compares the energy and the distances between
the atoms at the minimum:

```sh
uv run --with pyscf==2.15.0 --with geometric==1.1.1 python -I \
    minimum_reference.py gradient_reference.txt sto-3g minimum_reference.txt
uv run --with pyscf==2.15.0 --with geometric==1.1.1 python -I \
    minimum_reference.py gradient_reference.txt ../../src/basis/6-31g_star.nw \
    minimum_reference_6-31g_star.txt
```

`minimum_reference_pyqint.txt` contains the 19 closed-shell molecules of
`minimum_reference.txt`, from the same start positions, with the results
of restricted Hartree–Fock in STO-3G of PyQInt 1.6.0: the energy and the
gradient at the start, and the energy and the position of each atom at the
minimum that the minimiser of PyQInt finds. PyQInt has its own integrals,
SCF procedure, gradient and minimiser, and shares no code with PySCF, so
the file is a second, independent reference. `minimum_reference_pyqint.py`
has the format in its header. It uses the STO-3G table of PyQInt, which
differs from the table of the crate in the last digits. The largest
element of the gradient at each minimum is less than 10⁻⁶ hartree for each
bohr. The script takes about 10 minutes:

```sh
uv run --with pyqint==1.6.0 python -I minimum_reference_pyqint.py \
    gradient_reference.txt sto3g minimum_reference_pyqint.txt
```
