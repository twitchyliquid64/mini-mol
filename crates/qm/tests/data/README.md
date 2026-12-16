# Fixtures

`hf_reference.txt` is 23 small molecules and atoms, each with every
hydrogen an atom, in a shape RDKit made and then knocked out of true so
that nothing is zero by symmetry. With each is what PySCF's restricted
Hartree–Fock gives it there in the STO-3G basis: the energy, the
nuclei's repulsion, the dipole about the origin in debye, the
electrostatic potential at a point 2.5, −1.5 and 1.0 bohr along x, y and
z from the first atom, each atom's Mulliken charge, and the orbitals'
energies. Energies and the potential are in hartree, places in
ångströms.

`hf_reference.py` made it, with PySCF 2.15.0 and RDKit 2026.09.3.

`hf_reference_6-31g.txt`, `hf_reference_6-31g_star.txt`,
`hf_reference_cc-pvdz.txt`, `hf_reference_cc-pvtz.txt` and
`hf_reference_def2-tzvp.txt` contain the same molecules at the same
positions, with the results of PySCF in those basis sets.

Each molecule in the three files has a `density` line: the electron
density at the same point as the potential, in electrons per cubic bohr.

`hf_basis.py` calculates the values of a file with PySCF 2.15.0. It reads
the positions from `hf_reference.txt`. For 6-31G and 6-31G* it reads the
basis set from the table in `src/basis`, so that PySCF and the crate use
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
