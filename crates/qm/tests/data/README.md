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
