# Fixtures

Files of the PDB, cut down to the two categories read here, `_atom_site`
and `_struct_conn`, with every row of those as the PDB has it:

- `1CRN.cif`: crambin. One chain of 46 residues, three disulfides.
- `157D.cif`: an RNA duplex of two 12-residue strands, with its waters.
- `3NIR.cif`: crambin at 0.48 Å. Hydrogens, alternate locations in most
  residues, two positions that are a mixture of two residues, ethanol.
- `6VXX_glycan.cif`: three residues of chain A of 6VXX and the two-sugar
  glycan on the asparagine in the middle.

`components/` holds the CCD components these use that `mm-parse` does
not already test with. It also holds `ZN`, which a test adds to `1CRN`
to read a metal coordination.
