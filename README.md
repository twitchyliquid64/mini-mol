# mini-mol

A small library for chemistry and molecular work: representing molecules, naming them and rendering them.

## Crate map

| Crate     | Role |
|-----------|------|
| `mm-core` (`crates/core`) | The library: molecule representation, naming and rendering. |
| `mm-parse` (`crates/parse`) | Readers for molecule file formats, built on nom. So far CIF, and the PDB's Chemical Component Dictionary on top of it. |
| `mm` (`crates/mm`) | A small command-line frontend over `mm-core`. |
