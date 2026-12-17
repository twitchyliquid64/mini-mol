//! The Gaussian cube file format.
//!
//! A cube file contains the atoms of a molecule and the values of a field
//! on a lattice. Most programs that display molecules read the format and
//! draw a surface of constant value.

use std::io::{self, Write};

use mm_space::{Lattice, Point3, Samples, sample};

use crate::BOHR_IN_ANGSTROM;
use crate::system::System;

/// The number of values in one line of a cube file.
const COLUMNS: usize = 6;

/// A cube file in progress: a [`Samples`] destination that writes each
/// value to `W`.
///
/// [`write_cube`] writes a complete file in one call. Use `CubeFile` with
/// [`sample`] to control the steps: [`new`](Self::new) writes the header,
/// `sample` writes the values, and [`finish`](Self::finish) completes the
/// file.
#[derive(Debug)]
pub struct CubeFile<W> {
    writer: W,
    lattice: Lattice,
    /// The number of values that the file has.
    written: usize,
}

impl<W: Write> CubeFile<W> {
    /// Writes the header of a cube file to `writer`: the title, the
    /// lattice and the nuclei of `system`. The file gives lengths in bohr.
    ///
    /// `title` is the first line of the file. A line break in `title`
    /// becomes a space.
    ///
    /// # Errors
    ///
    /// Returns the error of `writer`.
    pub fn new(
        mut writer: W,
        title: &str,
        system: &System,
        lattice: Lattice,
    ) -> io::Result<CubeFile<W>> {
        let title = title.replace(['\n', '\r'], " ");
        writeln!(writer, "{title}")?;
        writeln!(
            writer,
            "Values in atomic units. The x index changes slowest and the z index fastest."
        )?;
        let origin: [f64; 3] = lattice.origin().into();
        let [x, y, z] = origin.map(|x| x / BOHR_IN_ANGSTROM);
        writeln!(
            writer,
            "{:5}{x:12.6}{y:12.6}{z:12.6}",
            system.nuclei().len()
        )?;
        let step = lattice.spacing() / BOHR_IN_ANGSTROM;
        for (axis, count) in lattice.counts().into_iter().enumerate() {
            let [x, y, z] = [0, 1, 2].map(|k| if k == axis { step } else { 0.0 });
            writeln!(writer, "{count:5}{x:12.6}{y:12.6}{z:12.6}")?;
        }
        for (element, nucleus) in system.elements().iter().zip(system.nuclei()) {
            let [x, y, z] = nucleus.at_bohr;
            writeln!(
                writer,
                "{:5}{:12.6}{x:12.6}{y:12.6}{z:12.6}",
                element.atomic_number(),
                nucleus.charge
            )?;
        }
        Ok(CubeFile {
            writer,
            lattice,
            written: 0,
        })
    }

    /// Completes the file and returns the writer.
    ///
    /// # Errors
    ///
    /// Returns the error of the writer. Returns an error of kind
    /// [`InvalidInput`](io::ErrorKind::InvalidInput) if the file does not
    /// have one value for each point of the lattice.
    pub fn finish(mut self) -> io::Result<W> {
        if self.written != self.lattice.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "the cube file has {} values for {} points",
                    self.written,
                    self.lattice.len()
                ),
            ));
        }
        self.writer.flush()?;
        Ok(self.writer)
    }
}

impl<W: Write> Samples for CubeFile<W> {
    type Error = io::Error;

    fn lattice(&self) -> &Lattice {
        &self.lattice
    }

    fn put(&mut self, value: f64) -> io::Result<()> {
        write!(self.writer, " {value:12.5e}")?;
        self.written += 1;
        // A line has six values. The last line of each row along z can
        // have fewer.
        let in_row = self.written % self.lattice.counts()[2];
        if in_row.is_multiple_of(COLUMNS) {
            writeln!(self.writer)?;
        }
        Ok(())
    }
}

/// Writes a cube file to `writer` with the value of `field` at each point
/// of `lattice`.
///
/// `field` takes a point in ångströms. Its values are written unchanged:
/// for the electron density and the orbitals, use the atomic units that
/// [`HartreeFock`](crate::HartreeFock) returns. `title` is the first line
/// of the file.
///
/// ```
/// use mm_qm::{HfOptions, System, calculate, write_cube};
/// use mm_space::{Conformer, Lattice, Point3, Positions, add_hydrogens};
///
/// let water = mm_parse::smiles::molecule("O").unwrap();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
/// let system = System::new(water.all_atom()).unwrap();
/// let found = calculate(system, &HfOptions::default()).unwrap().hartree_fock;
///
/// let lattice = Lattice::around(water.positions().as_slice().iter().copied(), 3.0, 0.5).unwrap();
/// let mut file = Vec::new();
/// write_cube(&mut file, "water", found.system(), lattice, |point| {
///     found.density_at(point)
/// })
/// .unwrap();
/// assert!(file.starts_with(b"water\n"));
/// ```
///
/// # Errors
///
/// Returns the error of `writer`.
pub fn write_cube<W: Write>(
    writer: W,
    title: &str,
    system: &System,
    lattice: Lattice,
    field: impl FnMut(Point3) -> f64,
) -> io::Result<()> {
    let mut file = CubeFile::new(writer, title, system, lattice)?;
    sample(field, &mut file)?;
    file.finish().map(drop)
}
