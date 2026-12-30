//! The perturbative triples correction, the (T) of CCSD(T), of a
//! restricted result.
//!
//! The formulas are those of the spin-orbital form with the sums over the
//! spins done (Rendell, Lee and Komornicki, Chem. Phys. Lett. 178, 462,
//! 1991). The time increases as the seventh power of the size of the
//! molecule.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use faer::linalg::matmul::matmul;
use faer::{Accum, MatMut, MatRef, Par};

use crate::cc::Amplitudes;
use crate::cc::closed_shell::ClosedShellIntegrals;
use crate::tensor::threads;

/// The six orders of three items.
const ORDERS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

/// The tensors that the correction reads, and the orbital energies.
struct Terms<'a> {
    /// The singles amplitudes `t(ia)`.
    singles: &'a [f64],
    /// The doubles amplitudes `t(ij,ab)`.
    doubles: &'a [f64],
    /// The doubles amplitudes `t(ji,ab)`, with the indices `ijab`.
    exchanged: &'a [f64],
    /// `(ia|bc)`.
    ovvv: &'a [f64],
    /// `(ia|jk)`, with the indices `ijak`.
    ooov: &'a [f64],
    /// `(ia|jb)`, with the indices `ijab`.
    oovv: &'a [f64],
    occupied: &'a [f64],
    empty: &'a [f64],
}

/// The memory for the triples amplitudes of three occupied orbitals. Each
/// vector has one value for each three empty orbitals `a`, `b` and `c`,
/// with `c` the fastest index.
struct Work {
    /// The term of one order of the occupied orbitals.
    term: Vec<f64>,
    /// The sum of the terms of the six orders.
    connected: Vec<f64>,
}

impl Terms<'_> {
    /// Writes the term of the occupied orbitals `i`, `j` and `k` in this
    /// order to `term`: for the empty orbitals `a`, `b` and `c`, the sum
    /// over the empty `d` of `(ia|bd) t(kj,cd)`, minus the sum over the
    /// occupied `l` of `(ia|jl) t(lk,bc)`.
    fn write_term(&self, term: &mut [f64], [i, j, k]: [usize; 3]) {
        let (o, v) = (self.occupied.len(), self.empty.len());
        matmul(
            MatMut::from_row_major_slice_mut(term, v * v, v),
            Accum::Replace,
            MatRef::from_row_major_slice(&self.ovvv[i * v * v * v..][..v * v * v], v * v, v),
            MatRef::from_row_major_slice(&self.doubles[(k * o + j) * v * v..][..v * v], v, v)
                .transpose(),
            1.0,
            Par::Seq,
        );
        matmul(
            MatMut::from_row_major_slice_mut(term, v, v * v),
            Accum::Add,
            MatRef::from_row_major_slice(&self.ooov[(i * o + j) * v * o..][..v * o], v, o),
            MatRef::from_row_major_slice(&self.exchanged[k * o * v * v..][..o * v * v], o, v * v),
            -1.0,
            Par::Seq,
        );
    }

    /// Returns the energy of the triples amplitudes of the occupied
    /// orbitals `i`, `j` and `k`, in this order only.
    fn energy(&self, occupied: [usize; 3], work: &mut Work) -> f64 {
        let (o, v) = (self.occupied.len(), self.empty.len());
        let [i, j, k] = occupied;
        // The connected part is the sum of the term over the six orders of
        // the three pairs of an occupied and an empty orbital.
        work.connected.fill(0.0);
        for order in ORDERS {
            self.write_term(&mut work.term, order.map(|position| occupied[position]));
            // The distance in `term` between two values that differ by one
            // in `a`, in `b` and in `c`. `term` has the empty orbitals in
            // the order of the occupied orbitals.
            let mut strides = [0; 3];
            for (position, &pair) in order.iter().enumerate() {
                strides[pair] = v.pow(2 - position as u32);
            }
            let term = &work.term;
            for (a, rows) in work.connected.chunks_exact_mut(v * v).enumerate() {
                for (b, row) in rows.chunks_exact_mut(v).enumerate() {
                    let start = a * strides[0] + b * strides[1];
                    row.iter_mut()
                        .enumerate()
                        .for_each(|(c, value)| *value += term[start + c * strides[2]]);
                }
            }
        }
        let connected = &work.connected;
        let at = |a: usize, b: usize, c: usize| connected[(a * v + b) * v + c];
        let single = |i: usize, a: usize| self.singles[i * v + a];
        let integral =
            |i: usize, j: usize, a: usize, b: usize| self.oovv[((i * o + j) * v + a) * v + b];
        let energies = self.occupied[i] + self.occupied[j] + self.occupied[k];
        (0..v)
            .flat_map(|a| (0..v).flat_map(move |b| (0..v).map(move |c| (a, b, c))))
            .map(|(a, b, c)| {
                let weighted = 4.0 * at(a, b, c) + at(c, a, b) + at(b, c, a)
                    - 2.0 * (at(c, b, a) + at(a, c, b) + at(b, a, c));
                let disconnected = single(i, a) * integral(j, k, b, c)
                    + single(j, b) * integral(i, k, a, c)
                    + single(k, c) * integral(i, j, a, b);
                let denominator = energies - self.empty[a] - self.empty[b] - self.empty[c];
                weighted * (at(a, b, c) + disconnected) / denominator
            })
            .sum()
    }
}

/// Returns the energy of the perturbative triples correction for the
/// converged `amplitudes`, in hartree. `occupied` and `empty` are the
/// energies of the occupied and of the empty orbitals.
pub(crate) fn correction(
    amplitudes: &Amplitudes,
    integrals: &ClosedShellIntegrals,
    occupied: &[f64],
    empty: &[f64],
) -> f64 {
    let exchanged = amplitudes.doubles.permuted(&[1, 0, 2, 3]);
    let ooov = integrals.ovoo.permuted(&[0, 2, 1, 3]);
    let oovv = integrals.ovov.permuted(&[0, 2, 1, 3]);
    let terms = Terms {
        singles: amplitudes.singles.values(),
        doubles: amplitudes.doubles.values(),
        exchanged: exchanged.values(),
        ovvv: integrals.ovvv.values(),
        ooov: ooov.values(),
        oovv: oovv.values(),
        occupied,
        empty,
    };
    let (o, v) = (occupied.len(), empty.len());
    // The energy of three occupied orbitals does not depend on their
    // order. Calculate one order, and count it once for each different
    // order.
    let triples: Vec<([usize; 3], f64)> = (0..o)
        .flat_map(|i| (i..o).flat_map(move |j| (j..o).map(move |k| [i, j, k])))
        .map(|[i, j, k]| {
            let orders = match (i == j, j == k) {
                (true, true) => 1.0,
                (false, false) => 6.0,
                _ => 3.0,
            };
            ([i, j, k], orders)
        })
        .collect();
    let work = || Work {
        term: vec![0.0; v * v * v],
        connected: vec![0.0; v * v * v],
    };
    let threads = threads().min(triples.len());
    let energies = if threads <= 1 {
        // Some targets, such as WebAssembly, cannot start a thread.
        let mut work = work();
        triples
            .iter()
            .map(|&(triple, orders)| orders * terms.energy(triple, &mut work))
            .collect()
    } else {
        // Each thread takes the next triple that no thread has taken.
        let next = AtomicUsize::new(0);
        let mut energies = vec![0.0; triples.len()];
        thread::scope(|scope| {
            let handles: Vec<_> = (0..threads)
                .map(|_| {
                    scope.spawn(|| {
                        let mut work = work();
                        std::iter::from_fn(|| {
                            let index = next.fetch_add(1, Ordering::Relaxed);
                            let &(triple, orders) = triples.get(index)?;
                            Some((index, orders * terms.energy(triple, &mut work)))
                        })
                        .collect::<Vec<_>>()
                    })
                })
                .collect();
            for handle in handles {
                let found = handle.join().expect("a triples thread does not panic");
                for (index, energy) in found {
                    energies[index] = energy;
                }
            }
        });
        energies
    };
    // The sum is in the order of the triples, so that the result does not
    // depend on the thread that calculates each triple.
    energies.iter().sum::<f64>() / 3.0
}
