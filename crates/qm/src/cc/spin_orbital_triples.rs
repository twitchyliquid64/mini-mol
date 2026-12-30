//! The perturbative triples correction, the (T) of CCSD(T), over spin
//! orbitals.
//!
//! CCSD has no amplitudes for the excitation of three electrons. The
//! correction estimates their energy by perturbation theory from the
//! converged singles and doubles amplitudes (Raghavachari, Trucks, Pople
//! and Head-Gordon, Chem. Phys. Lett. 157, 479, 1989). It needs no
//! iteration. Its time increases as the seventh power of the size of the
//! molecule.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use faer::linalg::matmul::matmul;
use faer::{Accum, MatMut, MatRef, Par};

use crate::cc::Amplitudes;
use crate::cc::spin_orbital::Antisymmetrised;
use crate::tensor::threads;

/// The tensors that the correction reads, and the orbital energies.
struct Terms<'a> {
    singles: &'a [f64],
    doubles: &'a [f64],
    ooov: &'a [f64],
    oovv: &'a [f64],
    ovvv: &'a [f64],
    occupied: &'a [f64],
    empty: &'a [f64],
}

/// The two parts of the triples amplitudes of three occupied spin
/// orbitals, before the antisymmetrisation over the empty spin orbitals
/// and the division by the energy denominator. Each has one value for
/// each three empty spin orbitals `a`, `b` and `c`, with `c` the fastest
/// index.
struct Work {
    /// The part from the doubles amplitudes.
    connected: Vec<f64>,
    /// The part from the singles amplitudes.
    disconnected: Vec<f64>,
}

impl Terms<'_> {
    /// Adds `sign` times the connected term with `i` as the separate
    /// occupied spin orbital to `connected`: the sum over the empty `e` of
    /// `t(jk,ae) ⟨bc||ei⟩`, minus the sum over the occupied `m` of
    /// `t(im,bc) ⟨ma||jk⟩`.
    fn add_connected(&self, connected: &mut [f64], sign: f64, i: usize, [j, k]: [usize; 2]) {
        let (o, v) = (self.occupied.len(), self.empty.len());
        let pair = j * o + k;
        let mut target = MatMut::from_row_major_slice_mut(connected, v, v * v);
        // ⟨bc||ei⟩ is −⟨ie||bc⟩.
        matmul(
            target.as_mut(),
            Accum::Add,
            MatRef::from_row_major_slice(&self.doubles[pair * v * v..][..v * v], v, v),
            MatRef::from_row_major_slice(&self.ovvv[i * v * v * v..][..v * v * v], v, v * v),
            -sign,
            Par::Seq,
        );
        // ⟨ma||jk⟩ is ⟨jk||ma⟩.
        matmul(
            target,
            Accum::Add,
            MatRef::from_row_major_slice(&self.ooov[pair * o * v..][..o * v], o, v).transpose(),
            MatRef::from_row_major_slice(&self.doubles[i * o * v * v..][..o * v * v], o, v * v),
            -sign,
            Par::Seq,
        );
    }

    /// Adds `sign` times the disconnected term with `i` as the separate
    /// occupied spin orbital to `disconnected`: `t(ia) ⟨jk||bc⟩`.
    fn add_disconnected(&self, disconnected: &mut [f64], sign: f64, i: usize, [j, k]: [usize; 2]) {
        let (o, v) = (self.occupied.len(), self.empty.len());
        let singles = &self.singles[i * v..][..v];
        let pair = &self.oovv[(j * o + k) * v * v..][..v * v];
        for (row, single) in disconnected.chunks_exact_mut(v * v).zip(singles) {
            row.iter_mut()
                .zip(pair)
                .for_each(|(value, integral)| *value += sign * single * integral);
        }
    }

    /// Returns the energy of the triples amplitudes of the occupied spin
    /// orbitals `i < j < k`.
    fn energy(&self, [i, j, k]: [usize; 3], work: &mut Work) -> f64 {
        let v = self.empty.len();
        work.connected.fill(0.0);
        work.disconnected.fill(0.0);
        // Each term is antisymmetric in its two last occupied spin
        // orbitals. These three orders make the sum antisymmetric in all
        // three.
        for (sign, first, rest) in [(1.0, i, [j, k]), (-1.0, j, [i, k]), (-1.0, k, [j, i])] {
            self.add_connected(&mut work.connected, sign, first, rest);
            self.add_disconnected(&mut work.disconnected, sign, first, rest);
        }
        let occupied = self.occupied[i] + self.occupied[j] + self.occupied[k];
        // Each term is antisymmetric in `b` and `c`. These three orders
        // make the sum antisymmetric in `a`, `b` and `c`.
        let antisymmetric = |values: &[f64], a: usize, b: usize, c: usize| {
            values[(a * v + b) * v + c] - values[(b * v + a) * v + c] - values[(c * v + b) * v + a]
        };
        (0..v)
            .flat_map(|a| (a + 1..v).flat_map(move |b| (b + 1..v).map(move |c| (a, b, c))))
            .map(|(a, b, c)| {
                let connected = antisymmetric(&work.connected, a, b, c);
                let disconnected = antisymmetric(&work.disconnected, a, b, c);
                let denominator = occupied - self.empty[a] - self.empty[b] - self.empty[c];
                (connected + disconnected) * connected / denominator
            })
            .sum()
    }
}

/// Returns the energy of the perturbative triples correction for the
/// converged `amplitudes`, in hartree. `occupied` and `empty` are the
/// energies of the occupied and of the empty spin orbitals.
pub(crate) fn correction(
    amplitudes: &Amplitudes,
    integrals: &Antisymmetrised,
    occupied: &[f64],
    empty: &[f64],
) -> f64 {
    let terms = Terms {
        singles: amplitudes.singles.values(),
        doubles: amplitudes.doubles.values(),
        ooov: integrals.ooov.values(),
        oovv: integrals.oovv.values(),
        ovvv: integrals.ovvv.values(),
        occupied,
        empty,
    };
    let (o, v) = (occupied.len(), empty.len());
    let triples: Vec<[usize; 3]> = (0..o)
        .flat_map(|i| (i + 1..o).flat_map(move |j| (j + 1..o).map(move |k| [i, j, k])))
        .collect();
    let work = || Work {
        connected: vec![0.0; v * v * v],
        disconnected: vec![0.0; v * v * v],
    };
    let threads = threads().min(triples.len());
    if threads <= 1 {
        // Some targets, such as WebAssembly, cannot start a thread.
        let mut work = work();
        return triples
            .iter()
            .map(|&triple| terms.energy(triple, &mut work))
            .sum();
    }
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
                        let triple = *triples.get(index)?;
                        Some((index, terms.energy(triple, &mut work)))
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
    // The sum is in the order of the triples, so that the result does not
    // depend on the thread that calculates each triple.
    energies.iter().sum()
}
