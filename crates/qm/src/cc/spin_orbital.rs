//! The CCSD equations over spin orbitals.
//!
//! A spin orbital is one orbital with one spin. The equations over spin
//! orbitals are the same for the restricted and the unrestricted method.
//! They are those of Stanton, Gauss, Watts and Bartlett (J. Chem. Phys.
//! 94, 4334, 1991), for canonical Hartree–Fock orbitals: the Fock matrix
//! is diagonal, so the terms with its other elements are absent.
//!
//! The tensors include the elements that are zero because two spins
//! differ. The memory is therefore 16 times that of tensors over the
//! orbitals of one spin.
//!
//! In the names of the tensors and in the contractions, `o` is an occupied
//! spin orbital and `v` is an empty one. The letters `i`, `j`, `m` and `n`
//! are occupied spin orbitals, and `a`, `b`, `e` and `f` are empty ones.

use crate::cc::spin_orbital_triples;
use crate::cc::{Amplitudes, Denominators, Equations};
use crate::integrals::{OrbitalIntegrals, Repulsion};
use crate::mp2::Correlated;
use crate::scf::Spin;
use crate::tensor::{Tensor, contract};

/// The occupied or the empty spin orbitals.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Occupied,
    Empty,
}

/// The correlated spin orbitals of a Hartree–Fock result. In each kind,
/// the alpha orbitals are before the beta orbitals.
pub(crate) struct SpinOrbitals<'a> {
    pub(crate) alpha: Correlated<'a>,
    pub(crate) beta: Correlated<'a>,
}

impl SpinOrbitals<'_> {
    fn of(&self, spin: Spin) -> &Correlated<'_> {
        match spin {
            Spin::Alpha => &self.alpha,
            Spin::Beta => &self.beta,
        }
    }

    /// Returns the coefficients of the orbitals of `kind` with `spin`.
    fn set(&self, spin: Spin, kind: Kind) -> &[Vec<f64>] {
        match kind {
            Kind::Occupied => &self.of(spin).occupied,
            Kind::Empty => &self.of(spin).empty,
        }
    }

    /// Returns the index of the first spin orbital of `kind` with `spin`.
    fn offset(&self, spin: Spin, kind: Kind) -> usize {
        match spin {
            Spin::Alpha => 0,
            Spin::Beta => self.set(Spin::Alpha, kind).len(),
        }
    }

    /// Returns the number of spin orbitals of `kind`.
    fn count(&self, kind: Kind) -> usize {
        self.set(Spin::Alpha, kind).len() + self.set(Spin::Beta, kind).len()
    }

    /// Returns the energies of the occupied spin orbitals.
    pub(crate) fn occupied_energies(&self) -> Vec<f64> {
        [self.alpha.occupied_energies, self.beta.occupied_energies].concat()
    }

    /// Returns the energies of the empty spin orbitals.
    pub(crate) fn empty_energies(&self) -> Vec<f64> {
        [self.alpha.empty_energies, self.beta.empty_energies].concat()
    }

    /// Returns the integrals `⟨pq|rs⟩` over spin orbitals of `kinds`: the
    /// repulsion between an electron in the product of `p` and `r` and an
    /// electron in the product of `q` and `s`. The integral is zero unless
    /// `p` and `r` have the same spin and `q` and `s` have the same spin.
    fn direct(&self, repulsion: &impl Repulsion, kinds: [Kind; 4]) -> Tensor {
        let [p, q, r, s] = kinds;
        let sizes = kinds.map(|kind| self.count(kind));
        let mut tensor = Tensor::zeros(&sizes);
        let over = |first: Spin, second: Spin| {
            repulsion.in_orbitals([
                self.set(first, p),
                self.set(first, r),
                self.set(second, q),
                self.set(second, s),
            ])
        };
        let spins = [Spin::Alpha, Spin::Beta];
        for (first, second) in spins.iter().flat_map(|&a| spins.map(|b| (a, b))) {
            self.fill(&mut tensor, &over(first, second), kinds, (first, second));
        }
        tensor
    }

    /// Writes the integrals `(pr|qs)` of `integrals`, where `p` and `r`
    /// have the spin `first` and `q` and `s` have the spin `second`, to the
    /// elements `⟨pq|rs⟩` of `tensor`.
    fn fill(
        &self,
        tensor: &mut Tensor,
        integrals: &OrbitalIntegrals,
        kinds: [Kind; 4],
        (first, second): (Spin, Spin),
    ) {
        let [_, columns, thirds, fourths] = kinds.map(|kind| self.count(kind));
        let [p, q, r, s] = kinds;
        let [np, nr, nq, ns] = integrals.sizes();
        let (p0, r0) = (self.offset(first, p), self.offset(first, r));
        let (q0, s0) = (self.offset(second, q), self.offset(second, s));
        let values = tensor.values_mut();
        for p in 0..np {
            for q in 0..nq {
                for r in 0..nr {
                    let row = (((p0 + p) * columns + q0 + q) * thirds + r0 + r) * fourths + s0;
                    for s in 0..ns {
                        values[row + s] = integrals.get(p, r, q, s);
                    }
                }
            }
        }
    }
}

/// The antisymmetrised integrals `⟨pq||rs⟩ = ⟨pq|rs⟩ − ⟨pq|sr⟩` over the
/// correlated spin orbitals. The name of each tensor gives the kind of
/// each index.
pub(crate) struct Antisymmetrised {
    pub(crate) oooo: Tensor,
    pub(crate) ooov: Tensor,
    pub(crate) oovv: Tensor,
    pub(crate) ovov: Tensor,
    pub(crate) ovvv: Tensor,
    pub(crate) vvvv: Tensor,
}

impl Antisymmetrised {
    /// Calculates the integrals over `orbitals` from the two-electron
    /// integrals `repulsion` over the basis functions.
    pub(crate) fn new(orbitals: &SpinOrbitals, repulsion: &impl Repulsion) -> Antisymmetrised {
        use Kind::{Empty as V, Occupied as O};
        let direct = |kinds| orbitals.direct(repulsion, kinds);
        let last_two = [0, 1, 3, 2];
        let oovv = direct([O, O, V, V]);
        // ⟨ma|ei⟩ is ⟨mi|ea⟩, because the orbitals are real.
        let ovov = direct([O, V, O, V]).plus(-1.0, &oovv.permuted(&[0, 3, 1, 2]));
        Antisymmetrised {
            oooo: direct([O, O, O, O]).minus_permuted(&last_two),
            // ⟨mn|ei⟩ is ⟨nm|ie⟩.
            ooov: direct([O, O, O, V]).minus_permuted(&[1, 0, 2, 3]),
            oovv: oovv.minus_permuted(&last_two),
            ovov,
            ovvv: direct([O, V, V, V]).minus_permuted(&last_two),
            vvvv: direct([V, V, V, V]).minus_permuted(&last_two),
        }
    }
}

/// Returns the doubles amplitudes plus `factor` times the antisymmetrised
/// product of two singles amplitudes, `t(ia) t(jb) − t(ib) t(ja)`.
fn with_products(amplitudes: &Amplitudes, factor: f64) -> Tensor {
    let singles = &amplitudes.singles;
    let products = contract("ia,jb->ijab", singles, singles)
        .minus_permuted(&[1, 0, 2, 3])
        .minus_permuted(&[0, 1, 3, 2]);
    amplitudes.doubles.clone().plus(0.5 * factor, &products)
}

/// The CCSD equations over the correlated spin orbitals of one result.
pub(crate) struct SpinOrbitalEquations {
    integrals: Antisymmetrised,
    denominators: Denominators,
    /// The energies of the occupied spin orbitals.
    occupied: Vec<f64>,
    /// The energies of the empty spin orbitals.
    empty: Vec<f64>,
}

impl SpinOrbitalEquations {
    /// Calculates the integrals over `orbitals` from the two-electron
    /// integrals `repulsion` over the basis functions.
    pub(crate) fn new(orbitals: &SpinOrbitals, repulsion: &impl Repulsion) -> Self {
        let (occupied, empty) = (orbitals.occupied_energies(), orbitals.empty_energies());
        SpinOrbitalEquations {
            integrals: Antisymmetrised::new(orbitals, repulsion),
            denominators: Denominators::new(&occupied, &empty),
            occupied,
            empty,
        }
    }
}

impl Equations for SpinOrbitalEquations {
    fn denominators(&self) -> &Denominators {
        &self.denominators
    }

    /// The doubles amplitudes are `⟨ij||ab⟩ / (εi + εj − εa − εb)`.
    fn first_order(&self) -> Amplitudes {
        Amplitudes {
            singles: Tensor::zeros(self.denominators.singles.shape()),
            doubles: self
                .integrals
                .oovv
                .clone()
                .divided_by(&self.denominators.doubles),
        }
    }

    fn energy(&self, amplitudes: &Amplitudes) -> f64 {
        0.25 * self.integrals.oovv.dot(&with_products(amplitudes, 1.0))
    }

    fn triples(&self, amplitudes: &Amplitudes) -> f64 {
        spin_orbital_triples::correction(amplitudes, &self.integrals, &self.occupied, &self.empty)
    }

    fn next(&self, amplitudes: &Amplitudes) -> Amplitudes {
        let denominators = &self.denominators;
        let Antisymmetrised {
            oooo,
            ooov,
            oovv,
            ovov,
            ovvv,
            vvvv,
        } = &self.integrals;
        let (t1, t2) = (&amplitudes.singles, &amplitudes.doubles);
        let tau_half = with_products(amplitudes, 0.5);
        let tau = with_products(amplitudes, 1.0);

        // The one-particle intermediates, without the orbital energies.
        let f_vv = contract("mf,mafe->ae", t1, ovvv)
            .plus(-0.5, &contract("mnaf,mnef->ae", &tau_half, oovv));
        let f_oo = contract("ne,mnie->mi", t1, ooov)
            .plus(0.5, &contract("inef,mnef->mi", &tau_half, oovv));
        let f_ov = contract("nf,mnef->me", t1, oovv);

        // The two-particle intermediates.
        let w_oooo = oooo
            .clone()
            .plus(
                1.0,
                &contract("je,mnie->mnij", t1, ooov).minus_permuted(&[0, 1, 3, 2]),
            )
            .plus(0.25, &contract("ijef,mnef->mnij", &tau, oovv));
        let w_vvvv = vvvv
            .clone()
            .plus(
                -1.0,
                &contract("mb,mafe->bafe", t1, ovvv).minus_permuted(&[1, 0, 2, 3]),
            )
            .plus(0.25, &contract("mnab,mnef->abef", &tau, oovv));
        let w_ovvo = contract("jf,mbef->mbej", t1, ovvv)
            .plus(1.0, &contract("nb,mnje->mbej", t1, ooov))
            .plus(
                -1.0,
                &contract("nb,mnej->mbej", t1, &contract("jf,mnef->mnej", t1, oovv)),
            )
            .plus(-0.5, &contract("jnfb,mnef->mbej", t2, oovv))
            .plus(-1.0, &ovov.permuted(&[0, 1, 3, 2]));

        let singles = contract("ie,ae->ia", t1, &f_vv)
            .plus(-1.0, &contract("ma,mi->ia", t1, &f_oo))
            .plus(1.0, &contract("imae,me->ia", t2, &f_ov))
            .plus(-1.0, &contract("nf,naif->ia", t1, ovov))
            .plus(-0.5, &contract("imef,maef->ia", t2, ovvv))
            .plus(-0.5, &contract("mnae,mnie->ia", t2, ooov));

        let f_vv = f_vv.plus(-0.5, &contract("mb,me->be", t1, &f_ov));
        let f_oo = f_oo.plus(0.5, &contract("je,me->mj", t1, &f_ov));
        let ring = contract("imae,mbej->ijab", t2, &w_ovvo).plus(
            1.0,
            &contract("ma,imbj->ijab", t1, &contract("ie,mbje->imbj", t1, ovov)),
        );
        let doubles = oovv
            .clone()
            .plus(
                1.0,
                &contract("ijae,be->ijab", t2, &f_vv).minus_permuted(&[0, 1, 3, 2]),
            )
            .plus(
                -1.0,
                &contract("imab,mj->ijab", t2, &f_oo).minus_permuted(&[1, 0, 2, 3]),
            )
            .plus(0.5, &contract("mnab,mnij->ijab", &tau, &w_oooo))
            .plus(0.5, &contract("ijef,abef->ijab", &tau, &w_vvvv))
            .plus(
                1.0,
                &ring
                    .minus_permuted(&[1, 0, 2, 3])
                    .minus_permuted(&[0, 1, 3, 2]),
            )
            .plus(
                1.0,
                &contract("ie,jeba->ijab", t1, ovvv).minus_permuted(&[1, 0, 2, 3]),
            )
            .plus(
                -1.0,
                &contract("ma,ijmb->ijab", t1, ooov).minus_permuted(&[0, 1, 3, 2]),
            );

        Amplitudes {
            singles: singles.divided_by(&denominators.singles),
            doubles: doubles.divided_by(&denominators.doubles),
        }
    }
}
