//! The CCSD equations of a restricted result.
//!
//! The two spins have the same orbitals, and each occupied orbital holds
//! two electrons. The amplitudes are over orbitals, not spin orbitals: the
//! doubles amplitude `t(ij,ab)` is that of an alpha electron from `i` to
//! `a` and a beta electron from `j` to `b`. The other amplitudes follow
//! from it. The tensors are therefore 16 times smaller than those of the
//! spin-orbital form.
//!
//! The equations are those of Hirata, Podeszwa, Tobita and Bartlett
//! (J. Chem. Phys. 120, 2581, 2004), for canonical Hartree–Fock orbitals:
//! the Fock matrix is diagonal, so the terms with its other elements are
//! absent.
//!
//! In the names of the tensors and in the contractions, `o` is an occupied
//! orbital and `v` is an empty one. The letters `i`, `j`, `k` and `l` are
//! occupied orbitals, and `a`, `b`, `c` and `d` are empty ones. The
//! integral `(pq|rs)` is the repulsion between an electron in the product
//! of `p` and `q` and an electron in the product of `r` and `s`.

use crate::cc::closed_shell_triples;
use crate::cc::{Amplitudes, Denominators, Equations};
use crate::integrals::Repulsion;
use crate::mp2::Correlated;
use crate::tensor::{Tensor, contract};

/// The exchange of the two occupied and of the two empty indices of a
/// tensor with the indices `ijab`.
const BOTH_PAIRS: [usize; 4] = [1, 0, 3, 2];

/// The two-electron integrals over the correlated orbitals. The name of
/// each tensor gives the kind of each index.
pub(crate) struct ClosedShellIntegrals {
    /// `(ki|lj)`, with the indices `klij`.
    oooo: Tensor,
    /// `(ia|jk)`.
    pub(crate) ovoo: Tensor,
    /// `(ia|jb)`.
    pub(crate) ovov: Tensor,
    /// `(ij|ab)`.
    oovv: Tensor,
    /// `(ia|bc)`.
    pub(crate) ovvv: Tensor,
    /// `(kd|ac)`, with the indices `kacd`.
    ovvv_exchange: Tensor,
    /// `2 (kd|ac) − (kc|ad)`, with the indices `ackd`.
    vvov_weighted: Tensor,
    /// `(ac|bd)`, with the indices `abcd`.
    vvvv: Tensor,
    /// `2 (ia|jb) − (ib|ja)`, with the indices `iajb`.
    weighted: Tensor,
}

/// The CCSD equations over the correlated orbitals of a restricted result.
pub(crate) struct ClosedShellEquations<'a> {
    integrals: ClosedShellIntegrals,
    denominators: Denominators,
    /// The energies of the occupied orbitals.
    occupied: &'a [f64],
    /// The energies of the empty orbitals.
    empty: &'a [f64],
}

impl<'a> ClosedShellEquations<'a> {
    /// Calculates the integrals over `orbitals` from the two-electron
    /// integrals `repulsion` over the basis functions.
    pub(crate) fn new(orbitals: &Correlated<'a>, repulsion: &impl Repulsion) -> Self {
        let (o, v) = (orbitals.occupied.as_slice(), orbitals.empty.as_slice());
        let over = |sets: [&[Vec<f64>]; 4]| {
            let integrals = repulsion.in_orbitals(sets);
            Tensor::new(&integrals.sizes(), integrals.into_values())
        };
        let middle = [0, 2, 1, 3];
        let ovov = over([o, v, o, v]);
        let weighted = ovov
            .clone()
            .scaled(2.0)
            .plus(-1.0, &ovov.permuted(&[0, 3, 2, 1]));
        // The iteration uses the integrals `(ia|bc)` with three orders of
        // their indices. A stored copy in each order takes less time than a
        // new order in each iteration.
        let ovvv = over([o, v, v, v]);
        let vvov_weighted = ovvv
            .clone()
            .scaled(2.0)
            .plus(-1.0, &ovvv.permuted(&[0, 3, 2, 1]))
            .permuted(&[2, 3, 0, 1]);
        ClosedShellEquations {
            integrals: ClosedShellIntegrals {
                oooo: over([o, o, o, o]).permuted(&middle),
                ovoo: over([o, v, o, o]),
                ovov,
                oovv: over([o, o, v, v]),
                ovvv_exchange: ovvv.permuted(&[0, 2, 3, 1]),
                vvov_weighted,
                ovvv,
                vvvv: over([v, v, v, v]).permuted(&middle),
                weighted,
            },
            denominators: Denominators::new(orbitals.occupied_energies, orbitals.empty_energies),
            occupied: orbitals.occupied_energies,
            empty: orbitals.empty_energies,
        }
    }
}

/// Returns the doubles amplitudes plus the product of two singles
/// amplitudes, `t(ia) t(jb)`.
fn with_products(amplitudes: &Amplitudes) -> Tensor {
    let singles = &amplitudes.singles;
    amplitudes
        .doubles
        .clone()
        .plus(1.0, &contract("ia,jb->ijab", singles, singles))
}

impl Equations for ClosedShellEquations<'_> {
    fn denominators(&self) -> &Denominators {
        &self.denominators
    }

    /// The doubles amplitudes are `(ia|jb) / (εi + εj − εa − εb)`.
    fn first_order(&self) -> Amplitudes {
        Amplitudes {
            singles: Tensor::zeros(self.denominators.singles.shape()),
            doubles: self
                .integrals
                .ovov
                .permuted(&[0, 2, 1, 3])
                .divided_by(&self.denominators.doubles),
        }
    }

    fn energy(&self, amplitudes: &Amplitudes) -> f64 {
        with_products(amplitudes).dot(&self.integrals.weighted.permuted(&[0, 2, 1, 3]))
    }

    fn triples(&self, amplitudes: &Amplitudes) -> f64 {
        closed_shell_triples::correction(amplitudes, &self.integrals, self.occupied, self.empty)
    }

    fn next(&self, amplitudes: &Amplitudes) -> Amplitudes {
        let ClosedShellIntegrals {
            oooo,
            ovoo,
            ovov,
            oovv,
            ovvv,
            ovvv_exchange,
            vvov_weighted,
            vvvv,
            weighted,
        } = &self.integrals;
        let (t1, t2) = (&amplitudes.singles, &amplitudes.doubles);
        let tau = with_products(amplitudes);

        // The one-particle intermediates, without the orbital energies.
        let f_oo = contract("kcld,ilcd->ki", weighted, &tau);
        let f_vv = contract("kcld,klad->ac", weighted, &tau).scaled(-1.0);
        let f_ov = contract("kcld,ld->kc", weighted, t1);
        let l_oo = f_oo
            .clone()
            .plus(2.0, &contract("lcki,lc->ki", ovoo, t1))
            .plus(-1.0, &contract("kcli,lc->ki", ovoo, t1));
        let l_vv = f_vv
            .clone()
            .plus(1.0, &contract("ackd,kd->ac", vvov_weighted, t1));

        // The two-particle intermediates.
        let w_oooo = oooo
            .clone()
            .plus(1.0, &contract("lcki,jc->klij", ovoo, t1))
            .plus(1.0, &contract("kclj,ic->klij", ovoo, t1))
            .plus(1.0, &contract("kcld,ijcd->klij", ovov, &tau));
        let w_voov = contract("kcad,id->akic", ovvv, t1)
            .plus(
                -1.0,
                &contract(
                    "kcli,la->akic",
                    &ovoo.clone().plus(1.0, &contract("ldkc,id->kcli", ovov, t1)),
                    t1,
                ),
            )
            .plus(1.0, &ovov.permuted(&[3, 0, 2, 1]))
            .plus(-0.5, &contract("ldkc,ilda->akic", ovov, t2))
            .plus(-0.5, &contract("lckd,ilad->akic", ovov, t2))
            .plus(1.0, &contract("ldkc,ilad->akic", ovov, t2));
        let w_vovo = contract("kacd,id->akci", ovvv_exchange, t1)
            .plus(
                -1.0,
                &contract(
                    "lcki,la->akci",
                    &ovoo.clone().plus(1.0, &contract("lckd,id->lcki", ovov, t1)),
                    t1,
                ),
            )
            .plus(1.0, &oovv.permuted(&[2, 0, 3, 1]))
            .plus(-0.5, &contract("lckd,ilda->akci", ovov, t2));

        let singles = contract("ac,ic->ia", &f_vv, t1)
            .plus(-1.0, &contract("ki,ka->ia", &f_oo, t1))
            .plus(2.0, &contract("kc,kica->ia", &f_ov, t2))
            .plus(-1.0, &contract("kc,ikca->ia", &f_ov, t2))
            .plus(
                1.0,
                &contract("ki,ka->ia", &contract("kc,ic->ki", &f_ov, t1), t1),
            )
            .plus(2.0, &contract("kcia,kc->ia", ovov, t1))
            .plus(-1.0, &contract("kiac,kc->ia", oovv, t1))
            .plus(1.0, &contract("ackd,ikcd->ia", vvov_weighted, &tau))
            .plus(-2.0, &contract("lcki,klac->ia", ovoo, &tau))
            .plus(1.0, &contract("kcli,klac->ia", ovoo, &tau));

        // The terms of the doubles that are not symmetric in the exchange
        // of `i` with `j` and of `a` with `b`. The sum of each term and its
        // exchange is symmetric.
        let half = contract("iabc,jc->ijab", ovvv, t1)
            .plus(
                -1.0,
                &contract("kibj,ka->ijab", &contract("kibc,jc->kibj", oovv, t1), t1),
            )
            .plus(
                -1.0,
                &contract(
                    "akij,kb->ijab",
                    &contract("kcia,jc->akij", ovov, t1).plus(1.0, &ovoo.permuted(&[1, 3, 0, 2])),
                    t1,
                ),
            )
            // The terms of `(ac|bd)` with one singles amplitude in place of
            // an empty orbital. This order of the sums needs no tensor with
            // four empty indices.
            .plus(
                -1.0,
                &contract(
                    "kaij,kb->ijab",
                    &contract("kacd,ijcd->kaij", ovvv_exchange, &tau),
                    t1,
                ),
            )
            .plus(1.0, &contract("ac,ijcb->ijab", &l_vv, t2))
            .plus(-1.0, &contract("ki,kjab->ijab", &l_oo, t2))
            .plus(2.0, &contract("akic,kjcb->ijab", &w_voov, t2))
            .plus(-1.0, &contract("akci,kjcb->ijab", &w_vovo, t2))
            .plus(-1.0, &contract("akic,kjbc->ijab", &w_voov, t2))
            .plus(-1.0, &contract("bkci,kjac->ijab", &w_vovo, t2));
        let doubles = ovov
            .permuted(&[0, 2, 1, 3])
            .plus(1.0, &contract("klij,klab->ijab", &w_oooo, &tau))
            .plus(1.0, &contract("abcd,ijcd->ijab", vvvv, &tau))
            .plus(1.0, &half.plus_permuted(&BOTH_PAIRS));

        Amplitudes {
            singles: singles.divided_by(&self.denominators.singles),
            doubles: doubles.divided_by(&self.denominators.doubles),
        }
    }
}
