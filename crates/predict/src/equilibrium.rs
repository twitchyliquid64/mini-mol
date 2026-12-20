//! The limits that the equilibrium constants of the reactions set on a
//! round of a [`course`](crate::course).

use crate::predict::Predicted;

/// Returns the extent of each prediction of `predicted` in one round, in
/// moles.
///
/// `runs` has the share of each prediction that runs, and `competitions`
/// has the extent of each competition with no equilibrium. `amount_of`
/// returns the amount in moles of a molecule of the mixture from its
/// canonical SMILES, or 0 if the mixture does not have it.
///
/// A prediction with an equilibrium constant
/// ([`Prediction::log_k`](crate::Prediction::log_k)) that runs limits the
/// extent of its competition: the competition stops when the prediction
/// reaches its equilibrium ([`equilibrium_extent`]). The extent of each
/// prediction is its share of the extent of its competition. See
/// "Equilibria" in the documentation of [`course`](crate::course).
pub(crate) fn limited_extents(
    predicted: &Predicted,
    runs: &[f64],
    competitions: &[f64],
    amount_of: impl Fn(&str) -> f64,
) -> Vec<f64> {
    // The largest extent of each prediction with an equilibrium constant.
    let limits: Vec<Option<f64>> = predicted
        .predictions
        .iter()
        .map(|prediction| {
            let side = |species: &[mm_rxn::Species]| -> Vec<(f64, f64)> {
                species
                    .iter()
                    .map(|species| {
                        (
                            amount_of(&species.canonical_smiles()),
                            f64::from(species.coefficient().get()),
                        )
                    })
                    .collect()
            };
            prediction.log_k().map(|log_k| {
                equilibrium_extent(
                    log_k,
                    &side(prediction.reaction.reactants()),
                    &side(prediction.reaction.products()),
                )
            })
        })
        .collect();
    let limited: Vec<f64> = competitions
        .iter()
        .enumerate()
        .map(|(competition, &extent)| {
            predicted
                .predictions
                .iter()
                .zip(runs)
                .zip(&limits)
                .filter(|((prediction, share), _)| {
                    prediction.competition == competition && **share > 0.0
                })
                .filter_map(|((_, share), limit)| limit.map(|limit| limit / share))
                .fold(extent, f64::min)
        })
        .collect();
    predicted
        .predictions
        .iter()
        .zip(runs)
        .map(|(prediction, share)| share * limited[prediction.competition])
        .collect()
}

/// Returns the extent at which a reaction with the equilibrium constant
/// K = 10^`log_k` is at equilibrium. `reactants` and `products` have the
/// amount in moles and the coefficient of each species. The amounts count
/// as concentrations: the volume is one litre.
///
/// The reaction quotient Q(x) = Π (product + c x)^c / Π (reactant − c x)^c
/// rises with the extent x. The function finds the x with Q(x) = K by
/// bisection between 0 and the extent that uses up a reactant. It returns
/// 0 if Q(0) is K or more: the reaction does not run forward.
pub(crate) fn equilibrium_extent(
    log_k: f64,
    reactants: &[(f64, f64)],
    products: &[(f64, f64)],
) -> f64 {
    let most = reactants
        .iter()
        .map(|(amount, coefficient)| amount / coefficient)
        .reduce(f64::min)
        .unwrap_or(0.0);
    // The log₁₀ of Q(x) minus the log₁₀ of K.
    let excess = |x: f64| {
        let made: f64 = products
            .iter()
            .map(|(amount, coefficient)| coefficient * (amount + coefficient * x).log10())
            .sum();
        let left: f64 = reactants
            .iter()
            .map(|(amount, coefficient)| coefficient * (amount - coefficient * x).log10())
            .sum();
        made - left - log_k
    };
    if most <= 0.0 || excess(0.0) >= 0.0 {
        return 0.0;
    }
    // 60 halvings give the extent to the precision of an `f64`.
    let (low, _) = (0..60).fold((0.0, most), |(low, high), _| {
        let middle = f64::midpoint(low, high);
        if excess(middle) < 0.0 {
            (middle, high)
        } else {
            (low, middle)
        }
    });
    low
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_large_constant_uses_up_the_reactant() {
        // A + B ⇌ C with K = 10¹⁰ and 1 mol of each reactant.
        let extent = equilibrium_extent(10.0, &[(1.0, 1.0), (1.0, 1.0)], &[(0.0, 1.0)]);
        assert!(extent > 0.999 && extent < 1.0, "{extent}");
    }

    #[test]
    fn a_reaction_at_or_past_its_equilibrium_does_not_run() {
        // A ⇌ B with K = 1: 1 mol of B and 1 mol of A are at equilibrium.
        assert_eq!(equilibrium_extent(0.0, &[(1.0, 1.0)], &[(1.0, 1.0)]), 0.0);
        assert_eq!(equilibrium_extent(0.0, &[(1.0, 1.0)], &[(2.0, 1.0)]), 0.0);
    }

    #[test]
    fn the_extent_gives_the_constant() {
        // A ⇌ B with K = 4 from 1 mol of A: x / (1 − x) = 4, so x = 0.8.
        let extent = equilibrium_extent(4f64.log10(), &[(1.0, 1.0)], &[(0.0, 1.0)]);
        assert!((extent - 0.8).abs() < 1e-9, "{extent}");
    }
}
