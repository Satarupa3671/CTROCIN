"""Independent checks of the fitted coefficient, integer allocation, and normal batch risk.

These tests check python/allocation_experiment.py (Supplementary Section S4,
measurement allocation) by methods that do not share its code:
  1. the heap allocation against sorting all marginal gains;
  2. the cross-fitted coefficients b_i(t) against refits with unit-vector
     responses, and the integrated features against Gauss-Legendre quadrature;
  3. the conditional risk formula (pi - 1)/2 * sum_i b_i^2 S_i^2 / (n^2 N_i)
     against simulated Gaussian record pairs.
Run from the repository root:  python3 tests/test_allocation.py
(or with pytest). Takes a few seconds.
"""
import sys
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "python"))
import allocation_experiment as design

sim = design.sim


def test_allocation_by_sort():
    """Use every possible marginal improvement rather than a heap."""
    rng = np.random.default_rng(743)
    for n, extra in [(3, 11), (20, 50), (50, 89), (11, 0), (800, 800)]:
        weights = rng.lognormal(size=n)
        weights[::7] = 0
        weights[::9] = 2
        actual = design.allocate(weights, extra)
        step = np.arange(1, extra+1)
        candidate_gains = weights[:, None]**2 / (step*(step+1))
        expected = np.square(weights).sum()
        if extra:
            expected -= np.sort(candidate_gains, axis=None)[-extra:].sum()
        assert actual.sum() == n+extra
        np.testing.assert_allclose(np.sum(weights**2/actual), expected, rtol=1e-12)


def test_crossfitted_coefficients():
    """Recover each coefficient using response arrays of unit basis vectors."""
    n = 64
    h = 0.95 * n**(-.25)
    rng = np.random.default_rng(500)
    X = sim.gen_X(n, rng)
    T = sim.gen_T(X, 1, rng)
    test_sets = [np.sort(test) for test in np.array_split(rng.permutation(n), 5)]
    doses = h * np.asarray([-.25, .25, -.5, .5, -1., 1.])
    actual, raw_code = design.dose_weights(T, X, test_sets, doses, h, check=True)

    z, quadrature = leggauss(8)
    final = np.zeros((len(doses), n))
    direct_only = final.copy()
    Y = np.eye(n)
    for test in test_sets:
        train = np.setdiff1d(np.arange(n), test)
        # Correct GPS 1 density: linear mean, normal errors, truncated at 0.02.
        xt = np.column_stack([np.ones(len(train)), X[train]])
        xv = np.column_stack([np.ones(len(test)), X[test]])
        treatment_fit = np.linalg.lstsq(xt, T[train], rcond=None)[0]
        scale = np.sqrt(np.mean((T[train] - xt@treatment_fit)**2))
        density = np.maximum(norm.pdf(T[test], loc=xv@treatment_fit, scale=scale), .02)

        # Ridge least squares written as an augmented least-squares problem.
        features = sim.outcome_features(T[train], X[train])
        ridge = 1e-8 * np.sum(features**2) / features.shape[1]
        augmented_basis = np.vstack([features, np.sqrt(ridge)*np.eye(features.shape[1])])
        augmented_y = np.vstack([Y[train], np.zeros((features.shape[1], n))])
        outcome_fit = np.linalg.lstsq(augmented_basis, augmented_y, rcond=None)[0]
        outcome_residual = Y[test] - sim.outcome_features(T[test], X[test]) @ outcome_fit

        for j, t in enumerate(doses):
            local = np.maximum(0., 0.75*(1-((T[test]-t)/h)**2)/h)/density
            direct_only[j, test] = local
            integral = sum(
                .75*(1-node**2)*wt*sim.outcome_features(
                    np.repeat(t+h*node, len(test)), X[test]).sum(axis=0)
                for node, wt in zip(z, quadrature))
            final[j] += local @ outcome_residual + integral @ outcome_fit
    np.testing.assert_allclose(actual, final.T, atol=1e-10, rtol=1e-11)
    np.testing.assert_allclose(raw_code, direct_only.T, atol=1e-12, rtol=1e-11)
    assert np.any((np.abs(raw_code).sum(axis=1)==0) & (np.abs(actual).sum(axis=1)>0))
    assert np.all(np.count_nonzero(raw_code[:, -2:], axis=1) <= 1)
    print("Coefficient and residual comparator agree with basis-response refits.")
    print("Units outside all windows can have nonzero training coefficients.")
    print("The residual windows at separation 2h do not overlap.")


def test_conditional_risk():
    """Simulate actual Gaussian record pairs for a fixed design."""
    rng = np.random.default_rng(4290)
    n = 16
    experiments = 50_000
    lower, upper = rng.random((2,n))
    contrast = lower-upper
    sigma = rng.lognormal(-.3, .12, size=n)
    average_counts = design.allocate(np.abs(contrast)*sigma, extra=n)
    bias = np.zeros((experiments, 2))
    for i in range(n):
        x,z = rng.normal(size=(2, experiments, average_counts[i]))
        bias[:, 0] += (contrast[i]*sigma[i]/n) * (x+z).mean(axis=1)/2
        bias[:, 1] += (contrast[i]*sigma[i]/n) * (np.sqrt(np.pi)*np.abs(x-z).mean(axis=1)/2-1)
    losses = np.square(bias).sum(axis=1)
    expected = (np.pi-1)/2 * np.sum(np.square(contrast*sigma)/average_counts)/n**2
    standard_error = losses.std(ddof=1)/np.sqrt(experiments)
    assert abs(losses.mean()-expected) < 4 * standard_error
    print(f"Risk predicted from pair formula {expected:.9f}; record simulation "
          f"{losses.mean():.9f} (MC SE {standard_error:.9f}).")


if __name__ == "__main__":
    test_allocation_by_sort()
    print("Independent ordering of marginal gains agrees with the heap allocation.")
    test_crossfitted_coefficients()
    test_conditional_risk()
