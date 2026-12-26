"""Measurement-allocation experiment for reconstructed distributional outcomes.

Reproduces Supplementary Section S4 "Measurement allocation for reconstructed
distributions" (Table "Mean percentage reduction in conditional squared
measurement error for a contrast") and the allocation numbers quoted after
Theorem "allocation" in the main text (33.04% and 0.51%).

Design. Distribution Model A, treatment mechanism GPS 1, n = 800, C/C working
models, five folds and the same baseline covariates, doses and folds as the
main simulation (the random draws reproduce the main simulation's first
replications exactly). Each unit receives one pair of records; the remaining
800 pairs are allocated by one of four rules. For a pair of records Z_1, Z_2
from the unit's normal distribution, the batch estimate
(Z_1 + Z_2)/2 + (sqrt(pi)/2)|Z_1 - Z_2| Phi^{-1}(u) has conditional squared
error (pi - 1) S_i^2 / 2, so the conditional risk of a contrast between doses
t and t' is
    R(N) = v n^{-2} sum_i {b_i(t) - b_i(t')}^2 / N_i,
    v = (pi - 1)/2 * 0.72^2 * exp(0.14^2)        (eq. allocation-risk),
where b_i(t) is the coefficient of unit i in the cross-fitted estimator
(residual weight plus its contribution through the fitted regressions,
eq. allocation-coef). Doses are t = -d h/2 and t' = d h/2 for d in {1/2, 1, 2}.
No administrative records or unobserved responses enter the allocation.

Inputs: none (all data are simulated).
Outputs, written to the chosen output directory:
  record_allocation_replicates.csv  risk of each rule in each of 300 replications and 3 separations
  record_allocation_summary.csv     mean risk and mean percentage saving relative to equal allocation

The statistical code is unchanged from the version that produced the archived
results; only comments, docstrings, the module name of the simulation code and
the output-directory argument were changed.
"""
import argparse
from pathlib import Path
import heapq
import ctrocin_simulation as sim
import numpy as np
import pandas as pd
from itertools import product

def allocate(magnitude, extra):
    """Exact integer minimization with a floor of one pair per unit.

    Minimizes sum_i w_i^2 / N_i over integers N_i >= 1 with sum_i N_i = n + extra,
    where w_i = magnitude[i]. Starting from N_i = 1, each additional pair goes to
    a unit with the largest gain w_i^2 / {N_i (N_i + 1)} (Theorem "allocation");
    a heap holds the current gains, and ties go to the smallest index.
    """
    w2 = np.square(magnitude)
    counts = np.ones(len(w2), dtype=int)
    queue = [(-v/2, i) for i, v in enumerate(w2)]
    heapq.heapify(queue)
    for _ in range(extra):
        i = queue[0][1]
        counts[i] += 1
        k = int(counts[i])
        heapq.heapreplace(queue, (-w2[i]/(k*(k+1)), i))
    assert counts.sum() == len(w2) + extra and np.min(counts) > 0
    # No transfer of one pair can improve the objective.
    losses = w2[counts>1]/((counts[counts>1]-1)*counts[counts>1])
    if len(losses):
        assert np.max(w2/(counts*(counts+1))) <= min(losses) + 1e-11
    return counts

def integrated_features(t, X, h):
    """Exact window integral int K_h(s-t) g(s, X_i) ds of the correct regression features.

    Under the symmetric Epanechnikov kernel (second moment 1/5), T^2 becomes
    t^2 + h^2/5 and T^3 becomes t^3 + 3 t h^2/5; the other features are unchanged.
    """
    # Only T^2 and T^3 require changes under the symmetric Epanechnikov kernel.
    g = sim.outcome_features(np.full(len(X), t), X)
    g[:, 2] += h*h/5
    g[:, 3] += 3*t*h*h/5
    return g

def dose_weights(T, X, tests, doses, h, check=False):
    """Columns give n times the linear coefficients of each estimated mean.

    The cross-fitted estimator at dose t is linear in the responses:
    theta_hat(t) = n^{-1} sum_i b_i(t) V_i. For each fold, the residual weight
    a_i(t) = K_h(T_i - t) / f_l(T_i | X_i) applies to the held-out units, and
    the training units receive the coefficients that the integrated regression
    and the subtracted fitted values place on them through the least-squares
    fit. Returns (b, a): the full coefficients and the residual weights, each
    n x len(doses). With check=True, the coefficients are compared with a direct
    evaluation of the estimator on random response vectors.
    """
    n = len(T)
    F = sim.outcome_features(T, X)
    raw = np.zeros((n, len(doses)))
    train = raw.copy()
    if check:
        marks = np.random.default_rng(101).normal(size=(n, 3))
        direct = np.zeros((len(doses), 3))
    for test in tests:
        mask = np.ones(n, dtype=bool)
        mask[test] = False
        A = F[mask]
        gram = A.T@A
        gram += 1e-8*np.trace(gram)/len(gram)*np.eye(len(gram))
        den = sim.fit_density(T[mask], X[mask], scenario=1, correct=True)
        f = np.maximum(sim.pred_density(den, T[test], X[test]), sim.DENS_FLOOR)
        raw[test] = sim.epan_K_h(T[test,None]-doses, h)/f[:,None]
        B = np.vstack([integrated_features(t, X[test], h).sum(0) for t in doses])
        train[mask] += A@np.linalg.solve(gram, (B - raw[test].T@F[test]).T)
        if check:
            model = sim.fit_mv_ols(T[mask], X[mask], marks[mask], correct=True)
            resid = marks[test] - sim.predict_mv(model, T[test], X[test])
            for j,t in enumerate(doses):
                int_pred = sim.augment_predict(model,t,X[test],h)
                direct[j] += int_pred.sum(0) + raw[test,j]@resid
    if check:
        np.testing.assert_allclose((raw+train).T@marks,direct,atol=2e-8,rtol=1e-10)
    return raw+train, raw

def check_rules():
    """Self-checks: greedy allocation against enumeration, and the moments of the normal pair estimate."""
    # Compare greedy allocation to enumeration, including ties and zero weights.
    for w in [np.array([0.,1.,4.]), np.ones(3), np.array([1.,2.,2.])]:
        for b in range(3,11):
            best = min(sum(w**2/m) for m in product(range(1,b), repeat=3) if sum(m)==b)
            np.testing.assert_allclose(sum(w**2/allocate(w,b-3)), best)
    # Independent numerical check of the normal pair representation.
    x,y = np.random.default_rng(1701).normal(size=(2,200000))
    m,s = (x+y)/2, np.sqrt(np.pi)*np.abs(x-y)/2
    assert abs(m.mean()) < .01 and abs(s.mean()-1) < .01
    assert abs(np.mean(m*m+(s-1)**2) - (np.pi-1)/2) < .015

def run(outdir):
    """Run the 300 replications for the three dose separations and write both CSVs to outdir.

    Rules: equal (two pairs per unit), separate (minimizes the sum of the two
    profile risks, weights b_i(t)^2 + b_i(t')^2), residual (contrast of the
    residual weights a_i alone) and contrast (full contrast weights
    b_i(t) - b_i(t'), the optimum of Theorem "allocation").
    """
    check_rules()
    n, reps = 800, 300
    h = sim.BAND_CONST*n**(-.25)
    gaps = np.array([.5,1.,2.])
    doses = np.ravel(gaps[:,None]*np.array([-.5,.5])*h)
    v = (np.pi-1)/2 * .72**2 * np.exp(.14**2)
    rows = []
    for rep in range(reps):
        # Same seed and draw order as the main simulation (distribution, Model A, GPS 1, n = 800).
        rng = np.random.default_rng(sim.seed_for("dist","A",1,n,rep))
        X = sim.gen_X(n,rng)
        T = sim.gen_T(X,1,rng)
        sim.gen_distribution_outcome(T,X,"A",rng)  # advance to original fold draw
        tests = [np.sort(a) for a in np.array_split(rng.permutation(n),sim.K_FOLDS)]
        W,A = dose_weights(T,X,tests,doses,h,check=(rep<3))
        for k,gap in enumerate(gaps):
            j = 2*k
            diff = W[:,j]-W[:,j+1]
            design = dict(equal=np.full(n,2),
                          separate=allocate(np.hypot(W[:,j],W[:,j+1]), n),
                          residual=allocate(A[:,j]-A[:,j+1], n),
                          contrast=allocate(diff,n))
            # Conditional risk R(N) of the contrast under each allocation.
            loss = {method:v*np.sum(diff**2/m)/n**2 for method,m in design.items()}
            assert loss["contrast"] <= min(loss.values()) + 1e-12
            rows.append(dict(rep=rep,gap=gap,**loss))
    df = pd.DataFrame(rows)
    # Mean risk and mean paired percentage saving 100 {1 - R(N) / R(N_equal)}, with standard errors.
    summary = []
    for gap,d in df.groupby('gap'):
        for method in ('equal','separate','residual','contrast'):
            pct = 100*(1-d[method]/d.equal)
            summary.append(dict(gap=gap,design=method,risk=d[method].mean(),
                                risk_se=d[method].sem(),saving=pct.mean(),saving_se=pct.sem()))
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out/'record_allocation_replicates.csv', index=False)
    result = pd.DataFrame(summary)
    result.to_csv(out/'record_allocation_summary.csv', index=False)
    print(result.to_string(index=False))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Measurement-allocation experiment (Supplementary Section S4).")
    parser.add_argument("--output-dir", type=Path,
                        default=Path(__file__).resolve().parent.parent/"results"/"full"/"allocation",
                        help="Directory for the two CSV files (default: results/full/allocation).")
    run(parser.parse_args().output_dir)
