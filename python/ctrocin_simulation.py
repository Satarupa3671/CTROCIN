#!/usr/bin/env python3
"""Simulation study of the cross-fitted CTROCIN estimator.

Reproduces the simulation results of main Section "Numerical experiments"
(Simulation studies, Table "Ranges of cross-fitted performance at n=800") and of
Supplementary Section S4 ("Additional causal simulation studies"): the
estimator comparison table, the cross-fitted Wasserstein, log-Euclidean and
Aitchison tables at n=300 and n=800, and the overlap diagnostics table.

Design. Three outcome geometries (distributions under the 2-Wasserstein metric,
5 x 5 positive-definite matrices under the log-Euclidean metric, six-part
compositions under the Aitchison metric), two outcome models (A and B), three
treatment mechanisms (GPS 1-3), n in {300, 800} and four nuisance regimes
(C/C, C/M, M/C, M/M, for the outcome regression and the treatment density, in
that order). Each of the 36 design cells uses 300 Monte Carlo replications.

Each outcome is generated directly in its exact Hilbert representation
V = rho(Y): the weighted quantile vector for distributions, svec(log Y) for
matrices and the isometric log-ratio coordinates for compositions. The
estimators therefore act on Euclidean vectors, and the Hilbert norm is the
Euclidean norm of these vectors.

Estimators, for a dose t, bandwidth h and Epanechnikov kernel K_h:
  OR   n^{-1} sum_i int K_h(s-t) m(s, X_i) ds               (integrated regression)
  IPW  n^{-1} sum_i K_h(T_i-t) V_i / f(T_i | X_i)
  DR   OR + n^{-1} sum_i K_h(T_i-t) {V_i - m(T_i, X_i)} / f(T_i | X_i)
  CF   the DR estimator with m and f fitted outside the fold of unit i
       (eq. cf:est of the main text, five folds)
Inference uses Wald ellipsoids (eq. wald-region-main) for q fixed projections
of the cross-fitted estimate, with the covariance computed from the full
fold-specific scores.

Inputs: none (all data are simulated). Command line: --reps, --workers,
--output-dir.
Outputs, written to --output-dir:
  simulation_cf_summary.csv          ISB, IMSE, IRMSE and coverage of CF (144 rows)
  simulation_estimator_summary.csv   ISB, IMSE, IRMSE of OR, IPW, DR, CF (576 rows)
  simulation_overlap_diagnostics.csv smallest fitted density, truncated share, ESS (72 rows)
  simulation_metadata.json           seed, design and run time

The statistical code is unchanged from the reference implementation that
produced the archived results; only comments and docstrings were added.
"""
import os
# One numerical thread per worker process; parallelism is over design cells.
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
os.environ.setdefault("OMP_NUM_THREADS","1")
os.environ.setdefault("MKL_NUM_THREADS","1")
import math, json, time, argparse
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
import scipy.stats as st
from numpy.polynomial.legendre import leggauss

# ---------------------------------------------------------------------------
# Design constants (main Section "Simulation studies")
# ---------------------------------------------------------------------------
DEFAULT_OUTDIR=Path(__file__).resolve().parent
DEFAULT_REPS=int(os.environ.get("CTROCIN_REPS","300"))       # Monte Carlo replications per cell
DEFAULT_WORKERS=int(os.environ.get("CTROCIN_WORKERS","4"))   # parallel worker processes
MASTER_SEED=20260821                                         # base of every replication seed
N_VALUES=(300,800)                                           # sample sizes n
SCENARIOS=(1,2,3)                                            # treatment mechanisms GPS 1, 2, 3
MODELS=("A","B")                                             # outcome models
GEOMETRIES=("dist","spd","comp")                             # Wasserstein, log-Euclidean, Aitchison
T_GRID=np.linspace(-.45,.45,7)                               # seven target doses t_1, ..., t_7
BAND_CONST=.95                                               # bandwidth h = 0.95 n^{-1/4}
K_FOLDS=5                                                    # cross-fitting folds L
DENS_FLOOR=.02                                               # truncation of the fitted density

# Quadrature representation for W2 and integrated augmentation
# A distribution with quantile function Q is represented by the vector
# (Q(u_k) sqrt(w_k))_{k=1..31} on 31 Gauss-Legendre nodes u_k in (0,1) with
# weights w_k, so the Euclidean norm approximates the L2(0,1) norm, that is,
# the 2-Wasserstein distance.
M_q=31
xg,wg=leggauss(M_q)
u_nodes=(xg+1)/2
u_weights=wg/2
zq=st.norm.ppf(u_nodes)                      # Phi^{-1}(u_k)
sqrtw=np.sqrt(u_weights)
# Orthonormal directions 1 and Phi^{-1} in the weighted representation; the
# distribution coverage uses the two projections onto them.
v1=sqrtw.copy(); v1=v1/np.linalg.norm(v1)
v2=sqrtw*zq; v2=v2-v1*(v1@v2); v2=v2/np.linalg.norm(v2)
P_dist=np.column_stack([v1,v2])
# 15-point Gauss-Legendre rule on [-1,1] for the window integral
# int K_h(s-t) m(s, x) ds = int k(u) m(t+hu, x) du, with k(u) = 0.75 (1-u^2).
QK=15
k_nodes,k_w=leggauss(QK)
k_vals=.75*(1-k_nodes**2)
kw=k_w*k_vals

# Coefficients of the treatment score r(X) = X A_R shared by the three mechanisms.
A_R=np.array([.35,.25,-.25,.30,.15,.10])
SOFTPLUS_CENTER=.7479
# Nuisance regimes: (outcome regression correct?, treatment density correct?).
REGIMES={"CC":(True,True),"CM":(True,False),"MC":(False,True),"MM":(False,False)}

# ---------------------------------------------------------------------------
# Covariates and treatment mechanisms
# ---------------------------------------------------------------------------
def gen_X(n,rng):
    """Six covariates: four standard normal, one Rademacher on {-2, 2}, one uniform on [-3, 3]."""
    X=np.empty((n,6))
    X[:,:4]=rng.normal(size=(n,4))
    X[:,4]=rng.choice([-2.,2.],size=n)
    X[:,5]=rng.uniform(-3.,3.,size=n)
    return X

def r_score(X):
    """Linear treatment score r(X) = X A_R."""
    return X@A_R
def softplus(x):
    """Softplus log(1 + e^x), computed stably."""
    return np.logaddexp(0,x)

def gen_T(X,scenario,rng):
    """Continuous treatment T given X.

    GPS 1: Gaussian linear, T = 0.75 r(X) + 0.60 N(0,1).
    GPS 2: heavy-tailed location-scale, T = 0.55 r(X) + 0.45 t_4.
    GPS 3: nonlinear Gaussian, T = 0.90 {softplus(r(X)) - 0.7479} + 0.58 N(0,1).
    """
    r=r_score(X)
    if scenario==1: return .75*r+.60*rng.normal(size=len(X))
    if scenario==2: return .55*r+.45*rng.standard_t(df=4,size=len(X))
    if scenario==3: return .90*(softplus(r)-SOFTPLUS_CENTER)+.58*rng.normal(size=len(X))
    raise ValueError

# ---------------------------------------------------------------------------
# Outcome-regression features
# ---------------------------------------------------------------------------
def outcome_features(T,X,correct=True):
    """Design matrix of the working outcome regression m(t, x).

    Correct specification: cubic in T, all covariates, the centered square
    X_3^2 - 1 and the treatment interactions of the data-generating models.
    Misspecified specification: cubic in T only, ignoring the covariates.
    """
    T=np.asarray(T)
    if not correct:
        return np.column_stack([np.ones(len(T)),T,T**2,T**3])
    x3sqc=X[:,2]**2-1
    return np.column_stack([
        np.ones(len(T)),T,T**2,T**3,X,x3sqc,
        T*X[:,0],T*X[:,1],T*X[:,3],T*X[:,4],T*x3sqc
    ])

# ---------------------------------------------------------------------------
# Distribution-valued outcomes (2-Wasserstein; quantile representation)
# ---------------------------------------------------------------------------
def gamma_base(T,X):
    """Conditional location gamma(T, X) of the distributional outcome."""
    T=np.asarray(T); x3sqc=X[:,2]**2-1
    main=.35*X[:,0]+.25*X[:,1]-.30*X[:,2]+.15*X[:,3]+.12*X[:,4]+.10*X[:,5]
    inter=.20*X[:,0]-.12*X[:,1]-.15*X[:,3]-.08*X[:,4]-.10*x3sqc
    return .50+.15*T-.10*T**2+.12*T**3+main+T*inter

def gamma_truth(t):
    """Covariate average of gamma at dose t: 0.50 + 0.15 t - 0.10 t^2 + 0.12 t^3."""
    return .50+.15*t-.10*t**2+.12*t**3

def gen_distribution_outcome(T,X,model,rng):
    """Weighted quantile vectors of the distributional outcomes.

    Model A: Gaussian location-scale quantile process
    Q(u) = gamma(T, X) + e + S Phi^{-1}(u), with e ~ N(0, 0.32^2) and
    S = 0.72 exp(0.14 Z - 0.14^2/2), so E(S) = 0.72.
    Model B: applies the randomly signed monotone transport
    q -> q - sin(k pi q)/(|k| pi), k uniform on {-2, -1, 1, 2}, which keeps the
    mean quantile function and gives non-Gaussian distributions.
    """
    n=len(T); g=gamma_base(T,X)
    e=.32*rng.normal(size=n)
    S=.72*np.exp(.14*rng.normal(size=n)-.5*.14**2)
    base=g[:,None]+e[:,None]+S[:,None]*zq[None,:]
    if model=="A": Q=base
    else:
        ks=rng.choice(np.array([-2,-1,1,2]),size=n)
        Q=base-np.sin(ks[:,None]*np.pi*base)/(np.abs(ks)[:,None]*np.pi)
    return Q*sqrtw[None,:]

def truth_distribution(t):
    """Embedded target vartheta_t: the quantile function 0.50 + 0.15t - 0.10t^2 + 0.12t^3 + 0.72 Phi^{-1}(u)."""
    return (gamma_truth(t)+.72*zq)*sqrtw

# ---------------------------------------------------------------------------
# Positive-definite matrix outcomes (log-Euclidean; svec(log Y) in R^15)
# ---------------------------------------------------------------------------
def svec(A):
    """Diagonal entries followed by sqrt(2) times the upper off-diagonal entries; an isometry for the Frobenius norm."""
    r=A.shape[-1]; vals=[]
    for i in range(r): vals.append(A[...,i,i])
    for i in range(r):
        for j in range(i+1,r): vals.append(np.sqrt(2)*A[...,i,j])
    return np.stack(vals,axis=-1)

# Model A: the log-matrix lies in the span of five fixed rank-one projections
# Q e_j e_j^T Q^T; h are the coordinates in that span (M_spd maps h to svec).
r_spd=5; D_spd=15
A=np.fromfunction(lambda i,j: np.sin((i+1)*(j+2))+(i==j)*2.0,(r_spd,r_spd))
Q_spd=np.linalg.qr(A)[0]
M_spd=np.column_stack([svec(Q_spd@np.diag(np.eye(r_spd)[:,jj])@Q_spd.T) for jj in range(r_spd)])
j=np.arange(1,r_spd+1)
a0_A=.10*np.cos(j); b1_A=.18+.04*np.sin(j); b2_A=.05*np.cos(j/2); b3_A=.035*np.sin(j/2)
sc=np.array([.9,-.7,.8,-.6,.5])
C_A=np.outer(sc,A_R)+np.array([[.05*np.sin(jj*(kk+1)) for kk in range(6)] for jj in j])
D_A=np.outer(np.array([.25,-.2,.22,-.18,.15]),np.array([.6,-.4,.3,.2,.25]))
sig_A=.22+.02*j

def spd_A_h_mean(T,X):
    """Conditional mean of the five Model A coordinates: cubic in T, linear in X, with T x covariate interactions."""
    T=np.asarray(T); x3sqc=X[:,2]**2-1
    Zint=np.column_stack([X[:,0],X[:,1],X[:,3],X[:,4],x3sqc])
    return a0_A+T[:,None]*b1_A+T[:,None]**2*b2_A+T[:,None]**3*b3_A+X@C_A.T+T[:,None]*(Zint@D_A.T)

def truth_spd_A(t):
    """Embedded Model A target: svec of the mean log-matrix at dose t."""
    return M_spd@(a0_A+b1_A*t+b2_A*t*t+b3_A*t**3)

# Model B: all 15 log-matrix coordinates, quadratic in T, with AR(1)-correlated
# errors (correlation 0.35) and heteroscedastic scales.
jj=np.arange(1,D_spd+1)
a0_B=.08*np.sin(jj/2); b1_B=.14*np.cos(jj/3); b2_B=.06*np.sin(jj/4)
C_B=np.array([[.20*np.sin(j0*(k+1)/3) for k in range(6)] for j0 in jj])
D_B=np.array([[.08*np.cos(j0*(k+2)/4) for k in range(5)] for j0 in jj])
rho=.35
R_B=rho**np.abs(np.subtract.outer(np.arange(D_spd),np.arange(D_spd)))
L_B=np.linalg.cholesky(R_B)

def spd_B_mean(T,X):
    """Conditional mean of svec(log Y) under Model B."""
    T=np.asarray(T); x3sqc=X[:,2]**2-1
    Zint=np.column_stack([X[:,0],X[:,1],X[:,3],X[:,4],x3sqc])
    return a0_B+T[:,None]*b1_B+T[:,None]**2*b2_B+X@C_B.T+T[:,None]*(Zint@D_B.T)

def truth_spd_B(t):
    """Embedded Model B target at dose t."""
    return a0_B+b1_B*t+b2_B*t*t

def gen_spd_outcome(T,X,model,rng):
    """svec(log Y) for the matrix outcomes; Y = exp(log Y) is strictly positive definite."""
    n=len(T)
    if model=="A":
        h=spd_A_h_mean(T,X)+rng.normal(size=(n,r_spd))*sig_A
        return h@M_spd.T
    mu=spd_B_mean(T,X)
    phase=np.arange(1,D_spd+1)[None,:]
    scales=.18+.045*(1+np.sin(2*np.pi*(.12*phase*T[:,None]+.05*phase*X[:,0,None])))
    eps=rng.normal(size=(n,D_spd))@L_B.T
    return mu+scales*eps

# Three fixed log-matrix projections used for matrix coverage.
P_spd_A=M_spd[:,:3]
trace=np.zeros(D_spd); trace[:r_spd]=1/np.sqrt(r_spd)
contrast=np.zeros(D_spd); contrast[0]=1/np.sqrt(2); contrast[1]=-1/np.sqrt(2)
off=np.zeros(D_spd); off[r_spd]=1
P_spd_B=np.column_stack([trace,contrast,off])

# ---------------------------------------------------------------------------
# Compositional outcomes (Aitchison; isometric log-ratio coordinates in R^5)
# ---------------------------------------------------------------------------
# B_comp is the 6 x 5 Helmert-type contrast matrix with B^T B = I_5, so
# ilr(y) = B^T log(y) is an isometry from the six-part simplex to R^5.
parts=6; D_comp=5
B_comp=np.zeros((parts,D_comp))
for j0 in range(1,parts):
    B_comp[:j0,j0-1]=1/np.sqrt(j0*(j0+1)); B_comp[j0,j0-1]=-j0/np.sqrt(j0*(j0+1))
mu6_A=np.array([2,-1,.5,1,.8,-1.]); Sigma6_A=.25*np.eye(parts)
mu6_B=np.ones(parts); Sigma6_B=np.fromfunction(lambda i,j: np.exp(-np.abs(i-j))/4,(parts,parts))
mu_ilr_A=B_comp.T@mu6_A; mu_ilr_B=B_comp.T@mu6_B
L_comp_A=np.linalg.cholesky(B_comp.T@Sigma6_A@B_comp)
L_comp_B=np.linalg.cholesky(B_comp.T@Sigma6_B@B_comp)
jc=np.arange(1,D_comp+1)
a0_C=.08*np.cos(jc); b1_C=.20*np.sin(jc/2); b2_C=.04*np.cos(jc/2); b3_C=.045*np.sin(jc/3)
C_C=np.array([[.24*np.sin(j0*(k+1)/2) for k in range(6)] for j0 in jc])
D_C=np.array([[.10*np.cos(j0*(k+2)/3) for k in range(5)] for j0 in jc])

def comp_mean_base(T,X):
    """Dose- and covariate-dependent part of the ilr mean, common to Models A and B."""
    T=np.asarray(T); x3sqc=X[:,2]**2-1
    Zint=np.column_stack([X[:,0],X[:,1],X[:,3],X[:,4],x3sqc])
    return a0_C+T[:,None]*b1_C+T[:,None]**2*b2_C+T[:,None]**3*b3_C+X@C_C.T+T[:,None]*(Zint@D_C.T)

def gen_comp_outcome(T,X,model,rng):
    """ilr coordinates of the compositions: logistic-normal with independent (A) or exponentially correlated (B) log-parts."""
    base=comp_mean_base(T,X)
    if model=="A": return base+mu_ilr_A+rng.normal(size=(len(T),D_comp))@L_comp_A.T
    return base+mu_ilr_B+rng.normal(size=(len(T),D_comp))@L_comp_B.T

def truth_comp(t,model):
    """Embedded compositional target at dose t."""
    mu=mu_ilr_A if model=="A" else mu_ilr_B
    return a0_C+b1_C*t+b2_C*t*t+b3_C*t**3+mu
# Coverage uses the first three fixed ilr coordinates.
P_comp=np.eye(D_comp)[:,:3]

# ---------------------------------------------------------------------------
# Dispatch by geometry
# ---------------------------------------------------------------------------
def gen_outcome(T,X,geometry,model,rng):
    """Hilbert representation V = rho(Y) of the simulated outcomes."""
    if geometry=="dist": return gen_distribution_outcome(T,X,model,rng)
    if geometry=="spd": return gen_spd_outcome(T,X,model,rng)
    return gen_comp_outcome(T,X,model,rng)

def truth_outcome(t,geometry,model):
    """Embedded FERF vartheta_t = rho(beta_t) at dose t."""
    if geometry=="dist": return truth_distribution(t)
    if geometry=="spd": return truth_spd_A(t) if model=="A" else truth_spd_B(t)
    return truth_comp(t,model)

def projection_matrix(geometry,model):
    """Columns q_1, ..., q_d: the fixed functionals used by the Wald ellipsoids."""
    if geometry=="dist": return P_dist
    if geometry=="spd": return P_spd_A if model=="A" else P_spd_B
    return P_comp

# ---------------------------------------------------------------------------
# Nuisance fits: outcome regression m(t, x) and treatment density f(t | x)
# ---------------------------------------------------------------------------
def fit_mv_ols(T,X,Y,correct):
    """Multivariate least squares of V on the regression features, with a tiny ridge (1e-8 x mean eigenvalue) for stability."""
    F=outcome_features(T,X,correct); XtX=F.T@F
    lam=1e-8*np.trace(XtX)/XtX.shape[0]
    coef=np.linalg.solve(XtX+lam*np.eye(XtX.shape[0]),F.T@Y)
    return {"coef":coef,"correct":correct}

def predict_mv(model,T,X):
    """Fitted regression m(T_i, X_i)."""
    return outcome_features(np.asarray(T),X,model["correct"])@model["coef"]

def density_features(X,scenario,correct):
    """Mean features of the treatment-density model: linear in X (GPS 1, 2) or in softplus(r(X)) (GPS 3); intercept only when misspecified."""
    n=len(X)
    if not correct: return np.ones((n,1))
    if scenario in (1,2): return np.column_stack([np.ones(n),X])
    return np.column_stack([np.ones(n),softplus(r_score(X))])

def fit_density(T,X,scenario,correct):
    """Location-scale density f(t | x): least-squares mean, residual scale; t_4 errors for the correct GPS 2 model, normal otherwise.

    The scale is bounded below by 0.05.
    """
    F=density_features(X,scenario,correct); beta=np.linalg.lstsq(F,T,rcond=None)[0]
    res=T-F@beta
    if correct and scenario==2:
        family="t"; df=4; scale=np.sqrt(np.mean(res**2)*(df-2)/df)
    else:
        family="normal"; df=None; scale=np.sqrt(np.mean(res**2))
    return {"beta":beta,"scale":max(scale,.05),"family":family,"df":df,"scenario":scenario,"correct":correct}

def pred_density(model,t,X):
    """Fitted conditional density f(t | X_i); t may be a scalar dose or a vector of treatments."""
    t=np.asarray(t)
    if t.ndim==0: t=np.full(len(X),float(t))
    mu=density_features(X,model["scenario"],model["correct"])@model["beta"]
    z=(t-mu)/model["scale"]
    if model["family"]=="normal": return st.norm.pdf(z)/model["scale"]
    return st.t.pdf(z,df=model["df"])/model["scale"]

def augment_predict(or_model,t,X,h):
    """Integrated regression int K_h(s-t) m(s, X_i) ds by 15-point Gauss-Legendre quadrature."""
    out=None
    for u,w in zip(k_nodes,kw):
        pred=predict_mv(or_model,np.full(len(X),t+h*u),X)
        out=w*pred if out is None else out+w*pred
    return out

def epan_K_h(x,h):
    """Epanechnikov kernel K_h(x) = 0.75 (1 - (x/h)^2) / h on |x| <= h."""
    u=x/h
    return np.where(np.abs(u)<=1,.75*(1-u*u)/h,0.0)

def pinv_psd(A,tol=1e-10):
    """Pseudo-inverse of a symmetric positive semidefinite matrix and its numerical rank."""
    vals,vecs=np.linalg.eigh((A+A.T)/2); mx=max(vals.max(),1.0); keep=vals>tol*mx
    if not np.any(keep): return np.zeros_like(A),0
    return (vecs[:,keep]/vals[keep])@vecs[:,keep].T,int(keep.sum())

# ---------------------------------------------------------------------------
# One Monte Carlo replication
# ---------------------------------------------------------------------------
def estimate_replicate(n,scenario,geometry,out_model,h,t_grid,rng):
    """Simulate one sample and compute all estimators, Wald statistics and overlap diagnostics.

    Returns the cross-fitted estimates (regime x dose x coordinate), the
    full-sample OR, IPW and DR estimates, the Wald statistics
    n h (theta_hat - theta)^T Omega_hat^{-1} (theta_hat - theta) for the q
    projections, the true targets and the density diagnostics.
    The order of random draws (X, T, V, then the fold permutation) fixes the
    results for a given seed.
    """
    X=gen_X(n,rng); T=gen_T(X,scenario,rng); Y=gen_outcome(T,X,geometry,out_model,rng); d=Y.shape[1]
    # Full-sample (non-cross-fitted) nuisance fits for the OR, IPW and DR estimators.
    or_full={oc:fit_mv_ols(T,X,Y,oc) for oc in (True,False)}
    den_full={dc:fit_density(T,X,scenario,dc) for dc in (True,False)}
    full_est={reg:{e:[] for e in ("OR","IPW","DR")} for reg in REGIMES}
    scores={reg:[np.zeros((n,d)) for _ in t_grid] for reg in REGIMES}
    cf_fT={dc:np.zeros(n) for dc in (True,False)}
    for t in t_grid:
        K=epan_K_h(T-t,h)
        full_predT={oc:predict_mv(or_full[oc],T,X) for oc in (True,False)}
        full_aug={oc:augment_predict(or_full[oc],t,X,h) for oc in (True,False)}
        full_den={dc:pred_density(den_full[dc],T,X) for dc in (True,False)}
        for reg,(oc,dc) in REGIMES.items():
            fd=np.maximum(full_den[dc],DENS_FLOOR)               # truncated density
            full_est[reg]["OR"].append(full_aug[oc].mean(axis=0))
            full_est[reg]["IPW"].append((K[:,None]/fd[:,None]*Y).mean(axis=0))
            full_est[reg]["DR"].append((K[:,None]/fd[:,None]*(Y-full_predT[oc])+full_aug[oc]).mean(axis=0))
    # Cross-fitting: random partition into K_FOLDS folds; nuisances fitted off-fold.
    perm=rng.permutation(n); fold_id=np.empty(n,dtype=int)
    for l,inds in enumerate(np.array_split(perm,K_FOLDS)): fold_id[inds]=l
    for l in range(K_FOLDS):
        te=np.where(fold_id==l)[0]; tr=np.where(fold_id!=l)[0]
        or_mod={oc:fit_mv_ols(T[tr],X[tr],Y[tr],oc) for oc in (True,False)}
        den_mod={dc:fit_density(T[tr],X[tr],scenario,dc) for dc in (True,False)}
        mT={oc:predict_mv(or_mod[oc],T[te],X[te]) for oc in (True,False)}
        fT={dc:pred_density(den_mod[dc],T[te],X[te]) for dc in (True,False)}
        for dc in (True,False): cf_fT[dc][te]=fT[dc]
        for tj,t in enumerate(t_grid):
            K=epan_K_h(T[te]-t,h)
            aug={oc:augment_predict(or_mod[oc],t,X[te],h) for oc in (True,False)}
            for reg,(oc,dc) in REGIMES.items():
                fd=np.maximum(fT[dc],DENS_FLOOR)
                # Score psi_i(t) of eq. cf:est: integrated regression plus
                # inverse-density weighted residual.
                scores[reg][tj][te,:]=K[:,None]/fd[:,None]*(Y[te]-mT[oc])+aug[oc]
    cf_est={reg:np.stack([arr.mean(axis=0) for arr in scores[reg]]) for reg in REGIMES}
    # Wald statistics for the q fixed projections at each dose.
    P=projection_matrix(geometry,out_model); q=P.shape[1]
    truths=np.stack([truth_outcome(t,geometry,out_model) for t in t_grid])
    cover_stats={reg:[] for reg in REGIMES}
    for reg in REGIMES:
        for tj in range(len(t_grid)):
            # Sigma_hat_t = (h/n) sum_i (psi_i - psi_bar)(psi_i - psi_bar)^T from
            # the full fitted scores; Var(estimate) = Sigma_hat_t / (n h).
            S=scores[reg][tj]; centered=S-S.mean(axis=0)
            Sigma=h*(centered.T@centered)/n; cov=Sigma/(n*h)
            diff=P.T@(cf_est[reg][tj]-truths[tj]); covp=P.T@cov@P
            inv,rank=pinv_psd(covp)
            cover_stats[reg].append(float(diff@inv@diff) if rank==q else np.nan)
    # Overlap diagnostics from the cross-fitted densities on the active kernel windows.
    diagnostics={}
    for dc in (True,False):
        raw=[]; ess=[]
        for t in t_grid:
            K=epan_K_h(T-t,h); active=K>0
            if np.any(active):
                vals=cf_fT[dc][active]; raw.extend(vals.tolist())
                wt=K[active]/np.maximum(vals,DENS_FLOOR)
                ess.append((wt.sum()**2)/(np.sum(wt**2)+1e-16))   # local effective sample size
        vals=np.asarray(raw)
        diagnostics[dc]={"min_raw":float(vals.min()),"trunc_share":float(np.mean(vals<DENS_FLOOR)),"min_ess":float(np.min(ess))}
    return {"cf":cf_est,"full":full_est,"stats":cover_stats,"truth":truths,"diagnostics":diagnostics,"q":q}

# ---------------------------------------------------------------------------
# Monte Carlo summaries
# ---------------------------------------------------------------------------
def summarize_reps(reps,t_grid):
    """Performance measures over replications for one design cell.

    ISB   = J^{-1} sum_j || R^{-1} sum_r theta_hat_r(t_j) - theta(t_j) ||^2
    IMSE  = (R J)^{-1} sum_r sum_j || theta_hat_r(t_j) - theta(t_j) ||^2,  IRMSE = sqrt(IMSE)
    pointwise coverage: average over doses of the indicator that the Wald
    statistic is at most chi^2_q(0.95); finite-grid coverage: all seven
    statistics at most chi^2_q(1 - 0.05/7) (Bonferroni). Standard errors are
    Monte Carlo standard errors over the R replications.
    """
    R=len(reps); J=len(t_grid); cfrows=[]; estrows=[]
    truth=reps[0]["truth"]; q=reps[0]["q"]
    crit=st.chi2.ppf(.95,q); crit_grid=st.chi2.ppf(1-.05/J,q)
    for reg in REGIMES:
        est=np.stack([r["cf"][reg] for r in reps]); mean_est=est.mean(0)
        isb=np.mean(np.sum((mean_est-truth)**2,axis=1)); imse=np.mean(np.sum((est-truth[None,:,:])**2,axis=2))
        stats=np.asarray([r["stats"][reg] for r in reps]); cover=stats<=crit; grid=np.all(stats<=crit_grid,axis=1)
        ravg=cover.mean(axis=1)
        cfrows.append({"regime":reg,"ISB":isb,"IMSE":imse,"IRMSE":np.sqrt(imse),
                       "pointwise":ravg.mean(),"point_se":ravg.std(ddof=1)/np.sqrt(R),
                       "finite_grid":grid.mean(),"grid_se":np.sqrt(grid.mean()*(1-grid.mean())/R)})
        for estname in ("OR","IPW","DR"):
            vals=np.stack([np.stack(r["full"][reg][estname]) for r in reps]); m=vals.mean(0)
            ei=np.mean(np.sum((vals-truth[None,:,:])**2,axis=2))
            eb=np.mean(np.sum((m-truth)**2,axis=1))
            estrows.append({"regime":reg,"estimator":estname,"ISB":eb,"IMSE":ei,"IRMSE":np.sqrt(ei)})
        vals=est; m=vals.mean(0)
        ei=np.mean(np.sum((vals-truth[None,:,:])**2,axis=2)); eb=np.mean(np.sum((m-truth)**2,axis=1))
        estrows.append({"regime":reg,"estimator":"CF","ISB":eb,"IMSE":ei,"IRMSE":np.sqrt(ei)})
    # Overlap: smallest raw density, mean truncated share, mean of the minimum ESS over doses.
    drows=[]
    for dc in (True,False):
        drows.append({"density_model":"correct" if dc else "misspecified",
                      "min_raw_density":min(r["diagnostics"][dc]["min_raw"] for r in reps),
                      "truncated_share":np.mean([r["diagnostics"][dc]["trunc_share"] for r in reps]),
                      "mean_min_ess":np.mean([r["diagnostics"][dc]["min_ess"] for r in reps])})
    return pd.DataFrame(cfrows),pd.DataFrame(estrows),pd.DataFrame(drows)

def seed_for(geometry,model,scenario,n,rep):
    """Seed of one replication; it depends only on the design cell and the replication index, not on worker scheduling."""
    gi={"dist":1,"spd":2,"comp":3}[geometry]; mi={"A":1,"B":2}[model]
    return MASTER_SEED+gi*100_000_000+mi*10_000_000+scenario*1_000_000+n*1000+rep

def run_combo(args):
    """Run all replications of one design cell (geometry, model, GPS, n) and summarize them."""
    geometry,model,scenario,n,reps_count=args
    h=BAND_CONST*n**(-.25); reps=[]
    for rep in range(reps_count):
        rng=np.random.default_rng(seed_for(geometry,model,scenario,n,rep))
        reps.append(estimate_replicate(n,scenario,geometry,model,h,T_GRID,rng))
    cf,est,diag=summarize_reps(reps,T_GRID)
    for df in (cf,est,diag):
        df.insert(0,"n",n); df.insert(0,"outcome_model",model); df.insert(0,"gps_scenario",scenario); df.insert(0,"geometry",geometry)
    return cf,est,diag

# ---------------------------------------------------------------------------
# Command line and output
# ---------------------------------------------------------------------------
def parse_args():
    """Command-line options: replications, worker processes and output directory."""
    parser=argparse.ArgumentParser(
        description="Exact Python reference implementation for the CTROCIN simulation study."
    )
    parser.add_argument("--reps",type=int,default=DEFAULT_REPS,
                        help="Monte Carlo replications per design cell (default: 300).")
    parser.add_argument("--workers",type=int,default=DEFAULT_WORKERS,
                        help="Parallel worker processes (default: 4).")
    parser.add_argument("--output-dir",type=Path,default=DEFAULT_OUTDIR,
                        help="Directory for CSV and JSON output.")
    args=parser.parse_args()
    if args.reps < 2:
        parser.error("--reps must be at least 2 because Monte Carlo standard errors are reported.")
    if args.workers < 1:
        parser.error("--workers must be at least 1.")
    return args

def main():
    """Run the 36 design cells in parallel and write the three summary CSVs and the metadata."""
    args=parse_args()
    outdir=args.output_dir.expanduser().resolve()
    outdir.mkdir(parents=True,exist_ok=True)
    tasks=[(g,m,s,n,args.reps) for g in GEOMETRIES for m in MODELS for s in SCENARIOS for n in N_VALUES]
    all_cf=[]; all_est=[]; all_diag=[]; start=time.time()
    workers=min(args.workers,len(tasks))
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs={ex.submit(run_combo,t):t[:4] for t in tasks}
        for fut in as_completed(futs):
            t=futs[fut]; cf,est,diag=fut.result()
            all_cf.append(cf); all_est.append(est); all_diag.append(diag)
            print("finished",t,"elapsed",round(time.time()-start,1),flush=True)
    # Sorting makes the output independent of the order in which cells finish.
    cf=pd.concat(all_cf,ignore_index=True).sort_values(["geometry","outcome_model","gps_scenario","n","regime"])
    est=pd.concat(all_est,ignore_index=True).sort_values(["geometry","outcome_model","gps_scenario","n","regime","estimator"])
    diag=pd.concat(all_diag,ignore_index=True).sort_values(["geometry","outcome_model","gps_scenario","n","density_model"])
    cf.to_csv(outdir/"simulation_cf_summary.csv",index=False,float_format="%.10g")
    est.to_csv(outdir/"simulation_estimator_summary.csv",index=False,float_format="%.10g")
    diag.to_csv(outdir/"simulation_overlap_diagnostics.csv",index=False,float_format="%.10g")
    meta={"master_seed":MASTER_SEED,"replications":args.reps,"sample_sizes":list(N_VALUES),
          "gps_scenarios":list(SCENARIOS),"outcome_models":list(MODELS),"geometries":list(GEOMETRIES),
          "dose_grid":T_GRID.tolist(),"bandwidth":"0.95*n^(-1/4)","kernel":"Epanechnikov",
          "folds":K_FOLDS,"density_floor":DENS_FLOOR,"w2_quadrature_nodes":M_q,
          "augmentation_quadrature_nodes":QK,"workers":workers,
          "elapsed_seconds":time.time()-start}
    (outdir/"simulation_metadata.json").write_text(json.dumps(meta,indent=2))
    print("complete",meta,flush=True)
if __name__=="__main__": main()
