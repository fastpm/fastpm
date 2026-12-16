# Gate6f / batch14 — frozen volume/ensemble assessment and release scope

Prerequisite: gate6e finite-band nonlinear projection PASS and batch13 recorded.
Standing authorization continues. This is a scientific scope assessment, not
permission to label a tiny periodic fixture a cosmological simulation ensemble.

## Missing-mode calculation

Use pinned CAMB2.0.5 with the batch07 cosmology/primordial normalization
(Ωm=.3,h=.7,Ωb=.05,As2.1e-9,ns.965,massless neutrinos,standard radiation).
Compute the actual CAMB potential derivative and background for the unattenuated
late-time windows amin=.5,.7; ell2..30. Unlike the native radiation-free kernel,
this independent assessment may include superhorizon/radiation effects. Do not
extend FastPM's validated k range by assumption.

Integrate4π∫dln(k)P_R |∫2Phi' j_l(kχ)dln(a)|². Baseline k_h=1e-5..0.1h/Mpc,
2049 log-spaced k nodes and1025 time nodes; compare1025 k /513 time subsampling.
Require each auto-spectrum refinement change<0.2%. Check the low/high-k tails
by separately reporting power below the prior.0003 and above.05h/Mpc boundaries;
no claim about infinite-k convergence without a further bounded extension.
If quadrature fails, preserve outputs and refine before using the assessment.

For L400,1000,2000,4000,8000,16000Mpc/h, remove k<2π/L and report each ell's
fractional power loss. Integrate the cutoff with an inserted boundary value,
not a grid-dependent nearest-bin step. Cross-check cumulative and direct
integration (<0.2% of baseline power). This is the continuum missing-mode
estimate, not cubic-lattice anisotropy, repeated-structure bias or nonlinear
finite-volume convergence. The5% missing-power goal is a diagnostic target:
failure means that box is unsuitable for that window/ell claim, not that the
assessment itself should change its target to pass.

## Ensemble uncertainty control

For an isotropic Gaussian linear sky, test the known estimator distribution
(2ell+1) C_hat/C = chi-square_(2ell+1). Fixed seed20261217,32768 realizations,
ell2..30. Require mean within5 analytic standard errors and variance within5
standard errors of the chi-square variance (use its exact fourth moment).
Show single-sky cosmic variance sqrt(2/(2ell+1)) and the ensemble count needed
for a5% mean-spectrum standard error. This analytic statistical control is not
an N-body seed ensemble and cannot certify nonlinear covariance.

Plots: missing-power fraction vs ell and box/window; quadrature residuals;
Gaussian estimator mean/variance checks; required ensemble count. Record all
parameters, data, versions and limits. No stochastic test rerolling.

## Cost and decision

One CAMB analysis at a time, BLAS/OpenMP threads≤4, peakRSS≤2GiB, runtime≤15min;
no new N-body campaign in this batch. Evidence≤512MiB. Reassess if convergence
requires a larger bounded calculation; preserve failures.

After evidence, decide release scope explicitly. The current implementation
can be proposed as experimental bounded source and offline reference APIs if
all applicable controls and final code/license/regression review pass, with
cosmological production claims excluded. A production cosmological map release
requires a larger volume/resolution/seed campaign and remains a separate open
workstream. Do not call the entire scientific project complete merely because
an experimental draft PR becomes ready. Remote CI must be reported as observed,
not assumed; publishing requires the already requested repository contribution
and available authentication, not invented credentials.

Before the first assessment outputs, add a CAMB accuracy cross-check over the
expanded k range: compare boost/hierarchy2 against4 on the same grid, requiring
<0.2% auto-spectrum change. Previous batch07 accuracy controls covered a
narrower band; they are not silently extended to the new low-k tail. Keep the
same15min/2GiB resource cap and preserve any failure.
