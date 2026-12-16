# Gate6f / batch14 — volume/ensemble assessment PASS; production scope open

2026-12-17, Asia/Tokyo. Evidence: `validation/volume-assessment-20261217/`.
All12 assessment/convergence/resource checks pass. This quantifies limitations;
it does not make the400Mpc/h nonlinear fixture a cosmological volume or an
N-body ensemble. Proceed to final review of experimental source/offline APIs,
while retaining production cosmological mapping as an open scientific workstream.

## Missing long modes

Pinned CAMB2.0.5; batch07 cosmology Ωm=.3,h=.7,Ωb=.05,As2.1e-9,ns.965,
massless neutrinos and standard radiation. Integrate the actual CAMB potential
derivative over amin=.5,.7 to a=1, unattenuated and dimensionless, ell2..30.
This independent assessment does not extend the native radiation-free source's
validated k range. Baseline k_h=1e-5..0.1h/Mpc,2049 k nodes,1025 time nodes.
The continuum estimate removes k<2π/L; it does not model cubic-lattice
anisotropy, repeated structures or nonlinear finite-volume effects.

Maximum missing fraction occurs at ell2 in every listed case:

| L [Mpc/h] | a≥.5 missing power | a≥.7 missing power |
|---:|---:|---:|
|400|99.446%|98.610%|
|1000|93.377%|84.032%|
|2000|72.531%|29.000%|
|4000|21.470%|3.240%|
|8000|2.246%|0.242%|
|16000|0.164%|0.0162%|

For the fixed finite-k baseline, the5% target at every ell2..30 is met by
L≥8000Mpc/h for a≥.5, and L≥4000Mpc/h for a≥.7, among tested sizes.
A failed box target remains a failed target; it is not reclassified as a
validation pass for that box. These are volume design estimates, not completed
large-volume N-body runs.

The part below the earlier.0003h/Mpc lower boundary is at most0.0573%/.00558%
for the two windows. The part above the earlier.05h/Mpc upper boundary is at
most2.545%/12.665%. Thus the previous finite-band CAMB validation must not be
relabeled as a full-k sky prediction. No infinite-k convergence claim is made.
Adding positive power above.1 would reduce these missing-low-k fractions;
the uncomputed very-low-k tail is not silently included.

## Numerical validation

Each window passes the0.2% spectral-change bound:

| Control | a≥.5 | a≥.7 |
|---|---:|---:|
|k quadrature refinement|0.0000298%|0.0000483%|
|Time quadrature refinement|0.0000203%|0.0000365%|
|CAMB boost/hierarchy2→4|0.001363%|0.001673%|
|Cutoff integration cross-check / baseline power|0.0000477%|0.0000109%|

Cutoff boundaries are explicitly inserted. Shape-preserving cumulative
integration is compared with direct Simpson integration; fractions remain
bounded and decrease monotonically with increasing box size. CAMB accuracy
was checked over the expanded band before accepting this assessment.

## Gaussian ensemble control

For an isotropic Gaussian sky, (2ell+1)C_hat/C follows chi-square_(2ell+1).
Fixed seed20261217;32768 realizations; ell2..30. The measured mean and variance
are within3.989 and1.685 analytic standard errors, respectively, under the
frozen5-standard-error bound. Variance uncertainty uses the exact fourth
central moment, not a fitted error bar. No random-seed rerolling.

Single-sky fractional standard deviation is sqrt(2/(2ell+1)):63.25% at ell2,
18.11% at ell30. A5% standard error on the ensemble mean requires160 independent
Gaussian skies at ell2 and14 at ell30. This is an analytic sampling control,
not an N-body seed campaign or a nonlinear covariance validation.

## Evidence, failures and cost

Authoritative files: `assessment.json`, `ensemble-metrics.json`,
`transfers-{fine,coarse}.npz`, per-window integrands/spectra/errors,
`ensemble.npz`, exact CAMB parameters and frozen plan. All three plots
(`missing-power.png`, `assessment-validation.png`, `ensemble.png`) inspected.
Accepted run57.61s, peakRSS993.06MiB, below15min/2GiB. No new N-body campaign.

Two harness failures are retained: a pre-execution syntax error in
`validation/volume-preflight-20261217`, then a NumPy-boolean JSON serialization
failure after calculations in `validation/volume-assessment-20261217-failed-report`.
Neither changed physics or tolerances. The corrected run used a fresh folder,
identical parameters/seed, and completed the full report/resource checks.

Reproduce with optional CAMB2.0.5 environment:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=4 \
python tests/validate-isw-volume.py --root FRESH_ROOT --projection GATE6E_ROOT
```

## Release-scope decision and next step

The source, ordinary-PM state adapter and bounded offline ray workflow have
independent theory/numerical validation in documented ranges. Prepare these as
**experimental APIs/reference workflow**, after final API/diff/license/build/
regression review and observed remote-CI checks where authentication permits.
Do not present the contribution as production cosmological ISW/RS maps.

The larger box/resolution/seed campaign, production ray distribution/streaming,
and modified-FastPM/COLA adapter validation remain open. The5% volume/ensemble
estimates guide that future campaign; they do not replace it. No draft PR or
release is automatically proof of the entire scientific project's completion.

The distinction is consistent with published discussions of finite-volume
ISW deficits and large-volume ray tracing: [Cai et al.2010](https://academic.oup.com/mnras/article/407/1/201/984596)
and [DEUS-FUR study](https://arxiv.org/abs/1910.03340). No published image was
used as a percent-level numerical acceptance reference.
