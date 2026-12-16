# Gate 5b results — independent CAMB linear comparison

2026-12-17, batch 07. **PASS: 18 checks within the matched linear, finite-band scope.**

## Observable and independent reference

CAMB 2.0.5 evolves Weyl potential and total matter density for unit primordial curvature. Divide its Weyl output by physical q² to obtain the dimensionless mean metric potential. The FastPM C diagnostic supplies its radiation-free growth, potential/source coefficients and distances; normalize to CAMB's present-day density transfer. The Fourier/ray/map components were separately validated in gate 5a. This batch tests linear transfer coefficients and their exact Bessel projections, not a new cosmological N-body map ensemble.

Shared matter parameters: Omega_m=.3, Omega_b=.05, h=.7, no massive neutrinos. CAMB retains Tcmb=2.7255 K and N_eff=3.044; FastPM uses the declared radiation-free approximation. The reported source difference combines that approximation and numerical differentiation effects; it is not attributed solely to radiation.

Compute the **unattenuated late-time gravitational integral** for a≥.5 and a≥.7. No visibility/optical-depth weighting, early ISW or total CMB TT. Use As=2.1e-9, ns=.965, pivot=.05/Mpc and the explicit common band k=.0003.. .05 h/Mpc. Exact spherical-Bessel projections cover ell 2..30. The density cross tracer is a thin a=.75 shell. All powers are dimensionless; no Tcmb conversion.

## Measured outcome

Maximum potential discrepancy 0.0812%; source 0.6005% (both <2%); distance 0.00917% (<0.2%). Maximum ISW auto-spectrum discrepancy is 0.172% (<5%). The largest final k-quadrature change is 0.0667% (<0.2%). All time and CAMB-backend refinements also pass.

Values below are fractions unless explicitly named seconds/bytes.

| Check | Measured values | Bound | Result |
|---|---|---|---|
| Potential and source normalization | 0.000811843, 0.00600497 | 0.02 | PASS |
| Distance approximation | 9.1647e-05 | 0.002 | PASS |
| Derivative methods | 0.000536122 | 0.002 | PASS |
| 0.5: matched spectrum | 0.00171931, 0.000105568, 8.0088e-05 | 0.05 | PASS |
| 0.5: k quadrature | 6.56675e-06, 0.000666871, 7.85744e-05 | 0.002 | PASS |
| 0.5: time quadrature | 2.26851e-07, 8.39792e-09, 2.11864e-07 | 0.002 | PASS |
| 0.7: matched spectrum | 0.000529752, 0.000105568, 0.000181311 | 0.05 | PASS |
| 0.7: k quadrature | 7.1456e-06, 0.000666871, 6.0287e-05 | 0.002 | PASS |
| 0.7: time quadrature | 6.18816e-07, 8.39792e-09, 1.6464e-07 | 0.002 | PASS |
| 0.5: CAMB hierarchy 1→2 | 0.000171138, 8.77757e-05, 6.64453e-05 | 0.002 | PASS |
| 0.5: CAMB hierarchy 2→4 | 9.72634e-06, 4.23461e-06, 4.14372e-06 | 0.002 | PASS |
| 0.5: CAMB accuracy 2→4 | 4.61193e-06, 5.01527e-06, 7.70725e-06 | 0.002 | PASS |
| 0.7: CAMB hierarchy 1→2 | 0.000203638, 8.77757e-05, 0.000123963 | 0.002 | PASS |
| 0.7: CAMB hierarchy 2→4 | 1.15235e-05, 4.23461e-06, 7.48341e-06 | 0.002 | PASS |
| 0.7: CAMB accuracy 2→4 | 5.17045e-06, 5.01527e-06, 1.71795e-05 | 0.002 | PASS |
| Successful compute seconds | 66.2817 | 1800 | PASS |
| Peak Python/CAMB RSS bytes | 2.82444e+08 | 2.14748e+09 | PASS |
| Evidence bytes | 5.16805e+07 | 1.07374e+09 | PASS |

## Preserved failures and reference refinements

- The first 129→257 k-point comparison failed for the thin-density-shell auto-spectrum (5.77% change). Refine to 513 points; the final 257→513 change passes. No band, ell range or tolerance changed.
- CAMB hierarchy boost 8 aborts at both integration accuracy 2 and 4. Version-specific equations.f90 has max_l_evolve=256; accurate-reionization hierarchy expansion can exceed this. Both aborts, parameters and code snapshots remain in evidence. The first combined failure returned code 1, the second code 138; neither is a numerical result.
- Test the feasible hierarchy sequence 1→2→4 instead, retaining the 0.2% bound on **both** changes. Separately test integration AccuracyBoost 2→4 at hierarchy 4. The largest hierarchy change is 0.0204%; last hierarchy change 0.00116%; integration-accuracy change 0.00172%.
- Time refinement subsamples one saved evolution grid (256→512 intervals); it tests derivative/interpolation/quadrature convergence, not an independent second CAMB evolution. Backend accuracy is independently rerun. Centered finite differences and cubic-spline derivatives agree to 0.0537% away from endpoints (<0.2%).

Successful recorded computation totals 66.3 s; peak Python/CAMB RSS 269.4 MiB. Two brief aborted reference attempts are retained separately and excluded from that successful-compute sum. Evidence is about 50 MiB before final source/plot snapshots.

## Reproduce and inspect

`tests/testiswtransfer.c` outputs C coefficients; `validate-isw-camb.py` saves independent CAMB evolution and checks normalization; `validate-isw-camb-spectra.py` projects both transfer predictions; `validate-isw-camb-batch.py` enforces convergence and accuracy. Use CAMB==2.0.5 and NumPy/SciPy/Matplotlib as optional validation dependencies. Main FastPM runtime has no CAMB dependency.

From the checkout, build `make -C tests testiswtransfer`. Use a fresh output directory and the saved config for each run. For example:

```sh
OMP_NUM_THREADS=4 python tests/validate-isw-camb.py --output ../validation/new-camb/k513-t512-b4h4 --mpiexec "$PWD/.conda-fastpm/bin/mpiexec" --nk 513 --nt 512 --boost 4 --hierarchy 4
python tests/validate-isw-camb-spectra.py --run ../validation/new-camb/k513-t512-b4h4
```

Repeat with boost=2 and hierarchy=1,2,4, naming directories as in the evidence. Then run the batch validator and plotting script against that root. Reproduction requires no custom Fortran compiler. Final arrays and logs are in `validation/gate5b-20261217/`; plots: `camb-source.png`, `camb-spectra.png`, `camb-validation.png`.

## Plan review and next step

The linear pipeline now has finite-field and independent Boltzmann-transfer controls. Insert explicit gate 5c to deliver the previously planned offline/reference workflow: versioned source meshes and ray directions → validated integration → map and metadata. See `isw-batch-5c-plan.md`. This addresses the gap between tested kernels and a reproducible user-facing example. It does not waive gate 6's external nonlinear benchmark or release regression. Historical Cai directory returns 404; MICE record access returns 403 here. No nonlinear external comparison, full upstream regression, remote CI or PR has passed.

References: [CAMB transfer definitions](https://camb.readthedocs.io/en/latest/transfer_variables.html), [2.0.5 evolution source and hierarchy cap](https://raw.githubusercontent.com/cmbant/CAMB/2.0.5/fortran/equations.f90), [CAMB source repository](https://github.com/cmbant/CAMB). Live documentation currently labels 2.0.6; executable, parameters and archived installed Python interface are pinned to 2.0.5. No external runtime source is vendored.
