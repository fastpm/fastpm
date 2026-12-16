# Gate 5a results — finite-mode linear skies

2026-12-17, batch 06. **PASS within the finite-field control scope.** This is not a cosmological ensemble or an external nonlinear benchmark.

## What was tested

Twelve fixed density modes, fixed seed 20261217, flat radiation-free LCDM (Omega_m=0.3, h=0.7), source windows a=0.5..1 and a=0.7..1. A 128³ source mesh, 64 source-time intervals and 256×512 angular quadrature directions form the final control. The C path includes the FastPM FFT, linear source, distributed spatial sampler and time/radial integration. A density tracer samples the real grid at a=0.75.

Independent SciPy growth and distances feed the exact plane-wave spherical-Bessel expansion. Reference maps and harmonics independently close, and radial reference quadrature is refined. No Limber approximation. Outputs are dimensionless DeltaT/T and density contrast; no temperature conversion or optical-depth attenuation.

The ISW auto-spectrum is tested over ell 2..12, density and cross over ell 2..8. Density powers at ell 9..12 fall below the predeclared 1e-8 reference-power floor; their measured values remain in arrays and plots, but are not certified by relative-error tests.

## Results

Values below are dimensionless fractions unless the row names seconds or bytes. Bounds were held fixed.

| Check | Measured values | Bound | Result |
|---|---|---|---|
| window 0.5 spectral accuracy | 0.00342437, 0.00329812, 0.00235169 | 0.05 | PASS |
| window 0.5 map/harmonic RMS | 0.000375873, 0.000828801, 0.00066558, 0.000850023 | 0.01 | PASS |
| window 0.5 independent reference | 5.32588e-14, 6.29544e-14 | 0.001 | PASS |
| window 0.5 angular refinement | 8.38781e-05, 0.000446584, 0.000499459 | 0.001 | PASS |
| window 0.7 spectral accuracy | 0.00510282, 0.00329812, 0.00393142 | 0.05 | PASS |
| window 0.7 map/harmonic RMS | 0.000368098, 0.000828801, 0.000783208, 0.000850023 | 0.01 | PASS |
| window 0.7 independent reference | 4.59028e-14, 1.33505e-13 | 0.001 | PASS |
| window 0.7 angular refinement | 0.000240214, 0.000446584, 0.000434555 | 0.001 | PASS |
| mesh | 0.0144915, 0.00887424, 0.01872 | 0.02 | PASS |
| mesh at final angular resolution | 0.0116518, 0.0140021, 0.00683759 | 0.02 | PASS |
| time | 0.000560542, 0, 0.000112667 | 0.02 | PASS |
| radial | 0.000176708, 0, 8.60883e-06 | 0.02 | PASS |
| equivalent periodic embedding | 1.86642e-06, 0, 1.03329e-07 | 1e-05 | PASS |
| MPI 2: maps | 1.32055e-17, 1.48932e-17 | 1e-05 | PASS |
| MPI 2: alm | 1.84294e-17, 1.44091e-17 | 1e-05 | PASS |
| MPI 4: maps | 1.72437e-17, 1.86044e-17 | 1e-05 | PASS |
| MPI 4: alm | 2.03772e-17, 2.00299e-17 | 1e-05 | PASS |
| 15 original ISW maps exactly preserved | 0 | 1 | PASS |
| simulation seconds | 226.831 | 3600 | PASS |
| peak summed MPI RSS bytes | 3.65564e+08 | 2.14748e+09 | PASS |
| evidence bytes | 1.37416e+08 | 1.07374e+09 | PASS |

The box control doubles box and integer wave numbers, preserves physical observer coordinates, and doubles mesh size. It tests equivalent periodic geometry; it does **not** test missing long modes or cosmological volume convergence.

## Failures and correction retained

- The first independent harmonic reference overwrote instead of accumulating successive modes. The direct analytic map exposed that reference bug; corrected accumulation restored closure. Original pilot and source snapshot remain in `validation/gate5-20261217/pilot-n32-t16-a16`.
- The corrected coarse pilot failed scientific accuracy. Angular grids 32→48, 48→64 and 64→128 failed the stricter 0.1% convergence target. Refinement to 192→256 passed without changing the ell range, floor or bounds.
- The original density tracer unnecessarily used a float FFT round trip. It failed the strict equivalent-box spectrum bound (1.796e-5 > 1e-5). Keeping the existing real density grid removed that avoidable operation; density-box spectra now agree exactly. Every rerun requires the ISW source map to remain bit-for-bit identical. Original full-matrix failure remains in `validation/gate5-20261217/batch-metrics-before-density-fix.json`.
- Corrected runs reuse byte-identical independent references; `reference_provenance` identifies each original. This is reference reuse, not an independent second reference computation.

## Evidence and reproduction

Authoritative matrix: `validation/gate5a-final-20261217/`. Original failures and first matrix: `validation/gate5-20261217/`. Both are retained. Each run has fixture, configuration, command, raw maps, reference/measured harmonics and spectra, metrics, timing/RSS, logs and source snapshots.

From the checkout, build `make -C tests testiswsky`. Reproduce individual rows with `tests/validate-isw-sky.py` using parameters in the saved config and a fresh directory. Then run:

```sh
python tests/validate-isw-sky-batch.py --root ../validation/gate5a-final-20261217
python tests/plot-isw-sky.py --root ../validation/gate5a-final-20261217
```

Figures: `sky-maps.png`, `density-maps.png`, `sky-spectra.png`, `sky-validation.png`. The maps use a rectangular display of Gauss–Legendre samples, not HEALPix.

## Review and next step

The source → rays → finite-sky chain passes this control. The scientific plan remains sound; gate 5 is explicitly split into finite-field harmonics (5a) and an independent CAMB linear reference (5b). Next execute the frozen `isw-batch-5b-plan.md`: matched potential/source units first, then band-limited auto/cross spectra and reference refinements. No production sky-map, all-scale nonlinear RS, full upstream regression, remote CI or PR claim follows from this gate. The legacy density-shell map option stays disabled.
