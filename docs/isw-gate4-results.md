# Gate4 — analytic ray integration results

2026-12-17, batch05. **PASS for analytic sampler and segment-integration controls.** Prior growth, linear-source,774 manufactured momentum-source cases and ordinary-PM state/CIC/noninterference regressions pass. Gate3c's evolved-source scale/redshift limitations remain unchanged. No cosmological sky-spectrum or external simulation result has passed yet.

## Added interfaces and contract

`libfastpm/isw-ray.c` provides two native C/MPI APIs declared in `api/fastpm/isw.h`:

- `fastpm_isw_sample_source`: trilinear sampling of a real distributed PM field at comoving positions, with periodic wrapping. No global mesh gather; rank-local corner contributions are reduced into replicated double outputs.
- `fastpm_isw_ray_segment`: one dimensionless contribution integral S dln(a), using two source-time meshes, linear interpolation in ln(a), supplied observer/unit directions and distance samples, and composite trapezoidal integration. The caller accumulates disjoint segments and supplies consistent cosmology/time/distance metadata. No Tcmb multiplication.

Both are collective, read-only on inputs and leave output unchanged on rejection. Output/input overlap is rejected. Counts must agree across ranks and are checked; equality of query coordinates/metadata is a documented caller precondition. Field/coordinate finiteness, time ordering/bracketing, nonincreasing nonnegative distances, unit directions and bounds are checked. Caps:1,048,576 query points/rays per call,2–4097 quadrature nodes. Zero query count is a no-op. Source arrays retain normal PM allocation/layout.

This is a correctness-oriented reference API: all ranks receive the same ray list and results. It is not yet an efficient production ray distributor, full-sky pixelization or CLI map writer. Refining quadrature cannot repair coarse source-time sampling; those errors are tested separately.

## Frozen criteria and evidence

Frozen scope: `isw-batch-4-plan.md`; evidence: `validation/gate4-20261217/`. Mesh16/32/64/128, MPI1/2/4. Constants, affine within-cell fields, grid nodes, axis/oblique waves, periodic translations, rank-boundary corners, invalid-on-one-rank values and read-only inputs exercise sampling.

Analytic ray cases include exact zero, spatially uniform time-varying source, constant/time-varying source waves, signed and near-zero rays, periodic-boundary crossing, polynomial controls isolating radial quadrature, and nonlinear source-time evolution approximated with successively finer timestamp intervals. Uniform nonzero source is a quadrature test, not a claim of an observable cosmological monopole.14 directions include axes and cube diagonals. SciPy quadrature and closed-form integrals provide independent references.

| Measurement | Result | Bound / expectation |
|---|---:|---|
| Sampler test groups |60 pass| analytic curvature bound plus float roundoff |
| Sampler spatial orders |1.994 axis;1.979 oblique| second order |
| Ray results checked |2688| final-resolution criteria plus MPI/null controls |
| Maximum final nonzero relative error |0.026272%|0.1% |
| Maximum final absolute error / integral scale |0.024640%|0.1% near-zero bound |
| Ray spatial convergence order |1.988| second order |
| Radial quadrature order |2.000| second order |
| Source-time interpolation order |1.999| second order |
| Cross-rank absolute discrepancy |4.44e-16|1e-12 times integral scale |
| Zero source output |exactly0| exactly0 |
| Comoving distance vs independent quadrature |2.73e-12 Mpc/h|1e-7 Mpc/h |

Nonzero relative bounds apply when |integral|>=0.25 max|S| Delta ln(a); near zeros use the absolute integral-scale bound. Coarser resolutions are retained for convergence, not asserted to meet the final0.1% bound. Final tests also reject invalid direction, timestamp, distance, source NaN, count mismatch and overlap without writing output. Validation scripts assert success before any dependent scientific work.

Final ray suite14.29s; peak summed rank RSS88,604,672bytes (~84.5MiB). Sampler suite about3s. These do not predict large-map performance. Full local build passes with pre-existing unrelated warnings; full upstream regression and remote CI remain pending.

## Plots and reproduction

- `ray-convergence.png`: independently isolated spatial, radial and source-time second-order convergence.
- `ray-validation.png`: recovered/analytic ray values, near-zero absolute residuals, exact zero statement and MPI differences.
- `sampler-final/summary.json`, `rays-final/summary.json`, complete per-case metrics and logs preserve measured results. Initial passing runs precede strengthened error-path tests; final runs are authoritative.

From `fastpm/` in the recorded validation environment:

```sh
make -j2
python tests/validate-isw-sampler.py --output ../validation/sampler-reproduce --mpiexec "$PWD/.conda-fastpm/bin/mpiexec"
python tests/validate-isw-rays.py --output ../validation/rays-reproduce --mpiexec "$PWD/.conda-fastpm/bin/mpiexec"
```

Use fresh directories. Archive revision, dirty diff, untracked source files, package versions and MPI commands. Plot runner expects the recorded batch folder names.

## Next: matched linear sky statistics

Gate5 will first compare a small-amplitude LCDM finite-mode sky to an independent exact spherical-Bessel/harmonic prediction using the same modes and late-time window. This avoids pretending a small periodic volume is a statistically converged cosmological ensemble. Refine source times, ray quadrature, mesh and angular sampling; apply the planned5% spectral bound only to resolved multipoles. Validate ISW auto and density cross spectra, with absolute treatment near cross-spectrum zeros. CAMB2.0.5 is now installed in the temporary validation environment as an optional external linear reference, but no CAMB numerical comparison has run or passed. Its physical assumptions and units must be matched explicitly. Full nonlinear external comparison remains a later gate.
