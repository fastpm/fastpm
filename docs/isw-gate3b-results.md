# Gate 3b results — Fourier density/momentum source

2026-12-16 (Asia/Tokyo), batch 03. Authorized by user “go”. **PASS within manufactured-field and linear-limit scope.** The overall source → rays → spectra → external comparison plan remains sound. Next: gate 3c, requiring a separate reviewed proposal and go.

## Implementation and physical contract

`fastpm_isw_momentum_source` in `libfastpm/isw.c`, declared in `api/fastpm/isw.h`, accepts Fourier density contrast and three synchronized momentum fields p=(1+delta)v. Physical peculiar v is in km/s; x in Mpc/h; k in h/Mpc. It returns the dimensionless Eulerian source per ln(a):

```text
S(k) = 3 Omega_m [delta(k) + i k_d·p(k)/(a H)] / (a R_H² k²)
H = 100 E(a) km/s/(Mpc/h); R_H = 2997.92458 Mpc/h
S = 2 partial(Phi/c²)/partial ln(a)
```

Continuum k² is retained. Each differentiated component k_d is zero on its own Nyquist plane; k=0 source is exactly zero. This is a real-grid derivative convention, not physical accuracy at Nyquist. No CIC deconvolution, temperature conversion or ray quadrature is included. Initial cosmologies are flat radiation-free LCDM/EdS without massive neutrinos.

Output must not overlap any input. Inputs remain byte-identical. Invalid values, aliasing and unsupported cosmology return a collective error before output writes, on a valid PM communicator. All ranks must call with consistent scale factor and cosmology; this API does not validate cross-rank parameter equality. Invalid-on-one-rank tests check collective rejection.

The shared `fastpm_apply_diff_transfer` was not modified. Audit found that its Nyquist-zero assignment is overwritten by a following unconditional block, and its condition does not implement a per-axis Nyquist plane. The new ISW kernel implements and independently tests its own explicit rule. No impact on existing gravity simulations has been established by this audit.

## Frozen validation and measured outcomes

Evidence: `validation/gate3b-20261216/` relative to the project root. Original approved criteria are preserved in `approved-plan.md`. Final suite: **774 cases**, 16³/32³ meshes, L=400 Mpc/h, a=0.1/0.5/1, MPI 1/2/4. Includes density-only, momentum-only, combined and transverse waves, oblique and harmonic modes, constants, zero fields, Nyquist/mixed-Nyquist modes, LCDM linear limit and EdS cancellation.

Independent references: analytic double-precision Fourier waves; full NumPy FFT of float-rounded fields; independent SciPy DOP853 growth ODE for linear momentum. These do not call FastPM source/transfer/growth helpers. The existing C linear-source helper is an additional regression comparison, not the independent reference.

B=max|S_density|+max|S_momentum| is frozen per fixture before C execution. All scaled residuals use B, including cancellation; zero/constant sources must be exactly zero. The frozen bound is 64 FLT_EPSILON = 7.6294e-6 times B.

| Measurement | Maximum | Acceptance |
|---|---:|---:|
| Analytic real-source residual / B | 3.07384e-7 | 7.6294e-6 |
| Independent NumPy real-source residual / B | 3.42546e-7 | 7.6294e-6 |
| NumPy Fourier residual / B | 6.13057e-8 | 7.6294e-6 |
| FFT round-trip residual / B | 9.05612e-8 | 7.6294e-6 |
| Nonzero LCDM linear relative error | 0.0101589% | 1% |
| EdS cancellation residual / B | 7.01206e-8 | 7.6294e-6 |
| Nyquist convention residual / B | 3.07384e-7 | 7.6294e-6 |
| Stored Hermitian discrepancy | exactly 0 | scaled bound |
| Full gathered real-source cross-rank discrepancy | exactly 0 | scaled bound |

Zero mode, constant/zero fields and pure axis Nyquist momentum sources are exactly zero. Input preservation and collective error tests pass. Exact rank agreement applies to these manufactured fixtures, not arbitrary evolved fields.

Earlier growth and linear-source regressions pass (linear mesh residual 2.38776e-7). Gate-3a regression passes: independent state/CIC controls and **18 exact paired evolution comparisons**. Full upstream regression and remote CI remain unrun.

## Plots and interpretation

- `final/source-phase.png`: analytic and measured combined oblique source plus residual/B; checks sign, phase and normalization.
- `final/linear-limit.png`: density k^-2 scaling, nonzero LCDM linear error and EdS cancellation with bounds.
- `final/nyquist-mpi.png`: resolved physical modes separately from discrete Nyquist convention; Hermitian and full-field rank comparisons.

The kernel alone passes. Particle assignment windows, aliasing, evolved continuity, fixed-grid finite differences and convergence under time/mesh/particle refinement remain unvalidated. No photon integration, ISW spectrum or external simulation comparison is claimed.

## Failures, cost and reproducibility

Initial pilot C cases completed, but Python JSON serialization failed on a NumPy float32 tolerance. Converted the reporting scalar to a Python float; retained `pilot/` and `pilot.log`. Repaired pilot and final suite pass. No scientific tolerance was relaxed.

Final source suite took 12.44 s, with peak sum of per-rank process RSS 103,034,880 bytes (98.26 MiB). Gate-3a regression took 7.06 s. These exclude coding, build and plotting; they are local diagnostic costs, not production forecasts. Configured ceilings: 4 ranks, 30 min aggregate experiments, 2 GiB aggregate memory and 500 MiB evidence. Final evidence stores frozen fixtures/B, exact arrays in compressed NPZ, commands, package versions, revision, dirty diff and source snapshots. Build logs and the pre-batch diff are retained.

From `fastpm/`, after preparing the existing compiler/MPI environment and building:

```sh
python tests/validate-isw-source.py --mpiexec "$PWD/.conda-fastpm/bin/mpiexec" --output ../validation/gate3b-reproduce
python tests/plot-isw-source.py ../validation/gate3b-reproduce
python tests/validate-isw.py --mpiexec "$PWD/.conda-fastpm/bin/mpiexec" --output ../validation/linear-reproduce
python tests/validate-isw-state-batch.py --mpiexec "$PWD/.conda-fastpm/bin/mpiexec" --output ../validation/state-reproduce
```

Use fresh output directories and NumPy/SciPy/Matplotlib versions recorded in the evidence. See the runner help for bounded pilot options.

## Next proposed work: gate 3c

Review and freeze a small fixed-seed ordinary-PM LCDM experiment. Connect synchronized painted fields to this kernel and independently compare S with centered differences of Phi/c² on the **same fixed Eulerian mesh**. Separate temporal, mesh and particle refinement; establish a resolved k range before any ray work. Plot source auto/cross power, mode correlation and residual versus k and refinement. Assignment-window and aliasing policy must be explicit. Record finite-difference spacing, solver steps, initial spectrum/seed, cosmology and resource caps before go; do not infer nonlinear tolerance from float-level manufactured tests. Stage 3c has not started.
