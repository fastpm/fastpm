# Gate 3a results — 2026-12-16, batch 02

Status: **PASS within ordinary-PM gate-3a scope**, following the user's go.
No gate-3b Fourier momentum kernel, nonlinear convergence, ray integral or sky
map is implemented by this batch. No PR opened. Original roadmap remains sound.

## What changed

- `fastpm_isw_synchronized_state`: creates an owned scratch store, synchronizes
  positions/velocities without stealing live columns, wraps positions, and
  converts internal velocity to physical km/s exactly once. Caller destroys
  the output. Other copied columns are not claimed to be synchronized.
- `fastpm_isw_paint_momentum`: collective CIC painting, normalized by global
  mean mass/cell, returning 1+delta and p=(1+delta)v. Requires wrapped particles
  decomposed for the target PM. Rejects invalid clocks, masses, fields, domain
  ownership and aliased output meshes collectively.
- Ordinary PM only; FASTPM modified stepping, COLA, LPT-only and PGDC paths
  remain unsupported. No production CLI hook or legacy-map enablement.
- Added C state/painting/evolution controls, independent Python references,
  a fail-fast batch runner, source capture and scientific plots.

## Measured validation

| Quantity | Maximum measured | Frozen bound |
|---|---:|---:|
| Periodic position residual / box, zero-force drift | 1.42e-16 | 1e-8 |
| Scaled velocity conversion residual | 3.05e-8 | 8 float eps = 9.54e-7 |
| Scaled density/momentum field residual vs independent CIC | 2.95e-7 | 64 float eps = 7.63e-6 |
| Relative total mass error | 7.71e-10 | 32 float eps = 3.81e-6 |
| Uniform-velocity identity residual | 2.79e-7 | 7.63e-6 |
| Field discrepancy between MPI decompositions | 2.58e-7 | 7.63e-6 |
| Paired observer on/off evolution, all compared fields | exactly 0 | exactly 0 |

State and painting controls pass on 1, 2 and 4 ranks. Zero velocities produce
exactly zero momentum. The adapter preserves all input columns, metadata and
ownership pointers in the tests. Paired runs compare IDs, positions, velocities
and clocks by global ID at six interpolation events per rank count: 18 exact
comparisons, 4096 particles each. This is noninterference evidence, not evidence
that accelerated interpolation is physically converged.

Fixtures: 16^3 particles/cells, box 400 Mpc/h, periodic crossings, unequal
positive masses, uniform/variable/zero velocities. Paired runs: flat radiation-
free Omega_m=0.3, h=0.7, ordinary PM, seed 1234, times [0.1,0.2,0.3]; EH-shaped
initial power with Norm=10000 and Omega_b=0.05 is a deterministic smoke fixture,
not a calibrated cosmological spectrum. Full configuration is in archived C.

Final gate-3a runner: 14.88 seconds elapsed, maximum sum of per-rank process RSS
high-water marks 83,812,352 bytes (79.93 MiB). Summing high-water marks is a
conservative aggregate, not simultaneous RSS sampling. Earlier diagnostic runs
were also short; no cluster or paid compute. Evidence remains below 500 MiB.
The final runner enforces 30 minutes cumulative time, 120 seconds per subprocess,
checks measured peak memory after each run, and archives exact sources before
execution. C tests cap FastPM allocations at 256 MiB per rank; the post-run RSS
check is not an OS-level hard memory limit.

Full local build passes. Existing growth/linear-source regression passes with
unchanged numerical metrics (growth 5.39e-12, source 2.39e-7). Full upstream
regression and remote CI remain pending. Existing unrelated compiler warnings
in store.c, thermalvelocity.c and testrfof.c remain.

## Failures retained and resolved

1. Initial midpoint lookup through the 32-sample drift factor table produced
   position error/box 2.05e-6, failing 1e-8; endpoints passed. The adapter now
   rebuilds local factors at the exact input/output times. The live integrator
   and original tolerance were not changed. This is correct but relatively
   expensive; benchmark/cache coefficients before large production use.
2. The first real callback test rejected four backward factor intervals.
   Interpolation events can drift or kick backward to a requested time. The
   adapter now validates containment irrespective of endpoint order; all six
   callback events then pass. The rejection logs and original drift source are
   retained under `validation/gate3a-20261216/initial/`.
3. Sandboxed MPI initially could not bind its local process-manager port. The
   approved local tests ran with the required execution permission; the launch
   log is retained. This was an environment failure, not a numerical result.

## Reproduce and review

From `fastpm/`, with the working compiler/MPI environment:

```sh
make -j2
python tests/validate-isw-state-batch.py \
  --mpiexec "$PWD/.conda-fastpm/bin/mpiexec" \
  --output ../validation/gate3a-new-run
```

Use the validation Python environment with NumPy/SciPy/Matplotlib installed.
The output directory must not already exist. To regenerate the saved plots:

```sh
python tests/plot-isw-state.py ../validation/gate3a-20261216/final
```

The plot script uses the retained initial failure in the parent `initial/`
folder; it is intended for this comparison bundle. A fresh run can reproduce
metrics without that historical file. Source archive, revision, tracked diff,
package versions and commands are in `validation/gate3a-20261216/final/`.
Growth/linear-source regression is in its sibling `regression/` directory.

Plots: `final/state-validation.png`, `final/painting-slices.png`, and
`final/mpi-noninterference.png`. All figures were visually inspected.

## Review and next bounded proposal

The live solver is preserved and reference fixtures establish the units and
CIC normalization. Remaining design limits are explicit: copying all columns
costs memory; local factor rebuilding costs CPU; the two APIs rely on the
caller to identify physical-velocity scratch data; only ordinary PM is tested.
No change to the overall source → rays → spectra → external validation plan.

Next: **3b, a pure Fourier density/momentum source kernel**. Specify the
continuity sign/unit conversion, matching derivative and inverse-Laplacian
operators, Hermitian/Nyquist policy and zero mode. Test manufactured divergence
and the linear limit before any evolved-field convergence run. Required plots:
phase/sign residuals, source amplitude vs k, linear-limit residual and MPI
comparison. Freeze mode range, precision-derived bounds and local cost in the
next review. Gate 3b awaits a separate go.
