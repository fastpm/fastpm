# ISW validation index — 2026-12-17

The experimental source, ordinary-PM state and offline ray APIs pass independent
controls through bounded nonlinear projection. This is not validation of general
cosmological nonlinear skies. Published-map datasets have not been compared;
the independent numerical control uses pinned gevolution particle trajectories.
Production volume/resolution/ensemble, streaming and modified-FastPM/COLA remain open.

Start with the [offline runnable example](isw-offline.md),
[API integration guide](isw-api.md), [project plan](isw-project-plan.md), and
[latest scope assessment](isw-gate6f-results.md). [Batch15 local contribution review](isw-gate7-results.md) passes;
[Linux CI passed](https://github.com/liuxx479/fastpm/actions/runs/49951546399) before [draft PR #128](https://github.com/fastpm/fastpm/pull/128) opened. See [measured costs](isw-evidence/README.md#ray-test-costs).

The dated entries below retain what was known at each batch. Their historical
“next” or “open” statements are not the current status; later entries supersede
them without erasing original failures or changing their acceptance thresholds.

## Batch history: batch14 / gate6f

[Volume/ensemble assessment](isw-gate6f-results.md) passes12 numerical/statistical/resource checks. Missing-mode and sample-variance limits support explicit experimental release scope; production cosmological maps remain unvalidated.

## Batch history: batch13 / gate6e

Bounded independent nonlinear projection PASS. See [results](isw-gate6e-results.md): map0.0589%, auto0.676%, normalized cross0.308%; all planned refinements pass. No cosmological ensemble/production-map claim.

## Batch history: batch12 / gate6d

Fixed-band independent3D source comparison PASS. See [results](isw-gate6d-results.md):0.0286% source band error,0.181% shell-power error; separate particle/mesh/time/MPI checks pass. No general nonlinear sky/ensemble claim.


## Batch history: gate6c / matched nonlinear plane source

Full source passes in the fixed m=1,2 band near a=.7:0.516% vs exact theory,0.187% vs independent external particle-potential derivative. Separated mesh/particle/time and MPI1/2/4 controls pass. Original grid-reference and coarse32³ source/refinement failures remain failed; no arbitrary-grid or3D/sky claim. See [batch11](isw-gate6c-results.md).

## Previous batch: gate6b / independent reference calibration

Unmodified gevolution MPI4 (2×2) passes the frozen linear theory, Poisson, mass, symmetry, mesh and time controls. Finest density/velocity/potential errors are0.0101%/0.00340%/0.0417%; largest time-refinement change0.00674%. Native snapshot clocks and half-step velocities are explicitly converted. MPI1 self-send failures and an unaccepted external repair are retained; external MPI1/2 are not validated. See [batch10](isw-gate6b-results.md). No nonlinear source/sky pass is implied.

## Previous batch: gate6a / local release audit

All11 active upstream shell suites pass unchanged assertions locally. Four invalid-state rejection cases were reproduced and fixed; MPI1/2/4 and full state/noninterference controls pass, with exact preservation of scientific outputs. External nonlinear fixture/campaign and remote CI remain open. See [batch09](isw-gate6a-results.md). This is not a gate6 scientific pass.

## Previous batch: gate5c

The bounded offline reference workflow passes both analytic windows, MPI/angular controls and prior regressions. See [batch08 results](isw-gate5c-results.md) and [runnable example](isw-offline.md). Gates5a/5b also pass their finite-mode/CAMB linear scopes. External nonlinear, full release and PR prerequisites remain open.

## Previous batch: gate4

Analytic source sampling and ray integration pass, including60 sampler groups and2688 ray results; max final nonzero error0.0263%. Prior scientific regressions pass. See [batch05 results](isw-gate4-results.md). Next: matched linear sky spectra; no cosmological or external numerical agreement claimed yet.

## Previous batch: gate3c

22 evolved-source accuracy/refinement checks pass within a narrow range: ordinary PM, two diagnostic amplitudes, a=0.7, 0<k<=0.0314159 h/Mpc. Coarse-mesh and temporal failures retained. See [batch04 evidence and limitations](isw-gate3c-results.md). Next is analytic ray integration, under standing user authorization.

## Previous batch: gate 3b

Batch 03 passes 774 manufactured Fourier density/momentum cases and the linear limit. Analytic residual/B 3.07e-7; LCDM relative error 0.0102%. Previous-stage regressions pass, including 18 exact evolution comparisons. See [results, plots, failures and next proposal](isw-gate3b-results.md). Evolved fields and sky products remain unvalidated.

## Previous batch: gate 3a

Ordinary-PM synchronization, CIC density/momentum normalization and solver
noninterference passed on 1/2/4 ranks. See [batch-02 results](isw-gate3a-results.md).
The original checkpoint below is retained as batch-01 history. Next is the
Fourier density/momentum kernel (3b); nonlinear source/sky claims remain pending.

## Implemented and measured (batch 01)

- Full local build succeeds after repairing ignored Makefile.local: exported
  MPICH_CC rather than embedding an assignment in CC, and explicit non-OpenMP
  CFLAGS for dependency builds. This uses the existing x86_64 MPI/GSL environment
  on Apple Silicon, clang, -O0 -g, and FastPM's default float FFT fields.
- Existing cosmology executable exits successfully. It generates a table; its
  exit code alone is not a precision validation of all cosmologies.
- A 16^3-particle, 16^3-force-mesh, 400 Mpc/h, three-time-step CLI smoke run
  completes and writes a snapshot. This is a smoke test, not a converged result
  or the full upstream regression suite.
- The C growth coefficients agree with an independent SciPy DOP853 growth ODE
  at 101 scale factors from 0.05 to 1 for EdS and Omega_m=0.3 flat LCDM.
  Maximum relative D/a discrepancy: 5.39e-12; maximum absolute derivative
  discrepancy: 1.61e-11. The EdS null threshold normalization correction and
  the initial failing run are documented in the implementation plan.
- `fastpm_isw_linear_source` converts current Fourier density contrast into
  S=2 d(Phi/c^2)/dln(a), using continuum Poisson inversion and HubbleDistance^-2.
  It leaves the particle solver unchanged and does not write temperature maps.
- Real FFT/inverse FFT tests use a constant plus cosine and sine waves on a
  16^3 mesh in a 400 Mpc/h box at a=0.7, Omega_m=0.3. They cover all axes,
  oblique (1,2,3), harmonics 2 and 4, Nyquist 8, uniform density, and in-place
  operation. Analytic amplitudes use an independent finite difference of D/a.
  Maximum pointwise error divided by wave amplitude is 2.39e-7 against a 2e-6
  tolerance (float fields and float wave-number tables). Uniform source and
  in-place differences are exactly zero. Maximum-error metrics match exactly
  across 1, 2 and 4 MPI ranks. This is not a bitwise comparison of every field
  element across ranks.
- The existing `lc_usmesh_isw=true` CLI option now fails before simulation with
  an explanation. Its old density-only formula lacked spatial Poisson inversion
  and distance normalization. The failure path was exercised. Legacy library
  map functions remain for source compatibility and are explicitly unvalidated.
- CI now runs testisw on one and four ranks. Remote CI has not yet been run.

## Reproduce

From the FastPM checkout, using a working MPI/GSL compiler configuration:

```sh
make -j2
python -m venv /tmp/fastpm-isw-validation-env
/tmp/fastpm-isw-validation-env/bin/pip install numpy scipy matplotlib
/tmp/fastpm-isw-validation-env/bin/python tests/validate-isw.py \
  --mpiexec "$PWD/.conda-fastpm/bin/mpiexec" \
  --output ../validation/reproduced
```

On other installations replace the mpiexec path with the installed MPI launcher.
The Python runner assumes the C binary has been built; it stops on subprocess
or numerical failures and saves provenance and package versions. The output has
`gate1/growth-validation.png`, `gate2/mesh-validation.png`, CSV measurements,
JSON metrics, MPI logs, and `provenance.json`. Initial build, final build, smoke
run and rejected-map logs are retained under the workspace `validation` folder.
Plots have been visually inspected.

## Remaining gates

The next implementation is synchronized density and mass-weighted momentum
painting, with the Eulerian potential derivative checked against independently
finite-differenced fixed-grid snapshots. Do not substitute particle-following
potential differences. Then validate ray integration with manufactured fields,
cosmological angular spectra with a matched linear calculation, and independent
published numerical results. Only then enable a physical map output and prepare
the upstream draft PR. Larger runs require a resource estimate; no cluster jobs
or paid compute have been launched.

There is currently no validated nonlinear ISW/RS source, observer/lightcone
integrator, angular-spectrum validation, external simulation comparison, or
performance assessment. The legacy map's physical validation is failed, not
waived by the new linear-source tests.

### Next-stage integration audit

`solver.c` uses staggered kick/drift states: at a force evaluation the position
and velocity clocks need not agree. `factors.c` updates `meta.a_x` and
`meta.a_v` separately. A force-event callback must therefore not blindly paint
stored velocities as momentum at `event->a_f`. The snapshot interpolation code
can synchronize both clocks but also converts velocities from internal
`a^2 dx/dt/H0` to km/s; the implementation must choose and test one contract.
`fastpm_paint` already mass-weights a requested velocity component and exchanges
ghosts, so its result still needs division by the mean mass per mesh cell.
These are code-audit findings, not completed nonlinear-source validation.

## 2026-12-17 batch 06 — finite-mode sky control

Gate 5a passes within its frozen scope. See [full metrics, failures and reproduction](isw-gate5a-results.md). Authoritative corrected evidence is `validation/gate5a-final-20261217`; original failures remain in `validation/gate5-20261217`. Exact Bessel harmonics and direct analytic maps independently close. Final angular refinement, two windows, mesh/time/radial refinement, MPI and equivalent-box checks pass. This does not certify a cosmological ensemble or nonlinear external comparison. Next: gate 5b.

## 2026-12-17 batch 07 — independent CAMB control

Gate 5b passes 18 checks. See [full results and preserved failures](isw-gate5b-results.md). CAMB 2.0.5 vs FastPM: potential 0.0812%, source 0.6005%, ISW auto spectrum 0.172% maximum discrepancy in the declared range. Band-limited, linear, unattenuated late-time integral only; no total TT, nonlinear external simulation or volume-convergence claim. Next is the explicit offline/reference workflow (5c), then external nonlinear/release gates.

## 2026-12-17 batch08: offline workflow

Gate5c passes in scope. Both analytic windows, in-memory agreement, MPI1/2/4, angular convergence, source preservation,29 parser/output controls and prior regressions pass. See [full evidence](isw-gate5c-results.md) and [runnable example](isw-offline.md). No external nonlinear or release/PR pass is implied.
