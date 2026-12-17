# Draft PR preparation

**17 December 2026 · Batch 16**  [Draft PR #128](https://github.com/fastpm/fastpm/pull/128) is open. [All five fork CI jobs](https://github.com/liuxx479/fastpm/actions/runs/49951546399) passed on a0eaa7ec. The deck now includes pages 113–115. See the project archive at validation/ci-portability-20261217/review.md. Earlier release and approval statements below describe the pre-submission checkpoint.

Title: Add experimental ISW source and offline ray-integration APIs

## Problem and resulting behavior

The existing density-weighted lightcone prototype lacks spatial Poisson inversion
and cannot represent a physical ISW temperature map. Keep that CLI option disabled.
Add an Eulerian density/momentum source, an ordinary-PM scratch-state adapter,
periodic ray integration and a strict offline executable producing dimensionless
DeltaT/T with explicit source, observer, cosmology and quadrature provenance.

Source and ray APIs preserve their input arrays; the state adapter leaves the
live solver unchanged. The offline format checks sizes, checksums, finite data
and units, and publishes a completed output atomically without overwriting an
existing result. The original three ISW commits remain in the branch history.

## Validation and reproducibility

- Independent growth, manufactured Fourier/linear/EdS, Nyquist, state/CIC,
  noninterference, sampler and ray-refinement controls; MPI1/2/4.
- Pinned CAMB2.0.5 matched late-time linear spectra: maximum ISW discrepancy
  0.172%, with reference refinement checked separately.
- Pinned gevolution1.2 Newtonian particle trajectories, calibrated against
  linear theory and an exact nonlinear plane. A separate3D fixture yields
  0.0286% source-band error and0.181% shell-power error after refinement.
- Its matched finite-band nonlinear sky gives0.0589% map RMS error,
  0.676% auto-spectrum and0.308% normalized density-cross error, ell2..30.
  Independent direct-ray/Bessel closure and spatial/radial/angular/MPI controls pass.
- The finite-k volume assessment and Gaussian sample-variance controls quantify
  why this is not a production cosmological-sky validation.
- All11 active upstream shell suites pass locally. Expanded ISW CI-equivalent
  controls pass:258 manufactured source cases,60 sampler groups,2688 ray results,
  six signed/null offline integrals and29 invalid-input/path controls. Basic ISW
  and invalid-state tests pass on1/4 ranks. Linux CI subsequently passed on a0eaa7ec.

Start with [the API guide](isw-api.md), [runnable example](isw-offline.md),
[validation index](isw-validation.md), and [selected plots](isw-evidence/README.md).
After building, `python tests/run-isw-ci.py --mpiexec mpiexec --output FRESH_DIR`
runs the bounded independent controls without CAMB/gevolution or archived data.
The scientific reports retain frozen tolerances, failed coarse/reference runs,
exact configurations, commands, numerical costs and reference revisions.

## Deliberate experimental limits

The full source supports flat radiation-free LCDM/EdS without massive neutrinos;
the state adapter is ordinary PM only. The offline reference fixesOmega_m=.3,
h=.7, uses periodic trilinear/linear-ln(a) interpolation and replicated query lists.
The nonlinear control is16 modes at k<=.03141593h/Mpc in a deterministic400Mpc/h
box over five epochs near a=.7; it is not an N-body cosmological ensemble.
No HEALPix producer, simulation streaming, scalable ray distribution,
modified-FastPM/COLA adapter, optical-depth weighting or full CMB spectrum is claimed.
Production volume/resolution/seed campaigns remain open. Optional external
reference codes are neither vendored nor runtime dependencies.

## Release status

The [submitted draft](https://github.com/fastpm/fastpm/pull/128) supersedes this preparation text. See the [Linux validation record](isw-gate7-results.md).
