# Gate 3a — synchronized state and momentum-painting contract

Proposed 2026-12-16; subsequently authorized by the user’s “go” and executed.
See [batch-02 results](isw-gate3a-results.md). The earlier request to move to the
next step itself did not authorize implementation. The source → rays → spectra → external
comparison roadmap remains sound; this refines its existing gate 3a.

## Starting evidence

Growth maximum relative discrepancy 5.387e-12; linear-source mesh maximum
error/amplitude 2.388e-7, below 2e-6. Saved gate1/gate2 JSON metrics pass.
Full regression, nonlinear source, rays and external benchmarks remain pending.
The eight permanent overview pages agree with this checkpoint.

## Scope and decisions proposed for approval

1. Build a small scratch-state adapter for one interpolation time. Reuse
   FastPM kick/drift operations with distinct input/output storage, keeping
   original velocities available to drift. Copy required fields and metadata;
   do not perform reversible snapshot mutation on live particle columns.
2. Output x in Mpc/h and physical peculiar v in km/s, converting synchronized
   internal velocity by HubbleConstant/a exactly once. Require both output
   clocks to equal the requested a. Reject times outside the interpolation
   bracket, missing required fields and unsupported modes explicitly.
3. Paint CIC density and three mass-weighted velocity components on scratch
   meshes. Normalize by global total mass / number of cells, yielding
   1+delta and p=(1+delta)v. Include periodic boundaries and unequal masses.
4. Initially validate ordinary PM interpolation; explicitly reject any
   unvalidated COLA/special stepping mode. Extending those modes is a later
   bounded decision. No production CLI/map enablement in this batch.

Likely files: api/fastpm/isw.h, libfastpm/isw.c, tests/testisw.c and a focused
validation script. Add a test-only interpolation callback for state-preservation
checks. Do not change the gravitational integrator or implement the Fourier
momentum source (3b), evolved convergence (3c), rays or external packages.

## Sequential tests and frozen proposed acceptance criteria

Use default float velocity/mesh and double position storage. epsilon_f and
epsilon_d below mean FLT_EPSILON and DBL_EPSILON. These are diagnostic bounds,
not a claimed physical interpolation accuracy. Preserve failures; do not relax
bounds after seeing results without a documented review.

| Test | Independent reference | Pass condition |
|---|---|---|
| Ownership and clocks | Saved copies of all live particle columns, IDs, metadata and ownership pointers | Exact live-state equality before/after each call; output a_x=a_v=requested a exactly; disjoint writable buffers |
| Unit conversion | Direct scalar v_phys=v_internal*HubbleConstant/a in independent double arithmetic, including signed/zero components | max absolute residual / max(1 km/s, max absolute reference velocity) <= 8 epsilon_f |
| Manufactured synchronization | Zero-force constant internal momentum; independent quadrature of dx/da=u/(a^3 E(a)) in ordinary PM; stationary zero case | Periodic position residual / box length <= 1e-8; velocity bound above; stationary case exactly unchanged. Reference quadrature target <=1e-12 in normalized position |
| Painting | Independent double-precision Python CIC deposition of known particle coordinates/masses/velocities | Global relative mass error <=32 epsilon_f; cell density error / max(1,max reference density) <=64 epsilon_f; momentum error / max(1 km/s,max absolute reference momentum) <=64 epsilon_f |
| Uniform velocity identity | p=(1+delta)v0 for deliberately nonuniform density, plus v0=0 | Same cellwise bound as painting; all zero-velocity momentum cells exactly zero |
| MPI decomposition | Gather by global mesh index or particle ID, compare ranks 1/2/4 | Each rank count passes reference tests; cross-rank mesh discrepancy satisfies same 64 epsilon_f bound; do not infer bitwise field equality from summary metrics |
| Observer does not affect evolution | Matched small run with callback disabled/enabled, same executable and rank count | Particle IDs, positions, velocities and clocks exactly equal at each checkpoint; compare fields, not raw padded C structs |

Test isolated conversion first at a=0.1,0.5,1.0. Test interpolation at interval
endpoints and midpoint with deliberately staggered clocks. Use deterministic
16^3 particle/mesh fixtures in a 400 Mpc/h periodic box, including boundary
crossings and a fixture with unequal positive masses. The paired integration
test uses flat Omega_m=0.3, no radiation/neutrinos, seed 1234 and three time
nodes [0.1,0.2,0.3]; freeze the complete config in evidence before execution.
The independent CIC reference must not call FastPM's painter. Tests using
zero force do not validate accelerated trajectories or nonlinear ISW physics.

## Plots, cost and outputs

- State/clock panel: requested versus x/v clocks; unit and position residuals
  versus scale factor, with bounds. Show exact-zero results explicitly.
- Painting panel: reference and recovered density/momentum slice, residual
  slice, global mass error and MPI discrepancy against bounds.
- Noninterference panel/table: maximum position/velocity difference across
  paired run checkpoints, plus exact identity checks.

Proposed local ceiling: 4 MPI ranks, 30 minutes aggregate experiment wall time
(excluding coding/build), 2 GiB aggregate resident memory and 500 MiB evidence.
These are stop limits, not measured cost forecasts. Start at one rank, measure
cost, then run 2/4 ranks within the ceiling. Stop and report if exceeded; no
cluster or paid compute. The small fixtures should be inexpensive, but runtime
is not established until measured on the current toolchain.

Save a fresh validation/gate3a-<timestamp>/ bundle with configs, commands,
revision, dirty diff, untracked source copies, compiler/package versions,
JSON/CSV metrics, MPI logs and PNG plots. Re-run existing growth/linear-source
controls as regression checks once the adapter tests pass. Review ownership,
units, normalization and MPI behavior; update docs and the current session's
slides with a whole-project progress overview. Report 3a pass/fail/incomplete
and propose 3b; do not implement 3b under the same authorization.

## Source audit

Local references: libfastpm/solver.c fastpm_set/unset_species_snapshot;
libfastpm/factors.c fastpm_drift_store and fastpm_kick_store;
libfastpm/store.c fastpm_store_copy; libfastpm/painter.c fastpm_paint;
api/fastpm/store.h (double positions, float velocities, separate clocks).
Snapshot copying/ownership and independent analytic fixtures are the relevant
references for this gate; an external ISW sky code would not test this contract.
