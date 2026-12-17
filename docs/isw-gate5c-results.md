# Gate 5c / batch08 — offline reference workflow

**PASS within the bounded analytic/reference scope.** The new `src/fastpm-isw-raytrace` executable reads versioned source meshes and explicit rays, integrates with the existing ray API and publishes a map with provenance. A fresh-directory analytic example independently checks theory and produces a plot. The diagnostic evolved-source adapter preserves all nine source arrays byte-for-byte.

## Measured acceptance

| Check | a≥.5 | a≥.7 | Bound |
|---|---:|---:|---:|
| Map relative RMS |0.14843%|0.14670%|1%|
| Harmonic relative RMS |0.26389%|0.31089%|1%|
| Maximum ISW spectrum error |1.0442%|2.7779%|5%|
| Cross-spectrum scaled error |0.35561%|0.97531%|5%|
| In-memory map agreement |6.603e-8|6.026e-8|1e-5|
| Angular192→256 spectrum change |0.026124%|0.025974%|0.1%|

The original1e-8 spectral floor is unchanged: accepted ISW multipoles are2–12 for a≥.5 and2–8 for a≥.7. Cross-spectrum uses an independent analytic density tracer, not another executable output. The source meshes are64³ with65 log-time samples,4 radial subdivisions per segment, and a256×512 angular grid. All dimensional conventions match gate5a.

MPI1/2/4 differences are below2.64e-17 relative RMS. Original analytic bundle hashes are unchanged. Zero source gives an exact null. Positive/negative constant integrals agree with ±1e-5 ln2 to2.527e-8 relative error across MPI1/2/4. All29 malformed-input/output-preservation controls pass. Growth,774 manufactured-source cases,2688 analytic-ray results and ordinary-PM state/noninterference regressions pass.

## Reproduce and inspect

Follow [the runnable workflow](isw-offline.md); it requires no hidden temporary scripts. The independent example checker reproduces the a≥.5 accuracy metrics and reference quadrature agreement5.33e-14. Evidence: `../validation/gate5c-20261217/`; key files are `batch-metrics.json`, `convergence-metrics.json`, per-window accuracy logs, `input-controls/metrics.json`, `regression-runs.json` and `SHA256SUMS`. Plots: `standalone-example/validation.png`, `offline-spectra.png`, `offline-validation.png`.

## Failures and review

The first new comparison harness asserted an incorrect metadata spelling (`DeltaT/T` instead of the documented `DeltaT_over_T`); it stopped before any science comparison. The failed log/output directory remain. The corrected harness reads the frozen output contract; no numerical result or tolerance changed. A one-off angular-preparation command used a ModuleSpec instead of its loaded module; it was corrected before the angular run, with no accepted output from the failed preparation. Earlier scientific failures remain in their original batch records.

No solver or source-physics implementation changed in this batch. The native CLI remains a bounded reference implementation: flat radiation-free Ωm=.3,h=.7; source times.5–1; periodic box; no optical-depth or temperature factor; explicit caller-supplied source-model labels. Checksums establish input integrity, not physical validity. Atomic publication rejects existing outputs and never publishes a complete destination after a failed read/integration.

The evolved diagnostic sky is only an I/O smoke test. Gate3c's limited k/time certification does not validate the full unfiltered arrays or their projected sky. External nonlinear comparisons, broader volume/ensemble convergence and release/PR prerequisites remain open.

## Next bounded work

Review independent numerical-reference availability and matching conventions. Freeze a feasible gate6 scope, cost and acceptance criteria before running comparisons. In parallel, inspect release packaging and applicable upstream regression requirements; do not open a PR before prerequisites pass. The offline-first architecture remains appropriate.

Offline C runs total 79.91s; maximum sum-of-rank peak RSS 313.6MiB. Prior regressions total 36.35s. Python reference transforms/generation add wall time; no30-minute compute or2GiB memory limit was approached. Evidence is below1GiB.
