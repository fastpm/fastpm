# Selected scientific validation plots

These are unchanged figures from the archived accepted runs, not new experiments.
Hashes and original project-archive locations are in `provenance.json`.
Full raw snapshots and failed runs remain in the project evidence archive; they
are not bundled into the source repository. Reproduction scripts and exact
configurations are documented in the linked reports.

- [Three-dimensional source refinements](source-refinement.png): [batch12](../isw-gate6d-results.md).
- [Nonlinear maps](nonlinear-maps.png), [spectra](nonlinear-spectra.png), [refinements](nonlinear-refinement.png): [batch13](../isw-gate6e-results.md).
- [Missing long modes](missing-power.png), [Gaussian ensemble](gaussian-ensemble.png): [batch14](../isw-gate6f-results.md).

The nonlinear comparisons use a deterministic finite-mode periodic fixture.
The volume assessment is a continuum finite-k linear estimate, and the ensemble
control is Gaussian, not an N-body ensemble. See the reports for exact windows,
normalizations, independent references, failed approaches and acceptance limits.

## Ray test costs

![Wall time and memory across four meshes and three MPI configurations](ray-cost.png)

[Measurements](ray-cost.json) come from the local batch 16 portability rerun
of tests/validate-isw-rays.py using clang without OpenMP on an Apple Silicon
Mac with an x86-64 MPI environment. Each point is one timed MPI invocation
including launch overhead. At 128³, elapsed time fell from 6.36 s to 2.85 s
between one and four ranks. The sum of the individual rank peaks rose from
38.7 to 84.6 MiB. Those peaks may occur at different times. These diagnostic
runs do not establish production scaling or actual concurrent memory use.
