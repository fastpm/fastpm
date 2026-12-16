# Batch09 / gate6a — reference feasibility and release audit

Start after gate5c passes. This batch separates reference feasibility from a scientific comparison. Gate6 remains open until a matched independent numerical calculation passes predeclared uncertainty/convergence bounds. Existing analytic and CAMB gates cannot replace that requirement.

## Bounded work

1. Audit public nonlinear-reference data/code and pin provenance. Inspect gevolution1.2's map-maker (public MIT source; commit df8a930732aae1bafa32fd839ee70728bb10773a), required inputs, observables, dependencies and feasible local test. Preserve prior Cai404 and MICE403 results. Do not contact authors or claim unavailable data are globally inaccessible.
2. Run local upstream build and regression checks in a fresh isolated fixture directory. Preserve the working checkout and prior outputs. Start with the standard nbodykit128³-particle/256³-mesh MPI4 regression; capture expected counts, units and sigma8 with the original assertions. Some upstream shell scripts omit a final failure-status call: invoke `report_test_status` explicitly after sourcing, so failed assertions cannot be hidden by shell exit0. Do not relax expected values to force a pass.
3. Review packaging, public API, optional dependency boundaries, CI coverage, licenses and reproducibility. Prepare actionable fixes only after identifying concrete defects; rerun affected controls. Remote CI is not a local pass, and no PR is authorized before scientific prerequisites pass.

Local pilot caps: MPI≤4, one large simulation at a time,4GiB aggregate resident memory target,8GiB new evidence and20minutes per regression. Monitor the pilot before broadening. No paid/cluster runs or system-package changes. New optional environments must be isolated. If resource/reference requirements exceed a feasible local control, record the exact missing prerequisite; continue independent review rather than inventing validation.

Required outputs: reference compatibility/provenance matrix; upstream command/assertion outcomes; resource/coverage summary plot if a major tested batch results; retained failure logs. For any actual external numerical comparison, freeze cosmology, modes/realization, gauge/potential, source and time units, time window, mesh/assignment, finite-box and angular masks, reference convergence, tolerances and plots BEFORE running acceptance. No quantitative nonlinear acceptance threshold is invented before reference metadata exist.

## Resource amendment before the standard-suite run

The MPI4 nbodykit pilot passed at1.65GiB total descendant RSS; ODE/wCDM/FOF pilots remain below2.1GiB. The machine reports24GiB physical memory. The untouched upstream standard suite uses384³ force meshes rather than256³. Permit one standard-suite simulation at a time up to8GiB (one third of physical RAM), retaining20minutes per suite and8GiB evidence cap. All other runs keep4GiB. This changes a resource allowance, not numerical acceptance criteria.

## Reproduced input-contract defect

Four focused state-adapter tests failed: nonfinite position, velocity, used acceleration, and finite velocity overflowing the km/s conversion. Fix by validating used inputs, constructing a temporary owned store and publishing output only after finite transformed fields pass. Preserve the original failures. Require MPI1/2/4 rejection with untouched output plus full state/painting/noninterference regression before acceptance. Source physics and solver integration remain unchanged.
