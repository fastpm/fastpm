# Batch09 / gate6a — local release audit and reference feasibility

**Local active regression suites and the input-contract fix pass. External nonlinear validation remains open.** This is not a gate6 scientific pass or an upstream release.

## Concrete results

All11 active upstream shell suites pass unchanged assertions: standard `runtests`, nbodykit default/ODE/wCDM, rfof, four lightcone variants, offline FOF and offline rFOF. Runs use isolated copies of fixtures with read-only executable links; original checkout test outputs are untouched. Explicit `report_test_status` after sourcing prevents scripts without a final status call from hiding earlier failures. The original nbodykit pilot was repeated solely to correct the resource monitor: MPI children can enter separate process groups, so the final monitor follows transitive parent/child relationships. Both scientific runs passed; the first RSS estimate is explicitly invalidated and retained.

The11 accepted suites took296.51s total; maximum sampled aggregate descendant RSS2.005GiB. The measured machine has24GiB RAM. The standard-suite allowance was increased from4 to8GiB before its run based on384³ vs256³ mesh scaling; its actual peak remained below2GiB. No science tolerance changed. Evidence is about2.2GiB, below the8GiB cap.

The existing `testisw` CI commands pass on MPI1/4. CI now includes the invalid-state checks on1/4 and uploads the offline executable. Remote Linux CI has **not** run. The upstream workflow itself skips the optional restart/Gadget-conversion script because nbodykit is not installed; that skipped branch is not claimed as passed.

## Reproduced and fixed defect

The synchronized-state adapter promised rejection of invalid fields, but accepted NaN positions/velocities, used NaN acceleration, and finite velocities that overflowed during km/s conversion. Four focused cases failed before the fix (retained `invalid-state-before.log` and source snapshot). It now validates used inputs, builds an owned temporary store and transfers output ownership only after finite transformed fields pass. Failure leaves caller output untouched.

All four cases pass on MPI1/2/4 after the fix. The full state/painting/noninterference batch passes, including18 exact solver on/off comparisons. All12 scientific CSV row sets are exactly identical to their pre-fix counterparts. A first whole-file comparison failed because those files also contain variable profiling timestamps; that failed check is retained, and the corrected comparison includes every scientific CSV row without numerical tolerance. No accepted scientific value changed.

## External-reference review

The public MIT gevolution1.2 map-maker is a useful independent potential-difference candidate, pinned at df8a930732aae1bafa32fd839ee70728bb10773a. It requires metric HEALPix shells at repeated simulation times plus background/lightcone metadata; no matched fixture was found in the inspected public source listing. The associated paper offers simulation data on request. Historical Cai map access returned404 here; MICE access returned403 and its linear method would not close the full RS gate. These are environment/review findings, not claims of global unavailability.

Read `validation/reference-scout-20261217/compatibility-review.md` from the project root and [the matching contract](isw-external-reference-contract.md). No author contact, paid/cluster run or external-code adoption occurred. A small arbitrary external run cannot replace a matched, converged numerical comparison.

## Release state and next step

Build and `git diff --check` pass locally. Current upstream master remains15b6c4fd7502a81d99dd13f54fcc9cfa44be1331. Local HEADfb79f4c9 and the three pre-existing ISW commits are preserved; tracked and untracked work remain uncommitted. [Local PR preparation](isw-pr-draft.md) is explicitly on hold. No push, merge or PR was made.

Next scientific prerequisite: acquire a compatible nonlinear source/map fixture or establish an independently validated simulation campaign, then freeze matched cosmology/units/window/resolution and uncertainty-based acceptance criteria before running it. Cosmological volume/ensemble and external nonlinear claims remain open. All previous passed gates retain their stated limited scopes.

Evidence: `validation/release-audit-20261217/` contains per-suite commands, original assertions, resource measurements, before/after defect logs, source snapshots and SHA256 manifest. Plot: `release-validation.png`.
