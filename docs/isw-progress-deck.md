# FastPM ISW progress deck

**17 December 2026 · Batch 16**  [Draft PR #128](https://github.com/fastpm/fastpm/pull/128) is open. [All five fork CI jobs](https://github.com/liuxx479/fastpm/actions/runs/49951546399) passed on a0eaa7ec. The deck now includes pages 113–115. See the project archive at validation/ci-portability-20261217/review.md. Earlier release and approval statements below describe the pre-submission checkpoint.

Native Google Slides:
https://docs.google.com/presentation/d/1wfOS2qVe7lWtLcF85jitteF16Zrv7a7QNsiG8fNNbZs/edit?usp=drivesdk

## Structure

Keep eight permanent front pages:
1. isw_project_cover — overall project cover.
2. isw_overview_pipeline — one high-level overview and goals page, including current status.
3. isw_plan_architecture — FastPM connections and module boundaries.
4. isw_plan_roadmap — development gates and validation plots.
5. isw_plan_reuse — reusable codes and independent references.
6. isw_plan_workflow — scope, decisions, go, implementation, validation, review and advance.
7. isw_plan_assumptions — established controls and open choices.
8. isw_plan_links — review, reproduce and contribute.

Detailed plan: docs/isw-project-plan.md; reuse survey: docs/isw-code-survey.md;
decisions and batch template: docs/isw-decisions.md. Start at ../PROJECT.md.
Gates3a–3c pass within their documented scope; gate4 analytic rays also pass.
Read isw-gate6f-results.md. Gates5a–5c pass in scope;11 active upstream shell suites pass locally. Batch15 local experimental contribution review passes after the volume/ensemble assessment. Batch 16 completed fork CI and opened draft PR #128. Production cosmological sky and ensemble validation remain open.
Freeze each batch and retain validation gates.

Then show work sessions and batches in chronological order (oldest first).
Append each new session or significant batch at the end of the work log; never
prepend new work ahead of older results. Keep the permanent overview current.
Each session (roughly a day) starts with its dated cover. Every significant
batch also starts with its own cover stating date, batch ID, scientific scope
and outcome/current status, followed by its whole-project progress map,
implementation, evidence, limitations and next steps.

Current history: isw_20261216_cover, then isw_20261216_b01_cover and all batch-01
slides, then isw_20261216_b02_cover and all batch-02 slides, then
isw_20261216_b03_cover and all batch-03 slides. Then isw_20261217_cover,
isw_20261217_b04_cover and all batch04 slides, then isw_20261217_b05_cover
and all batch05 slides, then isw_20261217_b06_cover and all batch06 slides, then isw_20261217_b07_cover and all batch07 slides, then isw_20261217_b08_cover and all batch08 slides, then isw_20261217_b09_cover and all batch09 slides, then isw_20261217_b10_cover and all batch10 slides, then isw_20261217_b11_cover and all batch11 slides, then isw_20261217_b12_cover and all batch12 slides, then isw_20261217_b13_cover and all batch13 slides, then isw_20261217_b14_cover and all batch14 slides, then isw_20261217_b15_cover and all batch15 slides, followed by isw_20261217_b16_cover, progress and review. Preserve the internal
scientific narrative order of each batch. Retain distinct batches within a day.
Update an existing record instead of duplicating it. Minor housekeeping or
slide edits do not create a new scientific batch or cover. Use Asia/Tokyo dates.

## Communication and formatting

Use text and concise native bullets by default. Use diagrams only when they
clarify a relationship, scientific mechanism or project progress. Do not turn
every slide into boxes and arrows. The current deck retains the batch progress
map and the density-to-temperature sequence; the other narrative slides use text.
Write for scientists in the general field. Keep equations, conditions,
tolerances and caveats in readable technical-detail boxes (at least 12 pt).
Keep scientific validation plots and their underlying data unchanged.

Only cover pages use pale ochre #E9D8B7. All other pages and plot panels are
white. Use Georgia, brown #45392F, rust #A65F42, sage #6B7654 and ochre #B08B45.
Keep colored boxed top-right category tags: Overview, Background, Plan,
Implementation, Bug, Validation, Results, Resources, Next step.
No unrelated-project references or design instructions in slides or notes.

## Evidence and verification

Current scientific checkpoint: local build/smoke, independent growth,
manufactured linear-source, ordinary-PM state/painting and Fourier density/momentum
source controls, limited-range evolved-source controls and finite-mode sky controls and the offline reference workflow pass. Bounded independent nonlinear source/projection controls pass; release review remains open. Distinguish the successful fork workflow from upstream review and production sky validation. The11 active upstream shell suites pass locally; independent nonlinear source/projection validation passes only its documented finite-mode scope.
Draft PR #128 is open. Read docs/isw-implementation.md and docs/isw-validation.md.
Preserve failures, commands, revision, units, cosmology, resolution, MPI ranks,
metrics and provenance. No new evidence means no new progress claim.
Plot panels: slides-work/white/make_plot_panels.py using validation/reproduced/.
Verify slide order, tags, content and rendering after changes.

Daily reporting automation e6030aea-5423-4ff0-8d6b-35d3e9d9c8ef remains a
reporting backstop at 19:00 Asia/Tokyo. It does not authorize experiments or coding.

## Work-session protocol

At every session start, read the permanent overview, the latest batch record,
implementation plan and validation evidence. State where we are in the overall
plan, what passed or failed previously, and the proposed next batch. Reassess
whether the original overall plan is still sound. Refine an unclear batch into
concrete changes, independent references, tolerances and required plots, and
revise the front overview when the plan changes.

Wait for the user's “go” (or equivalent explicit authorization) before executing
the next implementation batch. Authorization covers that agreed batch; do not
repeatedly ask within it. Validate each step before dependent work proceeds.
After a major batch, retain code and evidence, generate validation plots, assess
the overall plan again, propose next steps, update the permanent overview and
add a batch progress overview plus relevant results slides. Do not wait until
the end of the day. Preserve prior batch history and failures.

The daily automation is a reporting backstop, not permission to implement. It
should reconcile unreported major batches without duplicating session entries.


## Active authorization — 2026-12-17

User authorized autonomous continuation through remaining validated stages, making informed decisions without repeated go prompts, until completion or an unresolved blocker. Keep all validation, evidence and reporting requirements. Latest batch 16 completed fork CI and draft submission. See isw-gate7-results.md. Keep production science separate from upstream review.
