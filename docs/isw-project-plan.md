# FastPM ISW project plan

**17 December 2026 · Batch 16**  [Draft PR #128](https://github.com/fastpm/fastpm/pull/128) is open. [All five fork CI jobs](https://github.com/liuxx479/fastpm/actions/runs/49951546399) passed on a0eaa7ec. The deck now includes pages 113–115. See the project archive at validation/ci-portability-20261217/review.md. Earlier release and approval statements below describe the pre-submission checkpoint.

Updated 2026-12-17 (Asia/Tokyo). This is the project-level design and execution plan; proposed interfaces and future gates below are not implemented results.

## Start here: objective and current checkpoint

Build a FastPM module that predicts the late-time integrated Sachs–Wolfe (ISW) and nonlinear Rees–Sciama (RS) CMB temperature signal, with explicit physical units and independently validated intermediate products. Deliver a reproducible example, documented limitations and an upstream draft PR.

Gates3a–3c,4 and5a–5c pass within their documented scopes. Batch09 also passes all11 active upstream shell suites locally and fixes a reproduced invalid-state input-contract defect, with unchanged valid scientific outputs. Read [batch09 audit](isw-gate6a-results.md), [offline workflow](isw-offline.md) and [external-reference requirements](isw-external-reference-contract.md). Batch10 additionally calibrates an unmodified gevolution MPI4 reference against linear theory and mesh/time refinement; see [reference calibration](isw-gate6b-results.md). Batch11 passes the [bounded independent nonlinear plane-source test](isw-gate6c-results.md), with original grid-reference/coarse failures retained. Batch12 passes the [fixed-band3D source comparison](isw-gate6d-results.md). Batch13 passes [nonlinear finite-band projection](isw-gate6e-results.md). Batch14 completes the [finite-k volume/ensemble assessment](isw-gate6f-results.md). [Batch15 local contribution review](isw-gate7-results.md) passes; production cosmological sky/ensemble, streaming and modified-FastPM/COLA validation remain open. Batch 16 completed Linux validation and opened draft PR #128.

The overall source → rays → spectra → external comparison plan remains sound. Two refinements are necessary: split source gate 3 into separately validated integration steps, and evaluate external reference availability early so missing data does not block the final comparison. Reference scouting may proceed independently; dependent physics implementation still waits for its prerequisite tests.

## 1. Code/module architecture

### Separation of responsibilities

```mermaid
flowchart LR
 A[FastPM particles and cosmology] --> B[Synchronized state adapter]
 B --> C[Density and momentum painting]
 C --> D[ISW source kernel on distributed mesh]
 D --> E[Observer and ray integrator]
 E --> F[Temperature maps and metadata]
 D --> G[Independent Python validation]
 F --> G
```

| Layer | Existing connection | Proposed ISW responsibility and boundary |
|---|---|---|
| Public API | `api/fastpm/isw.h` | Keep current growth helpers and `fastpm_isw_linear_source`; add explicitly named source modes and configuration after review. Library kernels return a source, not a temperature map. |
| Time/state adapter | `solver.c`, `factors.c`, interpolation events | Obtain positions and velocities at the same scale factor. Prefer an explicit interpolation/snapshot adapter; do not assume a force event has synchronized velocities. Protect the solver state and document ownership. |
| Painting | `painter.c`, `PM`, ghost exchange | Paint density and all three mass-weighted velocity components with the same assignment scheme; divide by mean mass per cell. Produce delta and p=(1+delta)v, not volume-weighted velocity. |
| Source physics | `libfastpm/isw.c`, `cosmology.c`, distributed FFT | Preserve a pure, testable Fourier kernel. Compute linear/semilinear or full density–momentum source with explicit units, k convention, zero/Nyquist behavior and buffer ownership. |
| Ray integration | Existing lightcone and observer infrastructure in `lightcone-usmesh.c` | New integration layer samples the 3D source along observer rays, interpolates in space/time, and accumulates actual integration weights. Existing density shells alone are insufficient. |
| Configuration/output | `src/fastpm.c`, `src/lua-runtime-fastpm.lua`, BigFile | Proposed opt-in mode, sample times, observer, redshift window and angular resolution. Persist source convention, units, cosmology, mesh/window and provenance. Keep the legacy map option disabled until physical gates pass. |
| Validation | C tests and `tests/validate-isw*.py` | Small analytic controls in C; independent growth, finite-difference and spectral references in Python. Reference packages are optional validation dependencies, not required in the simulation core. |

### Proposed module shape

Keep the first source increments in `libfastpm/isw.c`; split into `isw-source.c`, `isw-state.c` and `isw-ray.c` only when their responsibilities justify separate compilation units. Names are design proposals, not existing files. Avoid a second particle solver or FFT implementation.

A proposed context owns an MPI communicator reference, mesh configuration, reusable scratch buffers, source mode, observer settings and an output accumulator. The solver/cosmology remain caller-owned. Source-kernel inputs are synchronized delta_k and three p_k fields at one a; output is S_k. The ray layer consumes source fields with timestamps and outputs dimensionless DeltaT/Tcmb; conversion to kelvin is an explicit output operation. New APIs must state supported aliasing and collective MPI behavior. Persist enough metadata to reject incompatible restarts and prevent double-counting radial intervals.

Start with an offline/reference path using a small sequence of synchronized mesh outputs. Once it agrees with independent finite differences, add the runtime adapter and later streaming accumulation. This gives an inspectable reference without committing prematurely to large snapshot I/O or a memory-heavy production design. Production streaming versus post-processing is an open choice.

### Physical contract

For the initial flat, radiation-free, massless-neutrino controls, define psi=Phi/c², D(1)=1, R_H=c/H0 in Mpc/h, k in h/Mpc, and physical peculiar velocity v. With the exp(-ik·x) Fourier convention:

```text
p = (1 + delta) v
partial delta / partial ln(a) = -i k·p / (a H)
psi(k,a) = -3 Omega_m delta / (2 a R_H² k²)
S = 2 partial psi / partial ln(a)
  = 3 Omega_m [delta - partial delta/partial ln(a)] / (a R_H² k²)
S_linear = 3 Omega_m (1-f) delta / (a R_H² k²)
DeltaT/Tcmb = integral S(x_ray(a),a) dln(a)
```

Convert H and v to mutually consistent distance/time units before applying continuity. The derivative is Eulerian, at fixed comoving position—not along particles or rays. Set k=0 to zero. Test Hermitian symmetry and derivative Nyquist treatment explicitly. An evolved nonlinear density weighted by linear growth is **semilinear**, not full ISW+RS. Runtime position/velocity synchronization matters because snapshot conversion changes internal a² dx/dt/H0 velocities to km/s. The source must not alter the gravity solver's arrays or time evolution.

## 2. Development roadmap and validation gates

The detailed existing bounds remain in [the implementation specification](isw-implementation.md). Future tolerances below are proposed acceptance criteria, not achieved performance. Before each run, freeze the tested quantity, resolved-mode range and reference; preserve failed runs.

| Stage | Work and deliverable | Validation and plots | Exit condition / status |
|---|---|---|---|
| 0–2 foundation | Reproducible build, growth, normalized Fourier source | D/a and derivative; residuals; plane-wave slice; amplitude vs k; MPI errors | Controlled tests pass within stated scope. Local regression and Linux CI passed. |
| 3a state and units | Synchronized state adapter, velocity contract, safe ownership | Clock mismatch and round-trip residuals; known uniform velocity and mass conservation; source-disabled trajectory comparison | PASS for ordinary PM; exact input preservation and clocks, independent CIC and 18 paired evolution comparisons. See gate-3a results for measured bounds and limitations. |
| 3b density/momentum kernel | Full source from delta and p; zero/Nyquist handling | Manufactured continuity modes, sign/phase and divergence residual; Hermitian checks; linear limit | PASS: 774 cases, analytic residual/B 3.07e-7 < 64 float eps; nonzero LCDM linear error 0.0102% < 1%. Evolved-field validation is bounded by gate 3c below. |
| 3c evolved source | Small fixed-seed LCDM case and fixed-grid centered differences | Source auto/cross power, mode correlation, error vs time step/mesh/particle count, MPI 1/2/4 | PASS for two diagnostic amplitudes at a=0.7, aggregate 0<k<=0.0314159 h/Mpc.22 frozen accuracy/refinement checks; no all-scale or redshift-range claim. |
| 4 ray integration | Observer geometry, interpolation and quadrature; dimensionless map | Analytic plane-wave ray residual; static/homogeneous null; radial-step and angular-resolution curves | PASS: max final nonzero ray error0.0263%; absolute null controls and second-order spatial/radial/source-time convergence. Reference API; no production sky-map claim. |
| 5a/5b sky and linear reference | Small-amplitude LCDM maps and matched linear reference | ISW-only C_ell and ISW-density cross C_ell; residuals; maps; box/window convergence | 5a PASS for twelve fixed modes; 5b PASS against CAMB 2.0.5 for ell 2..30 and k=.0003.. .05 h/Mpc, two windows. Cosmological volume/ensemble convergence remains distinct. |
| 5c offline workflow | Versioned source meshes and rays → map and metadata; runnable example | File/units validation, in-memory and analytic agreement, MPI, failure behavior | PASS: both analytic windows, MPI, angular refinement, input integrity and runnable theory example; no waiver of external nonlinear gate. |
| 6 independent numerics | Reproduce a matched external test with pinned reference | Source power/cross power vs k,z; nonlinear/linear ratio; angular spectra | Passed for the matched gevolution plane, 3D source and finite-band projection. See [the projection report](isw-gate6e-results.md). |
| 7 contribution | Regression/CI, docs, runnable example, performance, draft PR | Runtime and peak memory vs mesh/ranks; reproducibility report | Draft #128 opened after the experimental checks passed. See [runtime and memory](isw-evidence/ray-cost.png). |

Do not assign calendar completion dates before measuring cost. Start with 16³/32³ diagnostic runs; choose subsequent resolution and box size from convergence and missing-mode requirements, not convenience. Measure memory and wall time before requesting larger local or HPC resources. A small box is a kernel test, not evidence for the lowest CMB multipoles.

### Current checkpoint and next batch: gate 5c

[Gate 5b results](isw-gate5b-results.md) validate matched CAMB potential/source normalization and finite-band linear spectra. Coarse k quadrature failed, then passed after refinement. Unsupported hierarchy boosts were retained as failed attempts; the feasible hierarchy sequence and independent accuracy refinements pass unchanged tolerances.

The offline-first architecture now needs a usable integration path, not just diagnostic binaries. Add explicit gate 5c: a bounded reference executable, versioned source/ray inputs, dimensionless maps and complete metadata, with an analytic example and an evolved-source output adapter. Freeze the detailed interface before acceptance runs. This is packaging/integration of validated kernels; external nonlinear validation and release checks remain separate gates.

Reference scouting: the historical Cai directory returns 404, and the MICE Zenodo record returns 403 from this environment. No full nonlinear numerical benchmark has been obtained. Standing user authorization covers continued bounded work; failures still stop dependent advancement.

## 3. Existing codes to evaluate

See [the dated reuse survey](isw-code-survey.md) for links, evidence, limitations and adoption tests. Recommendation: keep FastPM's MPI source kernel native; first evaluate UFalcon's shell/projection machinery, use CAMB for an independent matched linear reference, and treat CoLoRe as an optional approximate-map comparison. GenISW is exploratory pending its testing warning and license clarification. No external code was installed, copied or validated during this planning update.

## 4. Daily workflow and prompts

A session is roughly a day, with a dated session cover and possibly several major batches. Each significant batch has its own cover and progress overview. Keep sessions and batches in chronological order (oldest first); append new work to the end of the log after the permanent overview.

1. **Orient and scope:** read this plan, latest evidence and deck overview; state current gate, completed controls, failures, and one proposed batch. Check whether the overall plan remains sound.
2. **Decisions:** distinguish already established controls from new choices. Record options, selected contract, rationale, risks, independent reference, tolerance, plots and resource budget. Revise the overview if scope changes.
3. **Authorize:** wait for the user's “go” for the concrete batch. It covers routine work within that batch; do not repeatedly ask. Scope expansion/new dependent batch needs a new agreement.
4. **Implement/run:** preserve prior work, make small reviewable changes, run small controls first, then the planned experiment. Do not silently change tolerances to pass.
5. **Validate:** compare with independent references, inspect plots and convergence, and distinguish software smoke success from scientific accuracy. On failure, stop dependent work and diagnose within the batch.
6. **Document:** save configuration, revision plus dirty diff/untracked test sources, commands, environment, reference version, metrics, logs, plots and conclusions. Existing runner records tracked diff and packages but does not fully capture untracked sources; include them in the batch evidence bundle until the runner is extended.
7. **Review:** inspect numerical signs/units, state ownership, MPI collectives, disabled-mode behavior, limitations and reproducibility. Check whether evidence changes the overall architecture or roadmap.
8. **Advance:** only after the gate passes; append a significant-batch cover and progress overview within the session, update the permanent plan slides, propose the next batch and wait for go. No scientific progress entry for minor slide housekeeping.

“Let's move on”, “move on”, “next step” and similar requests mean the following
review-and-propose prompt, not implementation authorization.

Copy this start-of-session prompt:

> Review the FastPM ISW project plan, latest validation evidence and overview slides. Tell me where we are in the overall roadmap, what passed or failed, whether the plan remains sound, and the next bounded batch. Specify decisions, code changes, independent references, tolerances, required plots and run cost. Update the plan if needed, but wait for my go before implementation.

Copy this execution prompt after reviewing that proposal:

> Go with the proposed batch [ID/scope], using the stated controls, acceptance criteria and resource limit. Implement and run it, validate each step before dependent work, preserve failures and provenance, and review the result. Update documentation and the current session's slides with a whole-project progress map, measured plots, limitations and the next batch proposal. Do not advance beyond this batch without agreement.

Optional review prompt:

> Review batch [ID] against its frozen acceptance criteria. Check physics, units, numerical convergence, MPI behavior and reproducibility. Report pass/fail and unresolved limitations, reassess the overall plan, and propose the next step without implementing it.

## 5. Assumptions: established controls and open choices

“Established” means the current documented control scope and workflow, not blanket scientific validation or approval of unchosen implementation details.

| Established control / constraint | Evidence or boundary |
|---|---|
| Initial cosmology: flat radiation-free LCDM and EdS, no massive neutrinos | Existing growth/plane-wave controls only; no early-ISW, neutrino, radiation or modified-gravity claims. |
| Units and Eulerian source contract | x: Mpc/h; k: h/Mpc; D(1)=1; source dimensionless per ln(a); keep Tcmb outside source kernel. |
| Existing float FFT bound | Manufactured maximum error/amplitude 2.39e-7 vs 2e-6; not a nonlinear accuracy bound. |
| Legacy density-shell output stays disabled | It lacks Poisson inversion and distance normalization; growth tests do not rehabilitate it. |
| Preserve solver and prior work; opt-in output | Three pre-existing ISW commits and current local changes must not be discarded. |
| Validation-gated execution | User go for each agreed batch; no paid or cluster run assumed. Draft #128 is open. |

| Open choice | Proposed default and evidence needed to decide |
|---|---|
| Velocity/time adapter | Ordinary-PM scratch-state contract passes in 3a; extension to modified FastPM/COLA and production coefficient caching remains open. |
| Continuum versus discrete operators | 3b uses continuum k² and per-axis Nyquist-zero derivatives; manufactured tests pass. Assignment windows and evolved-field aliasing remain open. |
| Runtime streaming versus post-processing | Establish offline reference first, then select production strategy using I/O and memory measurements. |
| Angular/radial resolution, observer and replicas | Choose using ray and box convergence; record replica policy and avoid repeated-structure artifacts. |
| Redshift window and linear reference | Select a common late-time window and match cosmology/normalization; CAMB recommended for first prototype, CLASS optional cross-check. |
| External adoption and license | Pin versions and verify selected source files/licenses before copying. UFalcon is a candidate, not an adopted dependency. |
| Precision, mesh, box, seeds and resource scale | Freeze per batch; use convergence and sample variance to select final range and ensemble size. |
| Output API and upstream packaging | Proposed context/source/ray split; finalize with a reviewable implementation and upstream conventions. |

## 6. Project links: review, reproduce and contribute

### Review

- [Live progress deck](https://docs.google.com/presentation/d/1wfOS2qVe7lWtLcF85jitteF16Zrv7a7QNsiG8fNNbZs/edit)
- [Implementation/physics specification](isw-implementation.md), [measured validation report](isw-validation.md), [code survey](isw-code-survey.md), [decision log and batch template](isw-decisions.md)
- Local branch `codex/isw-effect`; inspect `git status --short`, `git diff --stat`, `git diff` and untracked tests before review. Starting local HEAD fb79f4c9; historical upstream baseline 15b6c4fd. These are not freshly fetched upstream tips.

### Reproduce

Run from the `fastpm/` checkout only after authorizing a reproduction batch and preparing the working MPI/GSL compiler environment. These commands are documented, not executed in this planning update:

```sh
make -j2
python3 -m venv ../.venv-isw
../.venv-isw/bin/python -m pip install numpy scipy matplotlib
../.venv-isw/bin/python tests/validate-isw.py \
  --mpiexec "$PWD/.conda-fastpm/bin/mpiexec" \
  --output ../validation/reproduce-YYYYMMDD-batchNN
```

Replace the MPI path on other installations. Use a fresh output directory; do not overwrite failed evidence. The runner exercises implemented growth and linear-source controls only. Local architecture/compiler notes and successful prior commands are in the validation report and logs under `validation/`. Save package versions, compiler flags and test source snapshots as well as command output. Larger experiments need their own explicit configuration and budget.

### Contribute

- [Upstream repository](https://github.com/fastpm/fastpm), [issues](https://github.com/fastpm/fastpm/issues), [pull requests](https://github.com/fastpm/fastpm/pulls), [CI](https://github.com/fastpm/fastpm/actions).
- Configured remotes: origin points to the historical rainwoodman URL; liuxx479 points to the user's fork. Confirm permissions and target branch when preparing the PR; do not rewrite remotes as part of planning.
- Keep atomic changes with tests, documentation and evidence. Rebase/merge upstream only with existing work preserved. Review licenses and retain attribution for adopted code.
- Prepare a draft PR only after the agreed scientific gates and applicable regression/CI checks pass. Include reproduction commands, plots, validated scale/cosmology ranges and performance costs. No issue, PR or message has been sent during this planning update.
