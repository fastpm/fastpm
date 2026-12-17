# ISW decisions and batch records

## 2026-12-17 — autonomous continuation authorization

User explicitly authorizes continued decisions and execution through remaining gates without repeated go prompts, until completion or an unresolved blocker. Scientific validation gates remain mandatory. Local bounded experiments only; preserve failures and update docs/deck after major batches. See isw-batch-3c-plan.md for the first frozen experiment. Earlier per-batch approval instructions remain historical; this authorization supersedes them for this run.

## 2026-12-16 — batch 03: gate 3b

Authorized by “go”; PASS for manufactured Fourier sources and the linear limit.
Continuum k², per-axis Nyquist-zero derivative, exact zero mode, distinct output,
collective rejection and unchanged inputs are tested. Shared gravity helper
left unchanged. No CIC deconvolution. See [results](isw-gate3b-results.md).
Reporting-only pilot failure retained; bounds unchanged. Overall plan remains
sound. Next: separately review/freeze gate 3c evolved-field convergence; not started.

## 2026-12-16 — batch 02: gate 3a

User authorized with “go”. PASS in ordinary-PM scope; see
[results, failures and next proposal](isw-gate3a-results.md).
Scratch-state isolation and exact-endpoint factors avoid live-state mutation
and the measured table-interpolation failure. Backward event brackets supported.
No scientific tolerance relaxed. CIC and noninterference pass on 1/2/4 ranks;
full-source kernel, accelerated accuracy and other stepping modes remain pending.
Next proposed gate is 3b, awaiting separate review/go.

## 2026-12-16 — project planning checkpoint

Status: plan proposed; no new physics implementation or simulation run.

- Retain source → rays → spectra → external validation → draft PR sequence.
- Split gate 3 into synchronization/units (3a), manufactured source kernel (3b), and evolved-field convergence (3c).
- Recommend a native FastPM C/MPI source with optional external validation tools.
- Shortlist UFalcon, CoLoRe and GenISW; prefer CAMB for the first matched linear-theory prototype. Adoption is not approved or validated by the shortlist.
- Next implementation proposal is 3a. Exact tests, bounds and resource limit must be specified before go.
- Current scientific checkpoint remains the measured linear-source foundation. Planning is not a new scientific pass.

## Copy for each major batch

```text
Date / session / batch ID:
Current overall gate and prerequisite evidence:
Scope and explicit exclusions:
Open decision, alternatives and chosen rationale:
User authorization:
Files / API / data contracts affected:
Independent reference and pinned version:
Cosmology / seed / mesh / box / time step / MPI ranks:
Frozen acceptance criteria and resolved range:
Required plots:
Compute / memory / I/O budget and stop condition:
Commands / revision / dirty diff / untracked source archive:
Measured metrics and evidence paths:
Failures and resolution (retain original evidence):
Review: physics, units, state ownership, MPI, regression, reproducibility:
Pass / fail / incomplete, with limitations:
Does the overall plan need revision?
Documentation and slide links:
Suggested next batch (not implicitly authorized):
```

## 2026-12-17 — batch04: evolved-source controls

Gate3c passes22 fixed criteria on a limited low-k range at a=0.7 for weak and amplified spectra. Preserve coarse failures. Keep undeconvolved CIC; quantify mesh error instead of assuming cancellation. Additional amplified case avoids overstating weak-field evidence. Next gate4 analytic rays; no cosmological map claim. See isw-gate3c-results.md.

## 2026-12-17 — batch05: analytic rays

Gate4 passes. Keep source sampling and integration separate, explicit log-time weights, replicated query lists and no implicit Tcmb. This is a correctness reference, not a production ray distributor. All old scientific controls pass. Next: matched finite-mode linear sky statistics. CAMB2.0.5 installed as optional independent reference; not yet compared.

## 2026-12-17 — gate5a scope frozen

Use a finite-mode linear sky and exact spherical-Bessel prediction with identical modes/window; avoid an ensemble cosmic-variance mismatch. Separate this numerical sky control from the external CAMB cosmological reference. See isw-batch-5-plan.md. Standing authorization covers execution after gate4.

## 2026-12-17 batch 06 decisions

- Split sky gate 5 into a finite-field harmonic control (5a) and independent CAMB linear-reference comparison (5b), retaining external nonlinear validation as gate 6.
- Extend angular quadrature to 192/256 points to meet the unchanged 0.1% convergence bound. Keep the original ell range and power floor.
- Retain the real density grid for shell sampling; avoid an unnecessary float FFT round trip. Original box-consistency failure is preserved; every rerun confirms bitwise ISW-map preservation.
- Equivalent periodic embedding tests geometry and units, not missing cosmological modes. No HEALPix or volume-convergence claim.
- Freeze CAMB units, late-time observable, radiation approximation, band limits, tolerances and resource caps before running gate 5b. Historical Cai URL returns 404 and MICE record access returns 403 here; no external nonlinear pass inferred.

## 2026-12-17 batch 07 decisions

- Freeze and pass a matched CAMB 2.0.5 linear transfer comparison; retain the radiation-free approximation, finite k band and unattenuated observable explicitly.
- Refine failed k quadrature from 257 to 513 samples; preserve the 5.77% coarse density-shell failure.
- CAMB hierarchy boost 8 exceeds a compiled limit. Preserve both aborts; test feasible hierarchy 1→2→4 and independent integration accuracy 2→4, with unchanged 0.2% convergence limits. No external-code patch or relaxed scientific tolerance.
- Insert gate 5c to implement the already planned offline/reference workflow and runnable example. Tested kernels alone are insufficient as the project deliverable. This does not remove gate 6 or authorize a premature PR.

## 2026-12-17 batch08 decisions

- Implement a bounded offline executable using the already validated ray API, explicit versioned meshes/rays, strict units/checksums, and atomic no-overwrite publication. No solver/source-physics modifications.
- Supply a self-contained analytic example and independent theory plot/checker. Both windows pass the original sky bounds; angular192→256 and MPI1/2/4 pass.
- Treat the evolved-source adapter as byte-exact conversion and I/O smoke only. Gate3c's narrow source certification does not become an unfiltered nonlinear-sky claim.
- Preserve the metadata-harness assertion failure and fix the test to the frozen schema; no tolerance change.
- Proceed to external-reference matching/release review under standing authorization; do not waive nonlinear or PR prerequisites.

## 2026-12-17 batch09 decisions

- Audit gevolution1.2 at a pinned commit; retain it as a candidate only. No matched metric-lightcone fixture or numerical comparison was obtained. Keep gate6 open and document exact acquisition/matching requirements.
- Run all11 active upstream shell suites in isolated fixtures with original assertions. Add an explicit final status call where upstream scripts omit one; all pass. Remote CI and the upstream-skipped optional restart/Gadget-conversion branch are not claimed.
- Correct the pilot resource monitor to follow MPI descendants across process groups. Permit8GiB only for the standard suite before running it, based on measured24GiB host memory and mesh scaling; actual accepted peaks stay below2.01GiB.
- Reproduce four invalid-state rejection failures, then fix finite-input checks and output ownership publication. Require MPI1/2/4, unchanged valid scientific rows and exact solver noninterference. All pass.
- Prepare a local PR text file only; no commit/push/PR while scientific prerequisites remain open.

## 2026-12-17 gate6b setup decision

Before declaring external-data access a hard blocker, attempt a bounded isolated gevolution build and matched linear fixture. Public gevolution1.2 is pinned at df8a930732aae1bafa32fd839ee70728bb10773a; LATfield2 source at2bda3d00d495003aaa6db9a2049c9af1a504aa81. No nonlinear comparison may proceed before code conventions and the linear prerequisite pass. See isw-batch-6b-plan.md.


## 2026-12-17 · Batch10 independent reference calibration

Unmodified gevolution/LATfield2, isolated optional dependencies, MPI4 (2×2) only. Linear32³/64³ and step.02/.01 controls pass with unchanged tolerances. Default exact-redshift output mixes requested particle and native field epochs; use native-time build plus documented Newtonian half-kick to synchronize velocities. Preserve raw metrics, original MPI1 deadlock and failed narrow external repair. External MPI1/2 not validated. No external source is vendored into FastPM. Advance under standing authorization to the frozen nonlinear plane-source comparison only after recording this evidence; generic3D/ensemble/production and PR gates remain open.


## 2026-12-17 · Batch11 nonlinear reference and refinement decisions

Retain the failed CIC-grid potential derivative (13.4%/7.7%) and exact-particle CIC diagnosis. Freeze and validate an independent direct-particle Fourier-potential reference for the same m=1,2 band; no threshold relaxation or mode removal. Coarse FastPM32³ fails9.28% and joint32→64 refinement fails7.52%; separate source mesh64→128, particles32→64, time and MPI, all within existing caps. Final source matches exact plane theory0.516% and external reference0.187%, with correct nonlinear sign. Kernel physics unchanged. Scope remains plane-symmetric and band-limited; next is the frozen3D comparison, not an unfiltered-grid/sky or release claim.

##2026-12-17 — batch12: fixed-band3D source acceptance

Four-mode growing initial displacement; all16 independent modes0<|q|²≤4 retained. Reference spatial/time/derivative gates passed before source import. Final64³ particles/128³ source mesh/.0025 step passes5% source/power and all separate refinement/MPI bounds. Coarse controls also pass. No kernel changes. Next: nonlinear projection of only the accepted band, followed by volume/ensemble and release-scope review. Source acceptance and suitability clarifications were frozen before outputs; all evidence retained.

##2026-12-17 — batch13: bounded nonlinear projection

All16 accepted source modes, five native epochs and ell2..30 remain fixed. Independent direct-ray/Bessel reference passes before native maps. Final128³/16 radial/192 angular/MPI1,2,4 passes map/harmonic1%, auto/cross5% and all refinement bounds. Inputs unchanged; no native-kernel change. Next assess missing long modes and Gaussian ensemble uncertainty, then choose defensible experimental release scope without claiming production cosmological validation.

##2026-12-17 — batch14: experimental release scope

CAMB finite-k missing-mode and fixed-seed Gaussian ensemble controls pass.400Mpc/h misses≈99% quadrupole power in tested broad windows; the finite-band nonlinear fixture cannot certify production cosmological maps. Proceed to review experimental source/ordinary-PM/offline APIs. Keep production volume/resolution/seed campaigns, streaming and modified-FastPM/COLA validation open. No claim of full research-project completion. Syntax/report-serialization failures retained; corrected identical-parameter run passes.
