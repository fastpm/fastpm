# Gate7 / batch15 — experimental contribution review

2026-12-17, Asia/Tokyo. Local review and expanded CI-equivalent controls PASS.
Candidate99b96827 is published to `liuxx479/fastpm:codex/isw-effect`.
The fork workflow is now active. Linux validation is pending. No PR is open.
Production cosmological science is still open. Evidence:
`validation/contribution-review-20261217/` relative to the project root.

## Review and changes

Reviewed the public units, signs, zero/Nyquist behavior, MPI collectives,
input/output ownership and bounded file publication path. No scientific native
kernel change was required. Hashes match the accepted source/ray/offline evidence.
The legacy density-only CLI remains disabled and prior commits are preserved.

One portability defect was identified before the fix: the offline-invalid-input
checker requested `examples/isw`, while the repository contains `Examples/isw`.
An exact-case path audit failed and was saved. The corrected import passes the
path audit and all29 runtime controls. This Mac's filesystem hid the original
Linux portability defect; local success is not represented as a Linux run.

Added a bounded CI runner using existing independent references, exact signed/
null offline integrals and invalid-input controls. CI now selects slash-containing
branch names and the actual upstream `master` PR target instead of the literal
`$default-branch` placeholder. The API guide, README, validation index and PR
text state the measured ranges and remaining production work. Six unchanged
scientific figures with hashes accompany the source contribution.

## Local validation

- Final build PASS; `git diff --check` PASS; all51 Python sources parse.
-258 manufactured source cases pass on16³ with MPI1/4 (the full earlier matrix
  remains774). Source checks retain independent analytic/NumPy references.
-60 sampler groups and2688 ray results pass over16³..128³, MPI1/2/4.
  Radial/time/spatial convergence orders2.000/1.999/1.988; maximum final scaled
  ray error0.02464%, below0.1%.
- Six exact signed/null offline controls pass on MPI1/4;29 invalid-input/path
  controls pass on MPI2, including existing-output preservation.
- Basic ISW and state invalid-input tests pass on MPI1/4.
- The previously accepted11 active upstream shell suites are retained. No native
  solver implementation changed in this review; remote Linux CI will provide
  an additional platform check. Optional upstream-skipped suites remain unclaimed.

## Packaging, licenses and access

New code follows the existing FastPM GPLv3 distribution. No CAMB/gevolution/
LATfield2 source, environment, executable, particle snapshot or multi-GB archive
is included. External pins and license limitations remain in the reference
reports; no unverified third-party license is assumed. Selected figures are
project-generated outputs with provenance, not copied publication figures.
SSH authentication to the existing liuxx479 fork succeeds. HTTPS API credentials
are unavailable. Upstream master remains15b6c4fd; the fork contribution branch
currently ends at the preserved prior HEADfb79f4c9. No force push is needed.

## Initial remote outcome

The fast-forward push succeeded fromfb79f4c9 to99b96827; no force push or history
rewrite. The public API reports zero workflow runs and the signed-in browser
confirms Actions is disabled on the fork. Automatic approval review rejected
enabling Actions because that persistent code-execution/resource setting needs
specific authorization. The user has been asked; the setting remains disabled.
No attempt was made to bypass the rejection through another interface or by
triggering an upstream workflow. Browser authentication is available for the
future requested PR once its prerequisites pass.

The local CI-equivalent run took24.80s. Source/ray native peak sum-rank RSS was
at most84.6MiB; this is not a complete Python process-tree peak measurement.
No physics thresholds changed. The package has six plots totaling0.802MB;
raw scientific evidence and all failed runs remain outside the repository.

## Linux validation retry

The user enabled Actions. GitHub reports the main workflow active with no
prior branch runs at 0e6820ea. This documentation push triggers the first
Linux run on the unchanged scientific implementation. After it passes, create
the experimental draft PR. No automatic merge. Production cosmological science
remains a separate open campaign; see the project plan and volume assessment.


## Documentation verification

Native deck updated through batch15 (112 slides); zero structural issues and
all10 changed/new pages visually checked.102 untouched historical pages are
pixel-identical. Evidence and selected plot hashes are preserved. The original
plan remains sound for an experimental contribution; production science remains
explicitly outside the current validation claim.
