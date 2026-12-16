# Gate7 / batch15 — experimental contribution review

2026-12-17, Asia/Tokyo. Local review and expanded CI-equivalent controls PASS.
Remote branch/CI/PR actions are pending; they are separate release gates.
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

## Next gate

Publish the reviewed candidate branch, observe remote CI, fix any concrete
platform failure and rerun its affected controls. Create the requested draft
PR after applicable gates pass if an authenticated API/browser is available.
Update this record with observed outcomes, not intended actions.
