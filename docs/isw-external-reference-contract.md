# Gate6: reference acquisition and matching contract

Status: **bounded nonlinear source and projection pass; production cosmological sky/ensemble gates open**. The linear CAMB gate and local analytic/source controls remain valid. The unmodified gevolution MPI4 reference now passes linear/unit/mesh/time calibration (batch10); batch11 additionally passes the fixed two-harmonic nonlinear plane-source comparison against exact theory and direct-particle potential differences. Its gridded-potential failures remain unresolved; batch12 additionally passes the fixed16-mode3D source comparison. Batch13 passes the corresponding fixed-band nonlinear map/auto/cross comparison. Production cosmological sky/ensemble validation remains open. See the archived compatibility review in `../validation/reference-scout-20261217/compatibility-review.md` relative to the checkout's parent project folder.

## Preferred smallest useful fixture

Obtain a periodic simulation cube or matched lightcone with enough information to reproduce an independently computed Eulerian potential derivative and its projection:

- Pinned code/version, provenance, license/use permission and checksum manifest.
- Cosmology, IC realization or ensemble statistics, gauge/potential convention, length/time/velocity units and normalization.
- At least three neighboring synchronized outputs for a central potential finite-difference check; preferably multiple times across the intended sky window. Positions/velocities plus masses, or canonical density/momentum/potential meshes with assignment/FFT conventions.
- Independent source arrays or numerical source power/cross-power and uncertainty estimates, together with its numerical refinements. If only maps are supplied: observer, periodic/replica policy, angular ordering/resolution, radial/time interpolation, window/visibility, monopole/dipole treatment, temperature normalization and numeric spectra.
- Mesh/particle resolution, box and finite-volume mask, sample/ensemble covariance, and a stated resolved nonlinear range. Published plot images alone cannot establish a percent-level acceptance bound.

Start with the common supported physics: flat LCDM without massive neutrinos. The offline executable is presently frozen to Ωm=.3,h=.7,.5≤a≤1. If a reference uses another cosmology/window, first extend and independently validate those controls. Do not rescale a nonlinear reference casually or change the observable after inspecting residuals.

## Comparison sequence

1. Freeze all metadata and an independent conversion test; verify exact file layout, units and time clocks.
2. Check Poisson normalization and the linear limit before comparing nonlinear source fields.
3. Compare full density–momentum source with reference source / independently differenced potentials: residual power, correlation and source-to-linear ratio vs k and time. Separate assignment, time-step and particle/mesh effects.
4. Only after source acceptance, compare matched maps and ISW auto/cross spectra; quantify radial/angular/box refinements and reference uncertainty. Use paired-realization errors where available; otherwise account for ensemble/sample variance.
5. Freeze numerical thresholds and masks from independent reference convergence and uncertainty before acceptance runs. Retain failed/coarse results. The previously proposed5% resolved-spectrum goal is not a blanket threshold for arbitrary nonlinear data.
6. After scientific acceptance, finish local/remote release checks and assemble the PR with reproducible commands and explicit validated ranges.

## Practical paths

- Recover a compatible published Cai/DEMNUni fixture through a working public mirror or data provided by its owner. The historical Cai URL returned404 in this environment; no claim is made that all copies are unavailable.
- Obtain a gevolution metric-lightcone fixture with background/cycle/shell metadata and appropriate time coverage. Its map-maker uses a potential-difference approach, providing a useful independent algorithm after conversion and observable matching.
- Generate an independent simulation campaign locally or on an approved allocation. This requires its own IC-matching, dependency/build, Newtonian/gauge, refinement and cost plan. A tiny arbitrary run is a development smoke test, not agreement with a published cosmological benchmark.

No author contact, external message, paid run or PR has been performed. The remaining question is the reference fixture/campaign, not permission to repeat already authorized local tests.
