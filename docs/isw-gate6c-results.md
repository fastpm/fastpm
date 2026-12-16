# Batch11 / gate6c — independent nonlinear plane-source match

**PASS for the first two harmonics of a single-stream, plane-symmetric fixture.**
This is an external nonlinear source comparison with an exact physical control,
not a generic3D, shell-crossed, unfiltered-grid or nonlinear-sky pass.

## Physical result

The full density–momentum source agrees with exact pre-shell-crossing plane
collapse theory to0.5157% and independently differenced gevolution particle
potentials to0.1862%. The five central epochs span a≈.67276–.72880; the accepted
modes are m=1,2, k≤.03141593h/Mpc in a400Mpc/h periodic box. Cosmology is flat,
radiation-free Ωm=.3,h=.7. The present-day displacement amplitude is.5, with
exact plane ICs at a=.4. This is a deliberately nonlinear control, not a
cosmological power-spectrum realization.

The second harmonic has a negative full source, as required by exact theory;
the semilinear density-only approximation gives the opposite sign. Thus the
comparison tests a consequential nonlinear contribution. The source kernel was
not changed for this batch; new code adds an optional independent-fixture
import diagnostic and reproducible validators.

## Independent reference and frozen refinements

The exact plane solution x=q−A(a)sin(kq)/k gives δ_m=2J_m(mA),
δ'_m=2mAfJ'_m(mA), and S_m=3Ωm(δ_m−δ'_m)/(aR_H²m²k²).
Independent Lagrangian quadrature agrees with these identities to1.57e-12.
Plane exactness before shell crossing and its use in numerical testing are
established in [Taruya & Colombi2017](https://academic.oup.com/mnras/article/470/4/4858/3869257)
and [Hahn, Abel & Kaehler2013](https://academic.oup.com/mnras/article/434/2/1171/1064908).

Unmodified gevolution runs on the calibrated MPI4 (2×2) configuration. Its
positions and synchronized velocities are converted using the batch10 contract.
The accepted independent source uses only its particle positions: directly sum
the declared Fourier density modes, apply continuum Poisson, and differentiate
potentials over native output times. It uses neither FastPM source code nor
velocities in the reference derivative. The final reference source agrees with
exact theory to0.4937%; its particle/mesh and time changes are1.988% and0.0222%,
within unchanged3%/1% bounds. Three-point vs five-point derivative change is
0.0417% on the final fixture, below1%.

Final FastPM configuration:64³ external particles,128³ source mesh, reference
step limit.0025. Separately measured changes:

| Control | Measured relative change | Frozen bound |
|---|---:|---:|
| Source mesh64→128, fixed particles/time |1.3503%|3%|
| Particles32³→64³, fixed mesh/time |1.9240%|3%|
| External step.005→.0025, fixed particles/mesh |0.01461%|1%|
| FastPM MPI1→2 and1→4 |exactly identical in this fixture|1e-5|

Both resolved coefficients and the complete diagnostic source arrays are
identical across those MPI runs. This does not assert bitwise identity for
arbitrary3D fields. Minimum accepted source/reference correlation is
0.999999259 (>0.995). Every primary mode at every central epoch passes the
unchanged5% theory and reference bounds.

## Import implementation and validation

`tests/testiswreference.c` reads a bounded versioned particle fixture, assigns
particles by PM ownership, sets both clocks to the supplied epoch, paints
physical density/momentum and calls the existing source APIs. It writes six
canonical XYZ-order float64 diagnostic fields: δ,px,py,pz,full source and
semilinear source. Input is already physical km/s; no internal FastPM velocity
conversion is applied again. It is a test format, not a production restart/IC API.

Exact float64 fixture roundtrip and unchanged input SHA256 checks pass. Native
painting agrees with independent NumPy CIC to3.78e-7 of the field amplitude,
below2e-6. Same-mesh density modes match external rhoN to<6e-7, below1e-4.
Full build and diff whitespace checks pass. Source physics remains unchanged.

## Retained failures and scope revisions

The original coarse HDF5 grid-potential reference fails the5% source bound:
13.384% at32³ and7.731% at64³. Depositing EXACT analytic plane particles with
CIC reproduces a14.229% coarse derivative bias without any N-body evolution.
Finite-particle grid assignment can corrupt a small time derivative even when
density is accurate. These grid-reference failures remain unresolved and are
not counted as passes. The amended direct-particle Fourier reference was
frozen before inspecting64³ nonlinear results, independently calibrated, and
validated under the same error limits. Both estimators are retained side by side.

FastPM's coarse32³ source also fails (9.277% vs theory); the joint32→64
particle/mesh change7.520% fails its3% bound. The already allowed128³ source
mesh separates particle, mesh and time errors; the final controls above pass.
No mode was dropped, amplitude fitted or tolerance relaxed. Failures, exact
amendments and original checker versions remain in the evidence directory.

## Cost, reproduction and next step

Three external simulations took749.39s total, maximum sampled aggregate RSS
240.7MiB. All source diagnostics, including the failed coarse run, took26.76s;
maximum sum of rank peak RSS431.8MiB. Evidence is about3.0GiB, within4GiB.
Logs record per-run commands, compiler flags, configuration, clock/units,
resources, metrics, source snapshots and file checksums.

Evidence root: `validation/gevolution-plane-20261217/` from the project folder.
Primary records: `source-convergence.json`, `reference-convergence.json`,
`frozen-plan.md`, amendments and `estimator-review.md`. Plots:
`reference-convergence.png`, `matched-source.png`, `source-validation.png`.
Repository runners are `validate-isw-gevolution-plane.py`,
`check-isw-gevolution-plane.py`, `validate-isw-reference-source.py` and their
reference/source convergence checkers. External setup is documented in batch10.
Always use fresh output directories and run prerequisites first.

Next bounded scientific batch: generalize the independent source comparison to
three-dimensional structure with mixed Fourier modes and nontrivial momentum
components. Then assess a matched nonlinear projection, cosmological volume/
ensemble limitations and release readiness. The plane result does not close
those requirements; remote CI and PR remain open. The original grid-aliasing
failure also prohibits an unfiltered-grid map claim.
