# Gate6d — frozen three-dimensional source comparison

Prerequisite: gate6c passes its explicit two-mode plane scope. Standing user
authorization continues to this next bounded batch after recording batch11.
The purpose is to test genuinely3D density/momentum, mixed modes and MPI
ownership with an independent evolving reference. No sky/ensemble or production
claim follows automatically.

## Fixed fixture and independent observable

Use the calibrated unmodified gevolution Newtonian MPI4(2×2) reference, L400Mpc/h,
flat radiation-free Ωm=.3,h=.7. Initial a=.2, a centered particle lattice, with
four growing displacement modes q=(1,0,0),(0,1,0),(0,0,1),(1,1,1), present-day
linear-density amplitudes(.6,.5,.4,.3), phases(.2,.7,1.1,1.7)radians.
Ψ=−D(a) Σ A_q sin(k_q·Q+phase_q) k_q/k_q² and v=aHfΨ.
These are explicit Zel'dovich initial data, not an exact late-time3D solution
or a precision cosmological IC prescription. The conservative initial Jacobian
bound1−D(.2)Σ|A_q| must be positive. Preserve a diagnostic density contrast and
nonlinear-vs-semilinear source difference; do not assume shell-crossing status.

Use the same nine requested epochs a_j=.7exp(.02j), j=−4,...,4 and actual native
output times. External refinements:32³/.005,64³/.005,64³/.0025. The accepted
reference estimator directly sums external particle Fourier density modes,
solves continuum Poisson and uses five-point derivatives in ln(a). It uses no
FastPM source code or velocities. The previously failed gridded-potential
estimator remains a diagnostic, not an accepted reference.

Freeze the primary modes: ALL independent positive-half-space integer triplets
with0<|q|²≤4 (first nonzero component positive), including mixed and negative
components. These form shells |q|²=1,2,3,4. Include every primary mode; do not
select those that agree. All five central epochs are tested. Report per-mode
complex residuals, shell powers, cross correlation and field-band residuals.
For shell power ratios, a shell below1e-8 of that epoch's maximum reference
shell power is reported with absolute residual and explicitly excluded from a
relative shell claim; this floor is fixed before outputs, not tuned afterward.

## Acceptance and sequence

1. Verify IC binary roundtrip, mass/counts, finite weak-field/Newtonian settings,
   nonzero transverse components and conservative initial Jacobian bound.
2. Reference-only convergence: particle/force32→64 band-RMS source change<3%,
   time.005→.0025<1%, three-vs-five-point derivative<1%. Compare normalized
   results at corresponding requested outputs using actual times; interpolate
   the finer reference to coarse epochs when necessary, documenting interpolation
   and checking it against a second-order alternative (<0.2% band RMS).
   Independent Poisson closure of saved density/potential modes<1e-5;
   mass<1e-6 and header/background clock mismatch<1e-6.
3. Only after reference acceptance, import those same synchronized particles
   into the existing bounded FastPM diagnostic. NumPy CIC closure<2e-6,
   same-mesh external density band-RMS closure<1e-4, exact float64 fixture
   roundtrip, input SHA unchanged. Physical km/s and native a as in batch11.
4. For each central epoch require FastPM/source-reference band-RMS residual<5%,
   correlation>.995 and each accepted shell's source-power error<5%.
   No analytic late-time3D truth is assumed; reference numerical uncertainty
   and comparison to the semilinear approximation are reported separately.
5. Separate source mesh64→128 at fixed64³ particles (<3% band RMS), particles
   32→64 at fixed128³ source mesh (<3%), external time-step change (<1%), and
   FastPM MPI1/2/4 invariance (<1e-5, both mode coefficients and full source).
   Preserve coarse failures; further refinement needs an explicit bounded
   amendment, not relaxed tolerances.

Required plots: 3D density slice and velocity/source interpretation; reference
mesh/time/derivative changes; source power and residual/correlation by shell;
full-vs-semilinear difference; separated convergence and MPI. Preserve source,
settings, original data, run commands and failures. Update docs/permanent deck
and append a significant-batch cover/progress record after review.

## Cost and scope

One simulation at a time, MPI≤4, sampled aggregate RSS≤4GiB. Based on measured
~1.6s/cycle at64³, allow10min for32³ and25min for64³ (fine≈530cycles), estimated
three-run total20–25min. Source diagnostics≤128³, each≤3min/4GiB. Evidence cap
4GiB; preserve all failures. No cluster, paid compute or author contact.

This is a deterministic3D nonlinear stress fixture, not a cosmological ensemble,
missing-long-mode study, HEALPix survey or all-scale RS validation. Next only
if accepted: matched nonlinear projection and an explicit volume/ensemble
assessment, then release review. Remote CI and PR remain open.
