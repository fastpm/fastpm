# Gate6e / batch13 — frozen nonlinear finite-band projection

Prerequisite: gate6d source PASS and batch12 recorded in the native deck.
Standing user authorization continues. This tests the existing offline ray
workflow with independently validated nonlinear sources. It is not a
cosmological sky/volume/ensemble validation or a production streaming claim.

## Fixed data and observable

Use the final gate6d64³-particle/.0025 reference and matched FastPM source,
all16 independent modes0<|q|²≤4, with no mode selection. Reconstruct real source
meshes from their saved complex coefficients, preserving the FFT convention
f(x)=Re Σ c_q exp(ik_q·x). Keep original unfiltered fields intact. The primary
FastPM source uses the128³ source-mesh coefficients. Independently reconstruct
external reference source along rays directly from external particle-potential
derivatives; no C interpolator in the external reference.

Use all five native central scale factors from the final3D fixture, with the
integration window exactly their first/last values (~.673766..729894).
Observer=(.37,.43,.51)L at a=1; L400Mpc/h, flat radiation-freeΩm=.3,h=.7.
Distances come from independent high-accuracy background quadrature, matched to
the existing native executable. Periodic box repetition is intentional and
explicit. Outputs are dimensionless ΔT/T, without visibility or Tcmb factors.

Directions: Gauss–Legendre polar quadrature with128 and192 nodes, twice as many
uniform azimuth samples. Fixed ell2..30; remove identical monopole/dipole for
map and harmonic comparisons. Reference direct ray integral uses Gauss–Legendre
32→64 nodes per source-time segment, with source coefficients linear in ln(a)
for the primary matched observable. Cubic source-time interpolation is an
independent sensitivity check, not silently substituted into the primary.

Reference density shell: direct external particle-density modes at the middle
native epoch, sampled at its observer distance in the same fixed band.
Compare ISW auto power and cross power with that density shell. This is a
matched deterministic field, not a cosmological ensemble expectation.

## Acceptance and sequence

1. Verify Fourier reconstruction/roundtrip and manifest checksums, source
   epoch/order/units, finite rays and input SHA preservation before C execution.
   Independent map quadrature32→64: map/harmonic bandRMS<0.1%; angular128→192
   auto/cross changes<0.1% under the normalization below. Linear→cubic time
   sensitivity map bandRMS<0.2%. If reference fails, stop C acceptance.
2. Native projection mesh64→128, holding final source coefficients fixed;
   radial intervals8→16; angular128→192. Freeze final128³/16/192. Require
   spatial map/harmonic change<1%, radial<0.5%, angular<0.1%.
3. At final resolution require mapRMS and ell2..30 harmonicRMS residuals<1%,
   auto power errors<5% at every accepted ell. Auto relative-power floor:
   reference C_ell≥1e-8 of its maximum over ell2..30; below floor report absolute
   residual and exclude only the relative claim.
   Cross error at every ell: |C_Td−C_Td,ref|/sqrt(C_TT,ref C_dd,ref)<5%,
   avoiding ill-defined division by a near-zero cross spectrum.
4. MPI1/2/4 maps: max absolute difference / max reference map amplitude<1e-5.
   Preserve all coarse failures and original reference uncertainty. Plot
   nonlinear-vs-semilinear maps/power as interpretation, not a new pass criterion.

Required plots: independent/full/semilinear sky panels with common scaling;
map/harmonic residuals; auto/cross spectra and normalized errors; separated
spatial/radial/angular/MPI controls. Source code, exact data paths/hashes,
metadata, commands, times, memory and all failures go in a fresh evidence root.
After review, update docs/permanent overview and append batch13 cover/progress.

## Cost and next review

One native run at a time, MPI≤4, mesh≤128, rays≤73728, radial≤16 (existing
executable limits). Bound each run180s and aggregate RSS4GiB; reference Python
analysis≤4GiB and10min per configuration. Evidence cap2GiB; preserve source
inputs through checksums and original batch12 paths, with fresh filtered
bundles. Estimate a few minutes based on gate5c, reassess on observed cost.

Only after pass: explicit cosmological missing-mode/ensemble assessment and
release-scope review. This finite-band fixture cannot certify a general
nonlinear cosmological sky. Remote CI and upstream PR remain open.
