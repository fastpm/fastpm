# Gate6e / batch13 — nonlinear finite-band projection PASS

2026-12-17, Asia/Tokyo. Evidence: `validation/nonlinear-sky-20261217/`.
The existing native offline ray executable agrees with independently integrated
nonlinear Fourier sources, with spatial/radial/angular/MPI refinement passing.
This is a matched deterministic periodic fixture, not a cosmological sky or
ensemble claim. No native source or ray-kernel change was needed.

## Fixed observable

Use all16 source modes accepted in gate6d,0<|q|²≤4, L400Mpc/h. Reconstruct
meshes from the final128³-source-grid coefficients; preserve original unfiltered
fields. The independent source comes from external particle-potential time
differences, not FastPM momentum. Five native epochs define the exact window
[.6737661657999388,.7298944737614708]. Observer=(.37,.43,.51)L at a=1;
flat radiation-freeΩm=.3,h=.7. Periodic repetition is explicit and intentional.

The observable is unattenuated dimensionless ΔT/T, with no Tcmb multiplier.
Reference rays integrate the Fourier sum with independent Gauss–Legendre
quadrature, using linear source interpolation in ln(a). Independent spherical
Bessel harmonics cross-check direct sky integration. The matched density-shell
cross spectrum uses external particle-density modes at the middle epoch.
Each map removes its own monopole/dipole; spectra test every ell2..30. All29
multipoles exceed the frozen auto-power floor; no multipoles were discarded.

## Independent reference checks

Nine reference checks pass before native execution:

- Direct sky / Bessel harmonic closure≤5.993e-13 in relative band RMS.
- Radial quadrature32→64 nodes per segment: map6.329e-16,
  harmonics1.956e-16 (<0.1%).
- Angular128→192 polar nodes: auto change1.763e-12,
  normalized cross change9.319e-13 (<0.1%).
- Linear→cubic source-time interpolation changes the cleaned map0.00552%
  (<0.2%). This is a sensitivity check; linear remains the primary observable.
- Fast separable harmonic transform agrees with direct harmonic summation
  within1.449e-15 absolute error on an independent angular control.

Reference code ran7.73s. Its numerical integration precision does not erase
upstream source uncertainty: gate6d reference spatial change was0.427% in its
fixed source band. No exact late-time3D analytical truth is assumed.

## Native accuracy and refinement

Final:128³ mesh,16 radial intervals per source-time segment,192 Gauss–Legendre
polar nodes ×384 azimuth samples=73728 rays. MPI1/2/4. The six planned native
configurations all pass their accuracy checks.

| Check | Measured maximum | Frozen bound |
|---|---:|---:|
|Final cleaned map RMS residual|0.0589151%|1%|
|Final ell2..30 harmonic RMS residual|0.0559578%|1%|
|Final auto-spectrum relative error|0.676326%|5%|
|Final density-cross error /√(TT·dd)|0.307585%|5%|
|Spatial64→128 map / harmonic change|0.075228% /0.069915%|1%|
|Radial8→16 map / harmonic change|0.037457% /0.037478%|0.5%|
|Angular128→192 harmonic change|0.0005768%|0.1%|
|Angular auto / normalized cross change|0.011926% /0.005321%|0.1%|
|MPI1→2/4 raw-map maximum difference / reference maximum|1.794e-16|1e-5|

Cross errors use√(C_TT,ref C_dd,ref), avoiding division by a nearly zero cross
spectrum. Spatial/radial maps use identical directions; angular comparison
uses harmonics/spectra because ray sets differ. Fourier mesh reconstruction,
ordered epochs, unit rays, metadata and input SHA controls all pass. Source
inputs match the archived batch12 checksums. The semilinear sky is independently
projected for interpretation; it is not mislabeled as native full output.

## Evidence and reproduction

- `reference-metrics.json`, `projection-convergence.json`: authoritative gates.
- `input-coefficients.npz`, `source-provenance.json`, versioned native input
  bundles with checksums, per-run maps/metadata/harmonics/metrics/logs.
- Visually inspected plots: `maps.png`, `spectra.png`,
  `projection-validation.png`, `reference-validation.png`.
- Native six-run wall total13.10s, peak sampled aggregate RSS236.77MiB;
  maximum sum-rank peak227.64MiB. Python preparation/analysis is additional.
  Evidence≈221MB, below2GiB. One run at a time, MPI≤4; no paid/cluster compute.

From the checkout, with the existing optional Python/MPI environment:

```sh
python tests/validate-isw-nonlinear-sky-reference.py --root FRESH_ROOT --source GATE6D_ROOT
python tests/validate-isw-nonlinear-sky.py --root FRESH_ROOT --mpiexec MPIEXEC
python tests/check-isw-nonlinear-sky.py FRESH_ROOT
```

The second command refuses an unaccepted reference. Exact native commands,
resource measurements, manifests and source inputs are preserved per run.
Set BLAS thread counts to1 for these bounded reference calculations. Existing
outputs are not overwritten by native map publication.

## Review and next batch

This closes the bounded independent nonlinear source→projection control.
The architecture remains sound for experimental library/offline reference APIs.
Next: quantify missing long modes and ensemble uncertainty, explicitly separate
that assessment from a nonlinear cosmological simulation campaign, and decide
the defensible release scope before final API/diff/CI/PR review. General
cosmological nonlinear maps, production streaming and all-scale accuracy remain
unvalidated. Remote CI and upstream PR remain open.
