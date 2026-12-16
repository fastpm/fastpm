# Gate6d / batch12 — independent three-dimensional source PASS

2026-12-17, Asia/Tokyo. Evidence: `validation/gevolution-3d-20261217/`
relative to the project root. All22 final source/import/refinement checks pass,
as do the independent reference checks. This extends the plane control to a
fixed3D nonlinear fixture; it does not establish cosmological sky/ensemble or
all-scale accuracy. No source-kernel changes were needed.

## Fixture and independence

Unmodified pinned gevolution Newtonian MPI4(2×2), as calibrated in batch10.
Flat radiation-free Ωm=.3,h=.7; L400Mpc/h. Start at a=.2 with centered lattice
particles displaced by four growing Zel’dovich modes:
q=(1,0,0),(0,1,0),(0,0,1),(1,1,1); present linear amplitudes(.6,.5,.4,.3),
phases(.2,.7,1.1,1.7). These are specified initial data, not an exact late-time
3D solution. Initial conservative Jacobian bound0.5394>0; binary/unit/count
controls pass. Initial finite-difference density evolution agrees with
continuity within1.28e-9. Independent axis/sign and irregular-time derivative
controls also pass.

Primary band: every independent complex mode with0<|q|²≤4, first nonzero
component positive.16 modes, shell populations3,6,4,3; k≤.03141593h/Mpc.
Nine requested epochs .7exp(.02j), j=-4..4; five central actual fine epochs
.6737662,.6873795,.7012682,.7154380,.7298945. No favorable-mode selection.

Reference: direct Fourier sum of external particle positions → continuum
Poisson potential → independent five-point derivative in ln(a). Neither
FastPM momentum nor its source kernel enters this reference. The failed grid
potential derivative from batch11 remains unaccepted. Independently saved
grid density/potential modes still check lattice Poisson and coordinate order.

## Reference acceptance

| Check | Maximum result | Frozen bound |
|---|---:|---:|
|32³→64³ particle/force change, source band RMS|0.426689%|3%|
|Time step.005→.0025, source band RMS|0.00056284%|1%|
|Three vs five-point derivative|0.014010%|1%|
|Cubic vs linear epoch matching|0.00092963%|0.2%|
|Fine Poisson closure|1.07e-15|1e-5|
|Fine mass error|2.23e-16|1e-6|
|Fine header/background clock error|5.08e-8|1e-6|

Epoch matching uses cubic interpolation in ln(a), checked against piecewise
linear interpolation; the time-refinement first endpoint slightly extrapolates.
Maximum paired ln(a) offset0.000434866. Fine max|Phi/c²|=.0006881 and
max native speed/c=.012881 meet the pre-analysis suitability ceilings .01/.1.
These ceilings do not claim relativistic accuracy. At the central fine epoch,
mesh density contrast RMS=.707 and maximum13.93; no shell-crossing assertion.

## FastPM matching and acceptance

The existing `testiswreference` diagnostic imports the same particles with
physical km/s, the independently calibrated half-kick synchronization, native
a and exact float64 binary roundtrip. It paints density and three momentum
components and calls the existing full/semilinear source APIs. Six real fields
and all complex band coefficients are retained. Input hashes remain unchanged.

| Check | Maximum/worst result | Frozen bound |
|---|---:|---:|
|Final source band RMS versus independent reference|0.0285575%|5%|
|Final shell-power error, all four shells/all five epochs|0.180789%|5%|
|Minimum final band correlation|0.9999999928|>0.995|
|Independent NumPy CIC closure|3.921e-7|2e-6|
|Same64³ grid density closure|4.406e-9|1e-4|
|Source mesh64→128, fixed64³ particles|0.0929545%|3%|
|Particles32→64, fixed128³ source mesh|0.427067%|3%|
|Time refinement of matched source|0.00084546%|1%|
|MPI1→2/4 mode-coefficient change|2.583e-8|1e-5|
|MPI1→2/4 full source-array maximum error|1.809e-7|1e-5|

Final configuration:64³ particles,128³ source mesh, external step.0025,
MPI1/2/4. All planned coarse accuracy checks also pass. The pre-output contract
permits retained coarse accuracy failures to be resolved only through the
frozen refinement; no such failure occurred here. All shells lie above the
frozen1e-8 power floor. Semilinear band residual51.5–57.9% demonstrates that
this fixture tests the nonlinear momentum contribution, not only a linear limit.

## Outputs, cost and reproduction

- `reference-convergence.json`, `source-convergence.json`: authoritative gates.
- Per-run `3d-reference.npz`, `source-modes.npz`, import/source metrics and hashes.
- Plots: `spatial-interpretation.png`, `reference-convergence.png`,
  `matched-source.png`, `source-validation.png`; all visually inspected.
- Frozen plan, suitability/acceptance clarifications, original ICs/settings,
  scripts, revision/dirty diff, package list and checksum manifest retained.
- External runs231.16+431.05+896.99=1559.20s; peak aggregate RSS240.35MiB.
  Native FastPM diagnostic calls26.76s total; max sum-rank peak432.64MiB.
  Python orchestration/analysis time is additional, not included in native timing.
  Evidence≈3.20GB, within4GiB. No paid/cluster compute; MPI≤4, sequential runs.

Fresh-directory reference runner:
`tests/validate-isw-gevolution-3d.py --root ROOT --reference CALIBRATED_ROOT --plane PLANE_ROOT --n 32 --step .005`
(repeat64/.005 and64/.0025 with fresh per-run directories).
Run `tests/check-isw-gevolution-3d.py RUN` after each, then `ROOT --convergence`.
Only after acceptance run `tests/validate-isw-reference-3d-source.py` with
`--reference RUN --output FRESH --mpiexec MPI --mesh 64|128 --ranks 1|2|4`.
Exact executed commands are recorded in the two driver JSONs and per-run logs.
The source-convergence checker is `tests/check-isw-reference-3d-convergence.py`.
Pinned dependency/setup provenance is in batch10; no external code is vendored.

## Review and next step

The native source kernel SHA256 remains
cd60c60399bbef634f2996921b948d2542db131deea6a0fe0b9f9559906c150a,
identical to batch09. Original plane/grid failures are preserved separately.
The source → rays → spectra plan remains sound. Next: a band-limited nonlinear
projection against direct independent Fourier-ray integration, then explicit
volume/ensemble assessment and release review. Generic nonlinear sky accuracy,
production streaming, cosmological ensemble convergence, remote CI and PR
remain open. Read the frozen next batch plan before proceeding.
