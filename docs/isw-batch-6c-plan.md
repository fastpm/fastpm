# Gate6c — frozen matched nonlinear plane-source plan

Gate6b passed independent gevolution linear, mesh and time controls within its
documented4-rank reference scope. Standing authorization advances this batch,
with the following criteria frozen before nonlinear output. This batch adds an
external nonlinear source benchmark, not a cosmological ensemble or full-sky RS
claim. The source kernel's continuum operator must be compared explicitly with
the reference's lattice operator; no silent correction or fitted normalization.

## Independent physical control

Use a periodic plane wave in a400Mpc/h box with the same radiation-free
Ωm=.3,h=.7 cosmology. Start from a=.1 growing-mode particles. Increase the
present-day displacement amplitude from .005 to .5, remaining before shell
crossing. In plane symmetry the Zel'dovich solution is exact until shell
crossing; see Taruya & Colombi2017,
https://academic.oup.com/mnras/article/470/4/4858/3869257 and the numerical
plane-wave tests in Hahn, Abel & Kaehler2013,
https://academic.oup.com/mnras/article/434/2/1171/1064908 .
This gives an analytic nonlinear control in addition to the independent code.
It does not establish multistream or generic3D nonlinear accuracy.

For x=q−A(a)sin(kq)/k, A=.5D(a), the continuum density cosine coefficient at
harmonic m is δ_m=2J_m(mA). Its logarithmic derivative is
δ'_m=2mAf J'_m(mA). With C=3Ωm/(2R_H²), the potential coefficient is
−C δ_m/[a(mk)²], and S_m=2C(δ_m−δ'_m)/[a(mk)²]. Verify these identities
against direct independent Lagrangian quadrature before external comparisons.

## Matching and validation sequence

1. Freeze requested neighboring times, steps, particle/mesh refinements and
   cost based on measured linear-reference runtime. Save native output times;
   synchronize native velocities with the documented half-kick conversion.
2. Validate external particle density/velocity harmonics against exact plane
   theory. Measure reference mesh/time convergence before using finite-difference
   source estimates. Keep CIC and discrete-Poisson effects explicit.
3. Import the same synchronized particles into a bounded FastPM diagnostic,
   paint density/momentum, call the native source API, preserve original data,
   and verify independent binary/unit/painting closure and MPI1/2/4 invariance.
4. Compare native FastPM source harmonics with analytic S and independently
   differenced external potential harmonics. Record signed errors, correlation,
   nonlinear harmonic content, time/mesh/particle refinements and limitations.
5. Only after source acceptance consider a matched limited-band projection;
   generic3D fields, missing long modes, ensembles and production scale remain
   separate open requirements. Keep PR on hold until its stated prerequisites.

This is a frozen acceptance plan, not a passed gate. Numerical bounds and masks
below are fixed before inspecting nonlinear outputs.

## Frozen concrete campaign

The measured64³/.02 linear run took215s for116 cycles. To keep nonlinear
validation bounded, initialize the EXACT plane solution at a=.4 (rather than
re-evolving the early linear era from .1). A=.5D(.4) is already nonlinear but
single-stream; this is valid because the plane solution is exact before crossing.
Use32³/.005,64³/.005,64³/.0025; reference MPI4 with2×2 decomposition. Request
nine outputs a_j=.7 exp(.02j), j=−4,...,4. Actual native epochs are authoritative.
At most10min per32³ run and15min per64³ run, sampled RSS≤4GiB, one simulation
at a time; expected three-run total about15min. Source diagnostics≤128³ mesh,
MPI≤4, per-run≤4GiB/3min. Total evidence≤4GiB, excluding isolated dependencies.

Freeze the primary resolved harmonics BEFORE execution: m=1,2 along the wave,
k≤.03141593 h/Mpc; m=3,...,8 are retained diagnostics, not acceptance claims.
For every output, fine particle density and mass-weighted velocity harmonic
errors<2% against exact theory; coarse<5%. Finite-difference source and native
FastPM source signed complex harmonic errors<5% at the central five outputs;
no sign flips. Mesh/particle32→64 normalized harmonic changes<3%; reference
step.005→.0025<1%; three-point vs five-point potential-derivative change<1%.
Require FastPM source vs independent potential derivative<5%, field correlation
>.995 on the declared two-mode band, and MPI1/2/4 relative difference<1e-5.
All thresholds are relative to each nonzero analytic harmonic, not a fitted
amplitude or whichever modes look good. If a reference harmonic is too small
for stable ratios, report the failure and refine the design before acceptance.

Poisson convention: reference ψ uses k_eff²; explicitly transform each retained
external potential harmonic by k_eff²/k² to obtain the matched continuum-k²
potential before time differencing. Report both unconverted and converted
results. This is the known operator mapping, not an empirical calibration.
CIC deposition remains uncorrected in the first comparison; its effects must
converge. Independent Lagrangian quadrature must confirm Bessel δ, δ' and S
with relative error<1e-8 before reference runs. All IC/snapshot conversion
checks, source input/output hashes and failed/coarse measurements are retained.

## Reference-estimator amendment after the retained32³ failure

The coarse HDF5 potential derivative fails the5% source criterion (13.384%).
Particle density/momentum pass (0.108%/0.650%). A separate diagnostic paints
EXACT analytic plane particles with CIC and reproduces a14.229% derivative
bias without any N-body evolution. The gridded density is piecewise linear in
particle position; its time derivative contains finite-particle assignment
aliasing. Mapping lattice k_eff to continuum k does not remove this effect.
This identifies an unsuitable coarse reference estimator, not an accepted
source result. Preserve all original grid metrics and both independent diagnoses.

Before inspecting64³ nonlinear results, freeze a second, explicitly different
reference for ONLY the same m=1,2 band: compute δ_m directly by summing
2 exp(−imkx) over the external particles, solve continuum Poisson for these
modes, then difference those potentials at the saved times. This uses external
trajectories and density alone, not FastPM momentum/source code, and targets the
module's declared continuum operator without grid assignment. Its coarse
exploratory error was2.327%; this is not yet a convergence pass.

The original HDF5-reference gate remains failed/unresolved and will continue
to be reported separately. The new particle-spectral reference must pass the
SAME5% analytic-source,1% time/derivative and3% mesh/particle-refinement limits
before FastPM matching advances. Require both primary harmonics, all five
central epochs and signed complex amplitudes; no mode dropping, fit or tolerance
relaxation. Validate the direct-sum/Poisson calculation using the already passed
Bessel/quadrature identities and actual native times. Retain grid and direct
particle estimators side-by-side in data and plots. The accepted result, if any,
will certify this limited Fourier band, not an arbitrary unfiltered grid map.

### Bounded FastPM import diagnostic, after reference convergence

Use an explicitly versioned little-endian binary fixture:8-byte ISWREF1 magic,
uint64 particle count, float64 a and L, then N×6 float64 positions (Mpc/h) and
synchronized physical velocities (km/s). The reader admits at most128³
particles, mesh32/64/128, L400 and the fixed cosmology. It assigns particles by
PM ownership, sets both clocks to a and paints without applying the internal
FastPM-velocity conversion again. This is a test adapter, not a production IC
or restart format. Preserve inputs and require exact count/EOF/finite checks.

Before source acceptance, require the exported fixture's position/velocity
roundtrip to be exact in float64, input SHA unchanged, and C painted density
and all momentum components to agree with an independent NumPy CIC deposit:
maximum absolute residual divided by the corresponding field's characteristic
amplitude<2e-6 (use the longitudinal momentum amplitude for transverse nulls).
For the first two modes, C vs external rhoN agreement<1e-4 relative, allowing
Gadget float32 position output. The new diagnostic writes density, three
momenta and source in canonical XYZ-order float64 arrays with a versioned
header. Validate its signed source modes on the same five central epochs.
FastPM MPI1/2/4 invariance and source/mesh comparisons retain the frozen limits.

### Nonlinear interpretation control

Also retain the semilinear density-only source for comparison with the full
momentum source. For the second harmonic near a=.7, exact δ−δ' is negative,
whereas the semilinear substitution (1−f)δ is positive. The already required
signed5% full-source comparison therefore tests a physically consequential
nonlinear contribution, not only an overall amplitude. This diagnostic is not
used to select modes or change tolerances. The test output adds a sixth field,
semilinear source, after the five fields specified above; record that field
count explicitly in the Python reader's format contract.

## FastPM coarse-resolution failure and separated refinement

The import contract passes at32³/64³ (CIC closure<4e-7, exact binary roundtrip,
input hashes unchanged). FastPM32³ source fails at9.28% versus exact theory;
64³ passes at1.76%, but their joint particle/mesh change exceeds the3% bound.
Retain both results and the failed refinement; do not accept the coarse pair.
Use the already allowed128³ diagnostic mesh to separate the errors:

- At fixed64³ external particles and step.005, compare FastPM meshes64→128.
- At fixed FastPM mesh128 and external step.005, compare particles32³→64³.
- At fixed64³ particles / FastPM mesh128, compare external steps.005→.0025.
- On the finest accepted fixture/mesh, compare FastPM MPI1/2/4.

Keep the original3% mesh/particle,1% time,1e-5 MPI,5% theory/reference and
>.995 correlation thresholds. The final resolution must pass them independently.
No new external128³ evolution is needed; this refinement remains within the
existing mesh128,4GiB memory and4GiB evidence allowances. Failed32³ accuracy
and joint32→64 refinement remain explicitly excluded from accepted scope.
