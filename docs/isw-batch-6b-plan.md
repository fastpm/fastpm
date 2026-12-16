# Gate6b prerequisite — independent reference-code setup

The reference review did not produce matched nonlinear data. Before declaring that a hard blocker, attempt a bounded independent-code path using public gevolution1.2 at df8a930732aae1bafa32fd839ee70728bb10773a. Standing user authorization permits informed local decisions; no author contact or cluster use is required for this feasibility test.

## First subgate: build and linear fixture only

Create an isolated optional reference environment outside the FastPM runtime prefix. Pin downloaded source, retain licenses and dependency versions. Build gevolution plus its required LATfield2/FFTW/GSL/HDF5 dependencies; inspect HEALPix map-maker dependencies separately. No external source enters the FastPM runtime tree.

Begin with one MPI rank and a small16³/32³ mesh, radiation-free flat Ωm=.3,h=.7, Newtonian mode, no massive neutrinos. Understand initial-condition and snapshot velocity/potential conventions from the actual code/manual. Run only a documented deterministic linear fixture once the build succeeds; compare its growth/Poisson conventions with independent theory before attempting shared nonlinear data. Build success alone is not scientific acceptance.

Before the first scientific comparison, freeze the exact fixture, time outputs, units, expected mode amplitudes and tolerance/plot requirements in an amendment. No nonlinear evolution or map-acceptance gate may advance until that control passes. The intended follow-up is a shared particle/potential fixture and independent potential finite differences, not an unrelated realization compared by appearance.

Limits for this setup subgate: isolated environment/source downloads≤2GiB; one simulation at a time; MPI≤4; simulation RSS≤4GiB;30minutes build/setup and10minutes per tiny pilot. No system-package changes, paid compute or data-owner contact. Preserve dependency/build/control failures. If a viable matched fixture cannot be established, retain the exact blocking requirement and the completed local audit; no premature PR.

## Frozen linear-control amendment (before first simulation)

Use32³ then64³ particles and mesh in a400Mpc/h periodic cube, Ωm=.3,
Ωb=0,h=.7,Tcmb=N_ur=0, Newtonian gravity. This increases the provisional
16³/32³ pilot to resolve a fundamental mode and measure mesh convergence.
At a=.1 place a centered uniform lattice with growing displacement
Ψx=−.005 D(a) sin(2πqx/L)/(2π/L), D(1)=1, and physical peculiar velocity
v=a(100E)fΨ in km/s. Other displacement/velocity components vanish.
Write explicit Gadget2 float32 positions in kpc/h, velocities v/sqrt(a),
64-bit IDs and a256-byte header; verify binary roundtrip before execution.
Use an independent DOP853 growth ODE, not FastPM growth or IC generation.

Build a second reference executable WITHOUT EXACT_OUTPUT_REDSHIFTS: native
Gadget snapshots and HDF5 fields then share the actual integration time.
Request snapshots at a=.1,.2,.5,1; record actual a from Gadget header and
cross-check snapshot cycles against background output (6 significant digits).
Courant factor48, time step limit .02; repeat .01 at64³. MPI1 initially,
then identical64³/.01 on2 ranks. This is a cold, single-stream linear fixture.

Acceptance: finest particle fundamental density and velocity amplitudes and
potential amplitude each agree with continuum growing-mode theory within1%;
coarse32³ within3%. Spatial32→64 changes<2%; time .02→.01 changes<.2%;
MPI relative differences<1e-5. For HDF5 potential, compare the measured density
mode with the independent lattice Poisson relation using
k_eff=2N sin(pi/N)/L, requiring relative error<1e-5. Mean rhoN/Ωm−1<1e-6;
Gadget/header/background time consistency<1e-6 relative. Positive potential
convention errors, phases or velocity signs must not be hidden by absolute
amplitudes. Test complex modes against signed expectations. Plane symmetry
must persist (transverse velocity/potential power<1e-6 of longitudinal).
Coarse bounds allow O((k dx)^2) force/CIC errors accumulated since a=.1;
finite-amplitude fundamental corrections are O(.005²), below these limits.
No tolerance changes based on outcomes. A failed control stops nonlinear work
while convergence/convention faults are investigated and retained.

Required plots: density/velocity growth and potential vs theory; signed-mode
relative residuals over actual a; mesh/time/MPI changes. Preserve ICs, settings,
logs, resource samples, dependency pins, both executable build flags and source
hashes. Setup remains optional validation infrastructure, not runtime dependency.

### Portability investigation before any scientific output

The first MPI1 pilot stalls in LATfield2::sendUp_dim1: a one-cell process-grid
axis performs blocking MPI_Send to itself before posting receive. A1-second
process sample and source confirm this; the run was stopped, not accepted.
Next run the unmodified reference on the allowed4 ranks in a2×2 process grid.
If that works, preserve it as the external baseline. A narrowly scoped
single-rank-axis communication repair may be tested separately against this
unmodified baseline before any MPI1/2 reference results are accepted. Scientific
tolerances remain unchanged; no nonlinear advancement on this startup failure.

### Native velocity-clock conversion

The unmodified4-rank pilot runs and its density/Poisson controls pass, but source
inspection explains a1.48% raw velocity offset: disabling EXACT_OUTPUT_REDSHIFTS
also disables Gadget velocity synchronization. Native q remains half a previous
step behind positions. Preserve raw metrics; do not use raw v as a synchronous
reference. The analysis converter now applies the documented Newtonian half-kick
using the saved force potential and derivative of its trilinear interpolation:
v_sync=v_native−c Δtau_old grad_(x/L)(Phi/c²)/2. Recover Δtau_old from the
recorded previous a and frozen time-step rule, avoiding subtraction of rounded
background times. Validate corrected velocity against the same1% theory and.2%
time-refinement bounds. This is a file-convention correction, not a change to
the external evolution or an empirical rescaling. Preserve both velocity metrics.

### Reference execution scope after portability diagnostics

The narrow halo repair gets MPI1 through initialization but stalls again in
LATfield2 particle migration's blocking self-send. Retain the separate patched
copy and both failed pilots; do not use that build as scientific evidence.
Avoid a broader external-library rewrite. Continue ONLY with the unmodified
reference on its working2×2 grid, within the original≤4-rank cap. The external
MPI1/2 equivalence check is explicitly NOT PASSED and excluded from the accepted
reference execution scope. Mesh/time/Poisson/theory bounds are unchanged.
FastPM's own MPI invariance remains required and previously passed; subsequent
matched-source tests will independently exercise FastPM ranks1/2/4 against the
fixed4-rank external fixture. This is a documented execution-scope limitation,
not a claim that a failed MPI check passed or a relaxation of scientific error.
