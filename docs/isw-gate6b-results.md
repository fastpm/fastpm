# Batch10 / gate6b — independent reference calibration

**PASS within the unmodified gevolution MPI4 (2×2) linear-reference scope.**
This establishes a usable independent simulator and file convention; it is not
an external nonlinear source or sky validation pass.

## Evidence and scientific checks

Pinned gevolution1.2 at df8a930732aae1bafa32fd839ee70728bb10773a and LATfield2
at2bda3d00d495003aaa6db9a2049c9af1a504aa81 build in an isolated optional
osx-64 environment. Source clones remain unmodified. All dependency pins,
compiler flags, licenses present in the source, executable hashes, logs and
settings are retained. No external source or dependency enters FastPM runtime.

A deterministic Gadget2 fixture excites one growing plane mode, amplitude.005
at D(1)=1, L400Mpc/h, Ωm=.3,h=.7, no radiation/neutrinos, initial a=.1.
Independent DOP853 theory provides density, physical velocity and potential.
Three accepted runs use32³/.02,64³/.02,64³/.01 (particles/mesh and Hubble-time
step limit), each on4 ranks. Checks include signed complex modes, Poisson
normalization, mass, transverse symmetry, actual output times and convergence.

Finest maximum relative errors: density 0.000100775,
velocity 3.39463e-05, potential
0.000416782; each below1%. Lattice-Poisson closure
4.44878e-16 is below1e-5. Mesh changes are below2%
and time changes below.2%; exact values are in linear-batch-metrics.json.
Accepted simulations total 712.8s; maximum sampled aggregate
MPI-descendant RSS 256.8MiB, within4GiB.

## Conventions resolved; failures preserved

Default EXACT_OUTPUT_REDSHIFTS shifts Gadget particles to requested epochs,
while potential grids retain native integration times. The scientific reference
build omits that option so positions and fields share the native a. This also
leaves velocities half a step behind. The conversion applies the documented
Newtonian half-kick using the saved force potential, trilinear gradient and
previous step rule. Raw velocity errors of about1.48% are retained; synchronized
velocities pass theory without empirical scaling. HDF5 axes reverse lattice
axes; potentials are Phi/c² and use k_eff²=(2N sin(pi/N)/L)² for the fundamental.
Gadget positions are kpc/h; stored velocity is physical v/sqrt(a).

The original MPI1 run deadlocked in a blocking self-send in LATfield2 halo
communication. A separate narrow repair cleared initialization but exposed
another self-send in particle migration. Both traces, failed runs and the
unaccepted patch are retained. Accepted evidence uses ONLY unmodified MPI4,
2×2; external MPI1/2 equivalence is explicitly unvalidated, not a passed check.
No scientific tolerance was relaxed. Future FastPM import/source comparisons
must retain FastPM's independent MPI1/2/4 checks against the fixed reference.

## Reproduce and review

From the project root, use validation/gevolution-setup-20261217/reproduce.sh
with ISW_GEVOLUTION_OUTPUT set to a fresh directory, after preparing the pinned
isolated environment. The three repository scripts validate fixture/run,
signed theory/Poisson and cross-run convergence. Evidence includes source
snapshots, run settings, ICs, native fields/particles, resource logs and SHA256.
Plots: linear-n64-t01-r4/linear-control.png and linear-convergence.png.

Next: [bounded nonlinear plane-source plan](isw-batch-6c-plan.md), with an exact
pre-shell-crossing solution as an additional independent reference. Freeze
matched harmonics, clocks, continuum/lattice mapping and tolerances before
execution. Generic3D nonlinear fields, multistream behavior, full-sky RS,
cosmological volume/ensembles, remote CI and PR remain open. The overall
validation-first plan remains sound; the data-acquisition route now has a
calibrated independent simulator rather than an unavailable matched download.
