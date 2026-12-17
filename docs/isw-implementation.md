# ISW implementation and validation gates

## Baseline and architecture

The existing checkout is `fastpm/`, upstream https://github.com/fastpm/fastpm
(the configured rainwoodman URL redirects), branch `codex/isw-effect`.
Upstream HEAD checked on 2026-12-16: `15b6c4fd`; starting local HEAD:
`fb79f4c9`, with three pre-existing ISW commits. Preserve those commits.

FastPM evolves particles using kick/drift factors (`libfastpm/factors.c`,
`solver.c`). `gravity.c` paints particles on a distributed PM mesh, applies
Fourier gravity kernels and reads forces back to particles. `pmpfft.c` and
`pmapi.c` manage distributed FFTs. `cosmology.c` supplies expansion and growth.
`lightcone-usmesh.c` samples the lightcone; `src/fastpm.c` controls shell maps
and BigFile output. Configuration enters through `src/lua-runtime-fastpm.lua`.
Library interfaces live in `api/fastpm`; compiled tests in `tests`.

## Physical contract

Start with flat, radiation-free, massless-neutrino LCDM and Einstein–de Sitter.
Use comoving x in Mpc/h and k in h/Mpc. Let psi = Phi/c^2 be the physical
Newtonian potential (negative in an overdensity), D(1)=1, f=d ln D/d ln a,
and R_H=c/H0 expressed in Mpc/h (FastPM `HubbleDistance`). Then

    psi(k,a) = -3 Omega_m delta(k,a) / (2 a R_H^2 k^2)
    dpsi/dln(a) = 3 Omega_m [delta - ddelta/dln(a)] / (2 a R_H^2 k^2)
    linear dpsi/dln(a) = 3 Omega_m (1-f) delta / (2 a R_H^2 k^2)
    DeltaT/Tcmb = 2 integral[a_emit,1] dpsi/dln(a)(x_ray(a),a) dln(a)

The derivative is partial at FIXED comoving position; differentiating a
particle's potential includes an unwanted advection term. With FFT convention
exp(-ik.x), continuity gives ddelta/dln(a)=-i k.p/(a H), where
p=(1+delta) v and v is physical peculiar velocity. Convert H and v to matching
units before combining. Set the homogeneous k=0 mode to zero. Test Nyquist
and Hermitian symmetry explicitly. Do not differentiate along a moving ray.

FastPM's `fastpm_apply_laplace_transfer` returns +delta/k_eff^2;
`gravity.c:apply_pot_transfer` multiplies it by -1. Snapshot potentials include
`1.5 Omega_source(1)/(a HubbleDistance^2)` in `solver.c`. Existing growth
helpers are coefficients, not dimensionless physical potentials by themselves.

The pre-existing `fastpm_isw_delta_t_from_hpmap` omits a spatial inverse
Laplacian and R_H^-2. Multiplying local angular shell overdensity by a growth
weight is not a physical DeltaT map. Angular inversion alone also requires a
justified projection approximation; it is not generally 3D Poisson inversion.
This is a failed physical gate, irrespective of passing growth unit tests.

## Sequential gates

Do not start a later implementation stage until the preceding gate passes.
Record command, revision, cosmology, seed, mesh/box/time resolution, compiler,
MPI ranks, numerical metrics and plots. Never waive a failed gate by changing
tolerances after looking at its result without documenting the reason.

| Gate | Implementation and tests | Required plots | Acceptance |
|---|---|---|---|
| 0: reproducible baseline | Build CLI/library/tests; run existing cosmology and ISW tests; verify upstream and preserve prior work | No scientific plot: build/test log is the evidence | Clean build, finite results, zero test failures; report existing test failures separately |
| 1: growth and units | Independently integrate growth ODE; compare actual C helpers; document sign and HubbleDistance conversions; EdS null | D/a and derivative versus a; C/ODE residuals; EdS residual; source versus k | D/a within 2e-5 relative; derivative within 2e-5 relative + 2e-8 absolute for a in [0.05,1]; EdS growth derivative <2e-11 (density coefficient <6e-11/a); physical single-mode source scales k^-2 |
| 2: mesh source | Fourier linear source API with explicit units and zero mode; sinusoidal density in all axes and oblique mode, real/imaginary components; source disabled regression | Real-space source slice; measured/analytic Fourier amplitude vs k; sign/phase error | Low-k amplitude error <1e-5 in double precision (or documented float bound); zero and Nyquist behavior explicit; disabled output unchanged |
| 3: nonlinear derivative | Paint density and mass-weighted momentum at synchronized times; compute partial potential derivative; independent centered finite-difference snapshots at fixed mesh positions | P(source), density-source cross spectrum, mode correlation; errors vs timestep, mesh, particle count | Linear limit agrees within 1% on resolved low-k modes; finite difference converges with refinement; MPI 1/2/4 rank agreement within measured roundoff; restrict claim to converged modes |
| 4: ray integration | Integrate source along observer light rays with actual radial/time weights; explicit shell boundaries, interpolation, observer and periodic replicas | Manufactured plane-wave ray integral and residual; null map; convergence vs radial step and angular resolution | Known integrals <0.1% on nonzero rays; absolute error near zeros; homogeneous/static-potential maps zero; second-order convergence where designed |
| 5: cosmological validation | Fixed-seed small-amplitude LCDM runs and matched finite-box linear prediction; exact Bessel projection at low ell; independent CLASS/CAMB transfer calculation with matching late-time window | TT ISW C_ell, ISW-density C_ell and residuals; sky map; finite-box/window convergence | Resolved linear spectra within 5% after ensemble/sample variance accounting; no comparison to total CMB TT as ISW truth; quantify missing low-k modes |
| 6: numerical literature | Matched cosmology/windows against Cai et al. and/or public UFalcon/Jubilee outputs; compare linear/semilinear/full nonlinear methods separately | P(dotPhi) and density-dotPhi cross spectra vs k,z; nonlinear/linear ratio; angular spectra | Obtain reference data and provenance first; literature visual agreement alone is insufficient; specify uncertainty-based tolerances before measurement |
| 7: upstream PR | Documentation, examples, regression/CI tests, validation commands and artifacts; performance/memory measurements; draft PR to fastpm/fastpm | Runtime and peak memory vs mesh/ranks; retained validation report | All preceding gates passed; existing tests pass; no scientific accuracy claims outside validated cosmology/resolution |

Initial tolerances above are proposed acceptance criteria, not measured results.
Large-box/ensemble runs may require an HPC allocation; establish cost with a
small run first. Radiation, massive neutrinos, modified gravity and early ISW
are excluded until separately validated. Full nonlinear source includes RS;
linear-growth weighting of nonlinear density must be called semilinear.

## References and comparison rules

- FastPM code and paper: https://github.com/fastpm/fastpm and
  https://arxiv.org/abs/1603.00476 (solver growth and numerical benchmarks).
- Cai et al. 2010: https://arxiv.org/abs/1003.0974 (density/momentum source,
  ray tracing, nonlinear ISW/RS maps).
- Cai et al. 2009: https://arxiv.org/abs/0809.4488 (source power and cross power).
- Jubilee semilinear comparison: https://academic.oup.com/mnras/article/446/2/1321/2891886

Published plots motivate tests but are not numerical reference data. Record
reference versions, cosmology, transfer/growth normalization, units, redshift
window, finite-box cutoff, pixel window and shot-noise treatment before claiming
quantitative agreement. Do not label a toy model or an ODE self-check as a
comparison against a simulation or a Boltzmann solver.

## Initial audit

Gate 0 initially failed: Makefile.local embeds an environment assignment in CC,
which Autoconf attempts to execute as a program; mpsort defaults to -fopenmp,
unsupported by the configured Apple clang. The existing MPI/GSL environment
is x86_64 on an arm64 host. Retry uses MPICH_CC in the environment, a bare mpicc
path for CC, and explicit CFLAGS. Python plotting dependencies are isolated in
/tmp/fastpm-isw-validation-env. Subsequent results belong in the validation report.

### Null-test tolerance correction (2026-12-16)

The initial expanded test failed with a density-coefficient residual 2.10e-10
at a=0.05, while d(D/a)/dln(a) was only 3.50e-12. The original 4e-11
threshold was copied from the differently normalized temperature coefficient
test at a>=0.1. This is a test specification error: the density coefficient
includes an additional 3/a factor in EdS. The revised criterion retains the
existing 2e-11 growth-derivative bound and propagates it as 6e-11/a. No C
physics or quadrature tolerance was changed. The initial failing JSON and
plot are retained in validation/gate1-initial for audit.
