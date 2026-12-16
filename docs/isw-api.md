# Experimental ISW API integration

These APIs produce the late-time ISW/Rees–Sciama source and a bounded periodic
ray integral. They do not enable an automatic production lightcone output.
Include `fastpm/libfastpm.h`; link the usual FastPM library/dependencies.
The exact ownership, collective and failure contracts are in
[`api/fastpm/isw.h`](../api/fastpm/isw.h).

## Data path

1. Copy and synchronize an ordinary-PM particle state with
   `fastpm_isw_synchronized_state`. Supply the initialized cosmology and drift/
   kick brackets covering the requested time. Input velocities are internal
   `a² dx/dt/H0`; the owned output has wrapped Mpc/h positions and physical km/s
   velocities. Never feed that output back into the solver or the adapter.
   Only position/velocity clocks are synchronized; copied accelerations and
   other fields are not newly evaluated at that time.
2. Decompose the scratch particles for the source PM, then call
   `fastpm_isw_paint_momentum` collectively. Its four distinct `pm_alloc` buffers
   contain `1+delta` and `(1+delta)*v`, using CIC and total mass normalization.
   Subtract one from the live real density cells, FFT all four fields with the
   same PM normalization, and allocate a separate source buffer.
3. Call `fastpm_isw_momentum_source` collectively at the same scale factor.
   With physical peculiar velocity, the continuity/Poisson combination is
   `S(k,a) = 3 Omega_m/[a R_H² k²] * [delta(k,a) + i k·p(k,a)/(a H(a))]`,
   where `S=2 d(Phi/c²)/dln(a)`, `R_H=2997.92458 Mpc/h`, and
   `H=100 E(a) km/s/(Mpc/h)`. The zero mode is exactly zero. Each differentiated
   axis has zero Nyquist derivative; continuum k² remains in Poisson inversion.
   No CIC deconvolution is applied. Inverse FFT gives a real source mesh.
4. Retain ordered source epochs and integrate `S dln(a)` using
   `fastpm_isw_ray_segment`, or export the explicit [offline format](isw-offline.md).
   Rays use `observer + chi(a)*direction`, periodic wrapping, trilinear space
   and linear ln(a) interpolation. The returned quantity is dimensionless
   DeltaT/T. Multiply by a chosen CMB temperature only outside this module;
   optical-depth attenuation is not included.
5. Destroy the owned scratch store and free PM buffers in the usual allocation
   order. The live solver state is never transferred to the ISW module.

For executable examples of this sequence, see
[`testiswevolved.c`](../tests/testiswevolved.c) (ordinary-PM observation),
[`testiswreference.c`](../tests/testiswreference.c) (already synchronized external
particles), and [`fastpm-isw-raytrace.c`](../src/fastpm-isw-raytrace.c).
These diagnostics have deliberately bounded configurations.

## Linear and semilinear controls

`fastpm_isw_linear_source` acts on the current density contrast and inserts the
linear growth rate. A nonlinear density with this helper is a **semilinear**
approximation; it omits the full momentum contribution. It can have the wrong
sign for nonlinear harmonics. The scalar growth helpers omit the potential's
minus sign and Hubble-distance factor; use their documented conventions.
The legacy density-only shell map remains disabled in the command-line solver.

## Supported scope and cost

The full source supports initialized flat radiation-free LCDM/EdS without
massive neutrinos. The adapter supports ordinary PM, not modified FastPM/COLA
or PGDC. The current offline tool fixes Omega_m=.3, h=.7 and late-time windows.
Collective query lists are replicated on all MPI ranks; equality of coordinates
is a caller precondition. This is a correctness reference, not scalable ray
redistribution. Caller-owned fields remain read-only under source/ray APIs;
check return codes before using outputs.

Independent manufactured, evolved, CAMB and gevolution controls are indexed in
[the validation record](isw-validation.md). The nonlinear projection checks
16 modes at k<=.03141593 h/Mpc in a deterministic400 Mpc/h box, five epochs
near a=.7, and ell2..30. It does not certify arbitrary modes or a cosmological
ensemble. The [volume assessment](isw-gate6f-results.md) quantifies the severe
missing-long-mode limitation. Production resolution/volume/seed studies,
streaming and alternate solver modes require further gated work.

## Routine regression

After a normal build, use a fresh output directory:

```sh
python tests/run-isw-ci.py --mpiexec mpiexec --output ../isw-ci-evidence
```

Requires NumPy, SciPy and Matplotlib; does not require CAMB or gevolution.
It checks manufactured source algebra and linear limits, sampler/ray convergence,
MPI1/2/4, exact signed/null integrals, and offline invalid inputs. Logs and
metrics remain in the supplied directory on failure. It complements the
ordinary-PM state tests and upstream regression; it is not a substitute for
large scientific convergence campaigns.
