# Gate 3c — evolved-source controls

2026-12-17, batch 04. **PASS for the explicitly limited test range**, with 22 automated accuracy/refinement checks in `validation/gate3c-20261217/gate-summary.json`. This does not establish precision nonlinear predictions at arbitrary redshift, scale or cosmology. The source → rays → spectra → external comparison roadmap remains sound. The user has authorized continued validated stages without repeated go prompts.

## Experiment and implementation

Added `tests/testiswevolved.c`: ordinary-PM evolution → scratch synchronized state → scratch MPI decomposition → normalized CIC density/momentum → existing Fourier source kernel. No production map option or solver change. The initial harness incorrectly used an in-place forward FFT; FastPM's backend rejected the aliased buffers. Corrected to distinct buffers; failed pilot and build logs retained. Acceptance criteria were not relaxed.

Flat Omega_m=0.3, h=0.7, Omega_b=0.05 in the EH initial spectrum; no radiation/neutrinos; L=400 Mpc/h, seed1234. Evolve a=0.1 to0.8. Nine samples a=0.7 exp(j*0.005), j=-4..4. Initial EH Norm=10000 is a weak-clustering control. Added predeclared amplified Norm=1e8 to exercise a source differing substantially from the semilinear approximation; this is a diagnostic amplitude, not a measured cosmological normalization.

Independent reference: NumPy Fourier transform of saved density, continuum Poisson inversion, then S_FD=[psi(a exp(h))-psi(a exp(-h))]/h. Fixed Eulerian coordinates; h=0.02/0.01/0.005. No FastPM source or growth helper is used in this reference. Method motivation: [Cai et al. 2010](https://arxiv.org/abs/1003.0974); no external simulation comparison has passed.

## Frozen criteria and result

Accepted range is **0<k<=2(2pi/L)=0.0314159 h/Mpc**, measured with an aggregate Fourier RMS and real-field multiplicity weights. It is not a per-mode bound. Required RMS discrepancy<5%, correlation>0.99, reference-spacing change<1%, resolution/step changes<5% in RMS and power, and MPI discrepancy<1e-4. All higher-k shells remain plotted and are not certified by this gate.

| Control | Weak spectrum | Amplified spectrum |
|---|---:|---:|
| Source vs finite difference, 32³ particles /128³ source /160 steps | 1.3048% RMS | 0.2641% RMS |
| Same comparison, 32³ /64³ /160 | 3.0134% | 0.2988% |
| Source-mesh refinement 64³→128³, source RMS change | 2.1864% | 0.0960% |
| Particle/force refinement 32³→64³, source RMS change | 0.8034% | 1.0897% |
| Solver-step refinement, source RMS change | 0.00999% (80→160) | 0.00113% (160→320) |
| MPI 1→2, source RMS change | 7.90e-6 | 2.52e-7 |
| MPI 1→4, source RMS change | 5.52e-6 | 1.52e-7 |

Corresponding resolution power changes also satisfy5%. All selected final configurations meet the correlation and temporal-reference criteria. The amplified 320-step case has source/FD error0.1265% and reference-spacing change0.0233%. The initial weak16³ source grid failed (17.84%); 32³ and64³ source grids gave7.08% and2.82% with the same40-step evolution. Some80-step finite-difference controls also failed the1% temporal criterion;160-step final configurations pass. All failures remain in the case summary and original files. The 16→32 particle power change slightly exceeded5%; the next32→64 comparison passes. No cherry-picked failed run is relabeled as passing.

The stronger source differs from the semilinear source by about32% in an unweighted low-mode diagnostic (not the gate's weighted RMS). Thus this is not just a second linear manufactured wave. This result still does not resolve small-scale RS, nonlinear cosmological spectra or a redshift interval.

## Evidence, plots and cost

- `spatial-temporal.png`: failed coarse meshes and source-mesh improvement; all shell diagnostics visible.
- `evolved-spectra.png`: source/FD power and residual vs k, including uncertified scales.
- `strong-source.png`: amplified-field finite-difference and scale-dependent comparisons.
- `case-summary.json`, `refinement-metrics.json`, `strong-refinement-metrics.json`, `gate-summary.json`: measured values and explicit checks.
- Each case retains canonical density/source fields, Fourier arrays, logs, commands and C source snapshots. Root retains frozen plans, source files, diffs, versions and runner scripts.

Recorded serial-run simulation time245.6s, plus the final two amplified MPI runs and initial pilot. Peak measured summed rank RSS282,537,984bytes (269.45MiB); below2GiB. Evidence is below2GiB. Runtime is for small local diagnostics, not a production forecast. One plotting attempt used a GUI backend and aborted; the maintained plot script explicitly uses Agg and succeeds.

Reproduce from `fastpm/` with a fresh output directory and the existing NumPy/SciPy/Matplotlib environment:

```sh
make -C tests testiswevolved
python tests/run-isw-evolved.py --mpiexec "$PWD/.conda-fastpm/bin/mpiexec" \
 --output ../validation/reproduce-evolved --particles 32 --mesh 64 --steps 160 --ranks 1 --norm 1e8
```

Repeat the recorded matrix to reproduce the batch; `validate-isw-evolved-batch.py` enforces the frozen cross-case checks. A single run is explicitly not a batch-pass declaration. The source grids use undeconvolved CIC fields. The sparse high-resolution density grid is not itself a converged density map; acceptance applies only to the declared Fourier range.

## Next bounded batch

Gate4: a separate, testable ray integrator with explicit observer positions, source timestamps, spatial/time interpolation and dln(a) weights. Start with analytic spatially constant and plane-wave source fields, exact zero source, periodic boundaries and midpoint/trapezoid convergence. No production cosmological map claim until those tests and gate5 pass. Scope the kernel and freeze nonzero/near-zero tolerances before implementation. Standing user authorization covers this next batch after the current report and deck update.
