# Gate5 — matched linear sky statistics

2026-12-17. Standing user authorization applies; gate4 controls and prior regressions pass. Split this stage into a finite-field harmonic control (5a) and an independent cosmological linear reference (5b). A passed finite-field sky must not be relabeled as a converged cosmological ensemble.

## 5a frozen design

Flat radiation-free LCDM, Omega_m=0.3,h=0.7; linear source from small-amplitude present-day density waves. Window a=0.5..1 (z=1..0), no Tcmb conversion. Periodic box L=4000 Mpc/h, observer=(.37,.43,.51)L. Twelve modes: (1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,1,1),(2,0,0),(0,2,0),(0,0,2),(2,1,0),(1,-1,2). Freeze cosine/sine coefficients from NumPy default_rng seed20261217, normal scale0.01, before invoking C. This is a diagnostic realization, not a primordial-spectrum ensemble.

C test path: present-day real density → FastPM FFT → evolved linear-source helper at each source time → real source meshes → validated segment integrator → dimensionless temperature sky. Also sample density at the a=0.75 shell for a cross-spectrum control. Angular directions/weights are supplied from an independent Gauss–Legendre polar quadrature and uniform azimuth grid, not an unvalidated HEALPix implementation. Start theta16,phi32; refine32/64 and48/96. Source meshes32/64/128; log-time intervals16/32/64; per-segment radial intervals4/8. Keep all coarse failures.

Independent reference: solve growth ODE with SciPy (D(1)=1), independent distance quadrature, and exact plane-wave spherical-harmonic expansion with spherical Bessel radial integrals (no Limber approximation). Compute a_lm for the exact same mode coefficients, observer and window. Density-shell a_lm uses D(.75) j_l(k chi(.75)). Numerical sky harmonic transform uses the supplied angular weights. Refine reference radial quadrature128→256 points before accepting it.

Predeclared statistics: ell2..12. Require ISW auto-spectrum relative residual<5%; density-shell auto-spectrum<5%; cross residual |C_SD-C_SD_ref|/sqrt(C_SS_ref C_DD_ref)<5% (stable near cross zeros); harmonic map RMS residual<1%. Reference quadrature refinement<0.1%; last angular refinement<0.1% in spectra; last source-time/mesh refinement<2% in spectra on this range. Reference auto powers below1e-8 of their maximum over ell2..12 are recorded but excluded from relative tests using a predeclared floor; absolute residuals remain reported. MPI1/2/4 harmonic/map discrepancy<1e-5 relative RMS.

Box check: embed the SAME physical wave realization in an8000Mpc/h box by doubling integer modes, observer coordinates unchanged and doubling mesh size. This tests periodic geometry/units; it is not missing-large-mode convergence. Record that a cosmological box-size/ensemble study remains necessary. Window check: repeat the exact matched prediction for a=0.7..1 after the primary window passes.

Plots: temperature and density maps; map residual; ISW auto and density cross spectra with residuals; angular/time/mesh/MPI convergence. Archive fixtures before runs, source snapshots, logs, versions and all failures. Local caps4ranks,2GiB process RSS,1GiB evidence,60min simulation runtime. No release/PR claim before all required gates.

## 5b external linear-reference design to freeze after5a

CAMB2.0.5 installed in the temporary validation environment. Investigate standard Weyl/density transfer evolution and match the late-time window, k cutoff, cosmology, units, normalization and any radiation/gauge assumptions. Custom symbolic sources require a compiler absent from PATH; do not silently compare total TT instead. Freeze a quantified tolerance and matched observable before running acceptance comparisons. Full nonlinear external numerical validation remains gate6, distinct from this linear comparison.

## Angular refinement extension (before additional runs)

The initial16/32/48-point polar matrix meets basic refined accuracy, but density-shell weak multipoles have not met the stricter0.1% angular-change bound. Extend polar quadrature to64/128, then192/256 if needed, preserving all tolerances and the original ell/power-floor rules. Chunk reference-map computation to bound memory; C ray-count cap becomes131072 for this diagnostic. This addresses angular aliasing of the interpolated mesh, not a change to the library interpolation or scientific acceptance.

## Density-shell precision correction

The first full matrix failed the added strict equivalent-embedding spectral check: 1.796e-5 > 1e-5 in a weak density-shell multipole, while source and cross checks passed. Preserve `validation/gate5-20261217/batch-metrics-before-density-fix.json`. The tracer unnecessarily performed a forward/inverse float FFT of an already available real density grid. Retain that real grid for shell sampling; keep the ISW source FFT path unchanged. Rerun first the two box cases, then the full affected matrix if the box check passes. Require exact preservation of each old ISW map. Reuse only byte-identical independently validated reference fixtures, with provenance recorded; do not regenerate the reference to fit the new output. Tolerances, coefficients, windows, quadratures and power floor remain unchanged. Corrected evidence goes to `validation/gate5a-final-20261217/`.
