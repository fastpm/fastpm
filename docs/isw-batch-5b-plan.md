# Gate 5b — independent late-time linear reference

Prepared 2026-12-17 before running acceptance comparisons. Execution depends on gate 5a passing. Standing overnight authorization covers bounded local work.

## Matched observable and reference

Use CAMB 2.0.5 standard `get_redshift_evolution` outputs `Weyl` and `delta_tot`. CAMB documents Weyl as k² times the mean Newtonian potentials; k is in inverse Mpc. Divide Weyl by physical k² to obtain dimensionless potential. Transfer amplitudes are normalized to unit primordial curvature. This is distinct from `get_matter_transfer_data`, whose transfer variables carry an additional k⁻² normalization.

Compare the unattenuated late-time integral of twice the potential's derivative, over a=0.5..1 and a=0.7..1, with the FastPM radiation-free source. This is a precisely specified gravitational observable, not total CMB TT and not the visibility-weighted full Boltzmann temperature source. No early ISW, lensing, nonlinear RS or reionization-scattering claim.

CAMB: flat LCDM, H0=70 km/s/Mpc, Omega_m=0.3, Omega_b=0.05, massless neutrinos, standard photon temperature 2.7255 K and N_eff=3.044. As=2.1e-9, ns=.965, pivot=.05/Mpc. Set tau=.054 but do not apply attenuation to this observable. FastPM control: same matter and Hubble parameters, radiation-free growth/distances. Normalize its density to CAMB delta_tot(k,a=1); explicitly measure the late-time radiation/gauge approximation instead of silently assuming identical physics.

For each physical mode q, compare CAMB potential with -1.5 Omega_m (H0/c)² delta0 D(a)/(a q²), then source 2 dPhi/dln(a). Use C FastPM growth/source coefficients and distances, not a Python reimplementation labeled as FastPM. Reuse previously validated helpers; record C output and units.

Compute exact spherical-Bessel integrals for ell=2..30. Band-limit both predictions to k_h=0.0003..0.05 h/Mpc. Integrate 4pi P_R(q) times transfer products over dln(q). Compare ISW auto, a=.75 thin-density-shell auto and ISW-density cross. This is an ensemble linear transfer prediction, not a finite-box sky realization or missing-mode convergence claim. A finite k band must remain explicit in every result.

## Frozen acceptance and refinements

- Potential and source normalized to present density: maximum relative discrepancy <2% over the specified k/time domain. No near-zero source occurs in these late LCDM windows; still report absolute discrepancies.
- ISW/density auto spectra and cross residual normalized by sqrt(C_SS C_DD): <5%, ell 2..30. No tuning of cosmology or amplitudes after comparison.
- Late distance discrepancy <0.2% (exclude exactly zero distance from relative error; require zero observer distance).
- Numerical reference: last k, source-time and CAMB accuracy refinements change each tested spectrum by <0.2%. Start 129/257 k points and 257/513 uniform log-time nodes; extend to 513/1025 if needed. Coarse quadratures may be subsampled from a converged evolution grid, with that distinction recorded. Repeat CAMB AccuracyBoost 2→4 and lAccuracyBoost 4→8.
- Derivative from a cubic spline in ln(a), independently compare centered finite differences away from endpoints. Require derivative methods to agree within 0.2% after time refinement. Retain endpoint treatment and all failures.
- Physical normalization/Poisson check must pass before interpreting spectra. A failed reference stops dependent progression.

## Evidence, plots and cost

Save parameters, package versions, source snapshots, CAMB outputs, C tables, commands, timings, raw arrays and every failed metric. Plots: potential/source residual vs k and a; band-limited auto/cross spectra and residual; reference convergence. Local cap: one CAMB process, at most 4 CPU threads, 2 GiB RSS, 1 GiB evidence and 30 minutes compute. No external code is vendored. Documentation: CAMB transfer_variables.html and results.py docstrings; cite version-specific installed source in evidence.

A pass advances the linear reference only. Gate 6 still needs an independent nonlinear numerical benchmark with matched provenance, and runtime/output integration and release regression remain required before a PR.

References checked before execution:
- https://camb.readthedocs.io/en/latest/transfer_variables.html (live docs report 2.0.6; actual executable is pinned 2.0.5, whose installed source will be archived).
- https://camb.readthedocs.io/en/latest/results.html ; installed `camb/results.py` documents the q/time/variable array order and warns about potentials far outside the horizon.

## CAMB hierarchy-limit refinement

Baseline (AccuracyBoost=2, lAccuracyBoost=4) passes normalization. The combined (4,8) attempt aborts in the CAMB binary with `Need to increase max_l_evolve`; its parameters, source and failure are preserved. Before interpreting spectra, replace the unavailable combined run with two independent refinements: (2,4)→(4,4) and (2,4)→(2,8). This changes the feasible backend matrix, not any physical or numerical tolerance. Require each independent spectral change <0.2%. Do not claim the unavailable joint setting passed. If either separate setting also hits the limit, diagnose before dependent advancement.

The separate hierarchy=8 attempt also aborts. Version-specific CAMB equations.f90 sets max_l_evolve=256; accurate-reionization photon hierarchy growth can exceed it at hierarchy boosts above 4. Use the feasible 1→2→4 hierarchy sequence at AccuracyBoost=2, requiring both changes <0.2%; retain AccuracyBoost 2→4 at hierarchy=4. The finest hierarchy is already the baseline value 4, and its convergence is now tested from below. No compiler or CAMB source modification is made. Source: https://raw.githubusercontent.com/cmbant/CAMB/2.0.5/fortran/equations.f90 . The first spectral diagnostic passes matched accuracy but fails k quadrature (thin-density-shell change 5.77%); refine the predeclared k grid before acceptance.
