# Gate 3c — evolved-field continuity and convergence

2026-12-17. Authorized by the user's instruction to continue autonomously through validated stages. This supersedes the repeated-go requirement for this run, not any scientific gate. Prior results: gates 3a and 3b pass; source → rays → spectra → external comparison remains sound.

## Frozen first experiment

Ordinary PM, flat Omega_m=0.3, h=0.7, no radiation/neutrinos, 400 Mpc/h periodic box, seed 1234, existing EH initial spectrum with Norm=10000 and Omega_b=0.05. Initial a=0.1, final a=0.8. Sample a=0.7 exp(j*0.005), j=-4..4. Start 16³ particles/force mesh and source mesh 16³; vary source mesh 16/32/64 independently, then particle/force resolution 32³ with matched seed. Solver nodes uniform in ln(a), initially 40 intervals, then 80/160. No assignment deconvolution in the initial test; identical CIC windows for delta and p. Preserve every run, including failures.

Reference: independent Python Poisson inversion of saved density followed by centered derivative in ln(a), S_FD=[psi(a exp(h))-psi(a exp(-h))]/h for h=.02,.01,.005. Fixed Eulerian grid; never differentiate along particle trajectories. Compare the C momentum kernel's central source. Theory/method reference: Cai et al. 2010, https://arxiv.org/abs/1003.0974 (density/momentum potential evolution), not a passed external numerical benchmark.

Predeclared candidate resolved range: 0<k<=2*(2pi/L). Require RMS source discrepancy <5%, correlation >0.99, and last temporal-reference refinement change <1% of source RMS. Show all k, not just passing modes. To claim convergence, demonstrate improvement under source-mesh refinement and stability under solver-step and particle/force refinement; target <5% change in low-k source amplitudes/power, otherwise investigate and keep gate open. Near vanishing sources use absolute residual normalized to separate-term RMS; do not divide by tiny individual modes. MPI 1/2/4 full-field discrepancy target <=1e-4 of RMS on resolved modes. If measured roundoff exceeds it, diagnose rather than silently relax it.

Plots: source/FD auto and cross power vs k; correlation and residual vs k; finite-difference, solver-step, source-mesh and particle-resolution convergence; MPI residual. Preserve exact fields, all settings, command logs, source snapshots, git diff/revision, runtime and peak RSS.

Local diagnostic limits: <=4 ranks, <=2 GiB aggregate process RSS, <=2 GiB evidence, <=60 min simulation runtime per batch; first measure a small pilot. These bounds do not authorize paid compute. No rays until gate 3c's scientific acceptance is met. If the operator/assignment mismatch dominates, investigate its cause and document any changed numerical method before rerunning frozen acceptance.

## Additional nonlinear-amplitude control (frozen before running)

The original EH normalization produces weak clustering at the force resolution (32³ density RMS about 0.027 at a=0.7). It is insufficient to support a general nonlinear claim. Before any rays, repeat with EH Norm=1e8, keeping cosmology/seed/box and the acceptance bounds above. This deliberately amplified diagnostic spectrum is not a precision cosmological normalization. Start 32³ particles, 64³ source mesh, 160 intervals; then source mesh128³, solver320 and particles64³ as cost permits. Evaluate actual density contrast and the difference from the semilinear source. If convergence fails, retain the failed stronger case and keep gate 3c open; do not relabel weak-field success as full nonlinear validation.
