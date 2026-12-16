# Gate 3b — Fourier density/momentum source

Authorized and completed 2026-12-16; PASS within operator-only scope.
See [batch-03 results](isw-gate3b-results.md). Original criteria follow. Gate 3a passes for ordinary PM
and the permanent overview agrees with the evidence. The overall plan remains
sound. This batch tests the source operator; evolved-field convergence stays
in 3c and ray integration stays in 4.

## Proposed contract

- Input: Fourier density contrast delta_k and three Fourier fields
  p_k=FFT[(1+delta)v], physical peculiar v in km/s, synchronized at a.
  Retain FastPM FFT normalization; input is delta, not raw mass/cell.
- Output: S_k=2 partial(Phi/c^2)/partial ln(a), dimensionless per ln(a).
  Use S=3 Omega_m [delta + i k dot p/(a H)]/(a R_H^2 k^2).
  With x in Mpc/h and v in km/s, use H=100 E(a) in km/s per (Mpc/h).
  R_H=c/H0 in Mpc/h. No Tcmb or ray quadrature.
- Start with continuum derivatives and continuum inverse Laplacian, matching
  the existing linear-source control. Zero each derivative component at that
  axis's Nyquist index to preserve the real-grid derivative convention;
  set the total source zero mode exactly to zero. Keep continuum k^2 in the
  denominator for nonzero modes. Nyquist behavior is a discrete convention,
  not a claim of resolved physical accuracy there.
- No CIC deconvolution in this operator-only batch: manufactured fields bypass
  particle assignment. Assignment corrections and evolved-field aliasing need
  separate convergence evidence in 3c.
- Initially require a distinct output buffer; preserve all four inputs.
  Document collective/error behavior and unsupported aliasing explicitly.
  Stay within flat radiation-free LCDM/EdS, no massive neutrinos.

## Sequential validation gates

Use 16^3 and 32^3 meshes, L=400 Mpc/h, a=0.1,0.5,1; MPI 1/2/4.
Non-Nyquist analytic modes: three axes, (1,2,3), harmonics 2 and 4, signed
sine/cosine phases. Test independent density-only, momentum-only and combined
fields, transverse momentum, constant fields and EdS cancellation. Compare
full fields by canonical index; preserve failures before repairs.

1. Independently calculate divergence and source from analytic Fourier waves
   in Python/double precision; do not call FastPM's transfer or source helpers.
2. For each fixture define B=max_x|S_density|+max_x|S_momentum| from the
   independent reference BEFORE evaluating the implementation. Require maximum
   absolute residual <=64 FLT_EPSILON B (7.63e-6 B), including cancellation
   cases. Exact constant/zero input cases must give exact zero. This avoids
   relative errors divided by a vanishing combined source.
3. Construct linear-theory longitudinal momentum using an independent growth
   ODE (not FastPM's source routine). Require <1% source-amplitude discrepancy
   for nonzero LCDM resolved modes; also pass the tighter term-scaled bound
   above. EdS uses the cancellation bound, not relative error against zero.
4. Check real-field/Hermitian consistency via independent NumPy FFT reference
   and FFT round-trip, with the same declared Nyquist policy and scaled bound.
   Axis and mixed Nyquist modes test the discrete rule separately from the
   resolved-mode physical comparisons. Input arrays must remain bitwise equal.
5. Cross-rank full-field discrepancies must satisfy the same 64-epsilon bound.
   Re-run previous growth, linear-source and gate-3a controls as regressions.

Required plots: sign/phase source slices and residuals; amplitude versus k;
linear-limit and EdS null residuals with acceptance bounds; Nyquist/Hermitian
diagnostics and MPI discrepancy. Report physical and convention-only tests
separately. No comparison to total CMB TT or claim of nonlinear convergence.

## Cost, deliverables and stop condition

Local ceiling: 4 ranks, 30 minutes aggregate experiments (excluding build and
coding), 2 GiB aggregate memory, 500 MiB new evidence. This is a cap, not a
runtime forecast; measure one-rank cost first. Stop on failure or budget limit.
Likely files: api/fastpm/isw.h, libfastpm/isw.c, focused C kernel tests and an
independent Python reference/plot runner. Save revision, dirty diff, untracked
sources, versions, commands, metrics, failures and plots in a fresh directory.

On completion review signs/units, zero modes, Nyquist and MPI behavior; update
documentation and the permanent overview, then append a batch cover, progress
map and measured validation slides. Propose 3c without starting it.

## Audit finding to resolve inside 3b

The existing fastpm_apply_diff_transfer helper must not be reused unchanged:
its zero-mode/Nyquist assignment is followed by an unconditional block that
writes i*k times the input over it. Its condition also tests fully self-conjugate
modes rather than each differentiated axis's Nyquist plane. The new source
kernel needs an explicit, independently tested per-axis rule. Prefer a local
ISW kernel initially; changing the shared gravity helper would broaden scope
and require separate solver regression. This is a source-audit finding, not an
executed numerical failure or a demonstrated impact on current simulations.

Local references: docs/isw-project-plan.md (physical contract),
docs/isw-gate3a-results.md (prerequisite evidence), libfastpm/transfer.c
fastpm_apply_diff_transfer (signed i*k multiplication and Nyquist rule), and
libfastpm/isw.c fastpm_isw_linear_source (existing normalization control).
