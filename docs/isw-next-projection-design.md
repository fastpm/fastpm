# Conditional nonlinear projection design — not an accepted or executed batch

This is planning while gate6d reference refinements run. It does not authorize
dependent projection runs before the3D source gate passes. Freeze a separate
batch plan after source review; revise these proposals if evidence requires it.

## Proposed smallest defensible comparison

Use only the16 independently accepted3D Fourier modes, with canonical source
coefficients from the matched FastPM import and independent particle-potential
finite differences. Filter the C source grids to that fixed band before the
offline ray executable. Preserve the unfiltered arrays and report the filter.
Use the five central native output epochs and a shared interior integration
window; no extrapolation of source beyond its independently validated times.
The observer remains at a=1, with comoving distance from the same radiation-free
LCDM background. The400Mpc/h box is deliberately periodic; repeated structure
is a numerical fixture, not a cosmological sky prediction.

Construct the external reference directly as a Fourier sum along each ray,
with independent radial quadrature. Compare full maps after identical
monopole/dipole treatment, harmonic coefficients, auto power and a specified
matched density-shell cross power. Preserve the source distinction: full
momentum versus semilinear, and independent source versus FastPM source.

Candidate controls: source mesh64→128, radial substeps4→8, angular quadrature
128→192 polar samples (twice as many azimuthal samples), MPI1/2/4, source-time
linear versus cubic interpolation, and a denser independent quadrature.
Thresholds and exact window/ell mask must be frozen before output inspection,
using the measured3D source uncertainty. No broad-spectrum criterion may be
silently inferred from the accepted low-k source band.

## Volume and ensemble issue to resolve before release

The deterministic periodic fixture supplies paired algorithm errors, not
sample variance or missing-long-mode convergence. A400Mpc/h volume has
k_min≈.0157h/Mpc and cannot represent the largest late-ISW modes. A separate
linear-theory missing-mode calculation can quantify this limitation for
larger box choices. It cannot certify nonlinear ensemble convergence.

Choose and state the release scope explicitly after the scientific review:
experimental bounded source/offline reference APIs, or a production cosmological
map implementation requiring a substantially larger campaign. Do not imply
that a finite-mode numerical pass completes a cosmological survey validation.
The user's standing authorization permits educated bounded choices, but does
not permit a false scientific completion claim.

## Literature cross-check while reference runs execute

Reviewed2026-12-17:

- [Cai et al.2010](https://academic.oup.com/mnras/article/407/1/201/984596)
  constructs nonlinear potential-evolution maps and discusses nonlinear
  temperature morphology. Its published map images are useful qualitative
  context, not a matched percent-level numerical fixture.
- [Cai’s current research page](https://www.roe.ac.uk/~cai/index_ISW.html)
  is accessible and illustrates void, cluster and transverse-motion signatures.
  The inspected page links illustrations and the paper, not raw numerical maps
  or synchronized particle/potential arrays. It does not resolve the missing
  data issue of the historical Durham download endpoint.
- [Hernández-Monteagudo & Smith2013](https://academic.oup.com/mnras/article/435/2/1094/1033818?login=false)
  reports ensemble map validation and low-multipole finite-volume deficits.
  Search metadata was accessible; the direct article fetch failed in this tool.
  Do not use uninspected details as a numerical acceptance reference.
- [DEUS-FUR ray-tracing study](https://arxiv.org/abs/1910.03340)
  motivates large-volume lightcones to capture large-scale ISW without standard
  replica techniques. A tiny repeated box cannot establish that regime.

These sources reinforce the planned distinction between paired finite-mode
algorithm validation and cosmological volume/ensemble validation. No external
plot was digitized or relabeled as a matched numerical result.
