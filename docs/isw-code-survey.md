# ISW code reuse survey

Searched 2026-12-16. This is a documentation/source-discovery assessment, not an installation or numerical validation. Pin exact versions and inspect relevant implementation files before adoption. Recommendations below are project decisions to evaluate, not claims made by the external authors.

| Candidate and verified source | Relevant capability | Proposed role | Limits and adoption check |
|---|---|---|---|
| [UFalcon](https://cosmo-docs.phys.ethz.ch/UFalcon/), [source](https://cosmo-gitlab.phys.ethz.ch/cosmo_public/ufalcon-published), [PyPI](https://pypi.org/project/UFalcon/) | Python lightcone-shell post-processing includes ISW maps; documentation exposes Bessel, map construction, probe weights and shell modules. PyPI lists 2.0.0 and MIT. | Highest-priority adapter/projection candidate; optional independent map comparison. | Inspect ISW approximation, radial inversion, shell normalization and source units in the selected release. Do not equate a linear-growth shell method with full density–momentum RS. Test a manufactured radial/angular mode and a matched LCDM window. |
| [CoLoRe repository](https://github.com/damonge/CoLoRe), [wiki](https://github.com/damonge/CoLoRe/wiki), [method paper](https://arxiv.org/abs/2111.05069) | Parallel approximate cosmological realizations with ISW maps. Its documented ISW method uses linear potential growth. Repository identifies GPL-3.0. | Optional reference for large-scale maps and line-of-sight implementation ideas. | Not a full nonlinear RS benchmark. Match density model, smoothing, box cutoff and redshift window. Evaluate small matched spectra before considering selected routines. |
| [GenISW / pyGenISW](https://github.com/knaidoo29/GenISW) | C++ spherical-Bessel reconstruction from radial HEALPix density maps; Python linear auto/cross spectra. README lists MPI/GSL/Boost and NumPy/SciPy/CAMB/healpy dependencies. | Exploratory independent spherical-projection reference. | README explicitly warns it is still being tested; no reusable license was established in this review. Do not vendor until permission/license and correctness are resolved. Start with a single spherical mode and radial-boundary test. |
| [CAMB](https://github.com/cmbant/CAMB), [symbolic source documentation](https://camb.readthedocs.io/en/latest/symbolic.html) | Symbolic temperature-source decomposition exposes an ISW term and custom scalar-source interfaces. | Recommended first independent linear-theory reference, outside the FastPM runtime. | Implement a matched late-time window and finite-box prediction; do not compare against total CMB TT. Pin version and inspect the repository license before redistributing source. |
| [CLASS](https://github.com/lesgourg/class_public) | Independent linear Boltzmann solver. | Optional second theory reference after the first pipeline is matched and validated. | Audit transfer/source selection and units for the chosen version. This survey does not assert a ready-made FastPM ISW adapter. |

## Numerical results versus reusable code

[Cai et al. 2010](https://academic.oup.com/mnras/article/407/1/201/984596) describes full nonlinear potential evolution and ray-traced ISW/RS maps; [Cai et al. 2009](https://arxiv.org/abs/0809.4488) motivates source and cross spectra. Treat these as methodological/numerical references. A paper or a historical map link does not establish a maintained, licensed drop-in implementation or available machine-readable data. Obtain files and provenance before freezing a comparison.

[Jubilee comparison](https://academic.oup.com/mnras/article/446/2/1321/2891886) remains a candidate from the existing project plan; data availability and an executable reuse path were not established in this search. Do not list it as an adopted library or a passed benchmark.

## Recommended evaluation sequence

1. Keep source physics in native FastPM C/MPI, reusing its painter and FFT. There is no verified plug-in replacement for its synchronized density–momentum source in this survey.
2. Inspect the pinned UFalcon release and a minimal shell example. Record which pieces can be adapted, which assumptions differ and what attribution is needed.
3. Build the matched CAMB late-time linear reference for gate 5; retain an independently implemented finite-difference source reference for gate 3.
4. Evaluate CoLoRe only for a scientifically matched large-scale comparison; investigate GenISW only if spherical projection is needed and its warning/license are resolved.
5. Before importing any code: record source URL, version/hash, relevant files, license, citation, approximation, units, adapter boundary, test result and maintenance burden. No external code has been copied or executed yet.

FastPM's local LICENSE is GPL version 3. License labels above are observed repository/package metadata, not a completed compatibility review of selected files. Reuse may mean a separate executable/reference, an adapter, an algorithm reimplementation, or attributed source adoption; choose the least coupling that preserves independent validation.

## 2026-12-17 reference availability update

CAMB2.0.5 installed from a binary wheel in /tmp/fastpm-isw-validation-env for independent linear-reference work. No source vendored and no numerical comparison passed yet. Symbolic custom sources may require a Fortran compiler, which was not found on PATH; standard Weyl/density evolution interfaces are available without custom compilation. The historical Cai map URL was inaccessible through the web tool in this check; this does not establish that the data no longer exist.

## 2026-12-17 numerical reference outcome

CAMB 2.0.5 now passes the matched linear comparison in [gate 5b](isw-gate5b-results.md): potential/source normalization, two late-time finite-band auto/cross predictions and reference convergence. This is not a nonlinear RS benchmark. Direct requests confirmed HTTP 404 at the historical Cai directory and HTTP 403 for the MICE Zenodo record here; preserve access evidence in `validation/reference-scout-20261217/`. No external runtime source was vendored.
