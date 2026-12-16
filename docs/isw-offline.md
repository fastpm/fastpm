# Offline ISW reference workflow

`src/fastpm-isw-raytrace` integrates explicitly supplied source meshes along periodic rays. It uses the tested distributed trilinear sampler and segment quadrature. It is a bounded reference workflow, not a scalable lightcone producer. It does not infer a physical source from density snapshots.

## Reproduce the analytic example

From the FastPM checkout, with the usual MPI/GSL build environment:

```sh
make -j2
python3 -m venv ../.venv-isw
../.venv-isw/bin/python -m pip install numpy scipy matplotlib
../.venv-isw/bin/python Examples/isw/make_linear_sources.py --output ../isw-example
mpiexec -n 1 src/fastpm-isw-raytrace ../isw-example/manifest.txt ../isw-example/map.csv 4
../.venv-isw/bin/python Examples/isw/check_linear_example.py \
  --bundle ../isw-example --map ../isw-example/map.csv --output ../isw-example-check
```

Use fresh directories and output paths. The generator writes 65 meshes at64³,131072 Gauss–Legendre/azimuth rays, checksums and quadrature metadata (~140 MiB). The checker independently solves growth, distances and exact spherical-Bessel integrals, writes metrics, theory arrays and `validation.png`, and exits nonzero on accuracy failure. NumPy/SciPy/Matplotlib are example/validation dependencies; the C executable does not require Python. This is a twelve-mode diagnostic, not a cosmological ensemble. Smaller example resolutions can run but may fail the unchanged accuracy criteria.

## Input contract, version1

The strict whitespace-separated manifest contains these records in order (the hashes below are placeholders; use the bundle helper to calculate them):

```text
FASTPM_ISW_SOURCE 1
units S_DLOGA_PHI_C2 Mpc_h
encoding float64_le
grid 64 4000
cosmology flat_lcdm 0.3 0.7
observer 1480 1720 2040
source_model linear
rays 131072 rays.bin <16-hex-FNV1a64>
sources 65
0.5 source-000.bin <16-hex-FNV1a64>
...
1 source-064.bin <16-hex-FNV1a64>
```

- Source: **S=2 d(Phi/c²)/d ln(a)**, dimensionless per ln(a); positions, box and distances: Mpc/h. The integral is ΔT/T=∫S(x(a),a)d ln(a), without optical-depth weighting. No temperature factor is applied.
- Source file: exactly n³ little-endian IEEE float64 values, C order `((ix*n)+iy)*n+iz`; mesh positions are `(ix,iy,iz)*L/n`. Internal precision is the configured FastPMFloat and is recorded in output.
- Ray file: exactly nray×3 little-endian float64 unit-vector components. Each ray starts at the observer and points toward increasing comoving distance. Norm² must agree with1 within1e-10.
- Supported initial controls: mesh16/32/64/128; positive finite box;2..256 source times, strictly increasing within .5≤a≤1;1..131072 rays; Ωm=.3,h=.7,flat radiation-free LCDM. Other cosmologies require an extension and new validation. Local acceptance tests use MPI1/2/4.
- Filenames are bundle-local basenames using letters,digits,underscore,hyphen or dot; neither `.` nor `..` is accepted. Paths containing spaces are supported when shell-quoted. No trailing manifest content/comments are accepted.
- Every binary file must match size and FNV-1a64 checksum and contain finite values. Sources must fit float32 range even in a double-precision build. Python also writes SHA256 provenance. FNV is accidental-corruption detection, not authentication.
- `source_model` is `linear`, `semilinear` or `full_momentum`. This is a caller label, **not scientific certification**.

Rank0 reads each mesh, broadcasts a bounded canonical buffer and copies values into the distributed PM slabs. Only two source meshes are retained. Spatial interpolation is periodic trilinear, temporal interpolation linear in ln(a), and integration trapezoidal on1..16 radial intervals per source segment (default4). A 384 MiB internal FastPM memory bound applies per rank; canonical and ray buffers are additional. There is no restart, streaming simulation hook or HEALPix dependency.

## Output and failure behavior

CSV columns are `nx,ny,nz,DeltaT_over_T`. Comment lines contain `FASTPM_ISW_MAP 1`, JSON metadata and a final row-count marker. Metadata records units, source model, actual internal precision, cosmology, observer, box, time window, every source time/file/checksum, ray checksum, interpolation, quadrature, MPI size and absence of temperature/optical-depth factors. `Examples/isw/bundle.py:read_map` checks completion, dimensions and finite rows.

A completed destination is published only after all input reads and integrations succeed. The tool creates an exclusive temporary file beside the destination, flushes/syncs/closes it and atomically links it to the final name without overwriting. Existing files/directories are rejected. No implicit append or double counting. An interrupted process may leave a clearly named `.tmp.<pid>` file; the reader should consume only the requested final path. Filesystems must support hard links for atomic publication.

## Evolved-source diagnostic adapter

```sh
../.venv-isw/bin/python Examples/isw/export_evolved_sources.py \
  --input-run ../validation/gate3c-20261217/strong-p32-m64-s160-r2 \
  --mesh 64 --output ../isw-evolved-diagnostic
mpiexec -n 2 src/fastpm-isw-raytrace \
  ../isw-evolved-diagnostic/manifest.txt ../isw-evolved-diagnostic/map.csv
```

This adapter specifically requires the archived gate3c `fields.bin`, `stderr.log`, `config.json` and `testiswevolved.c`. It verifies the nine ordered samples, mesh configuration and binary size, extracts the source half of each snapshot byte-for-byte and records input/configuration/code provenance. It is **not a generic snapshot importer**. Gate3c certifies only a=.7 and the aggregate0<k≤.0314159h/Mpc control band. These unfiltered meshes and derived skies require further validation; an I/O smoke test does not establish nonlinear ISW/RS map accuracy.

## Scope

See [gate5c plan](isw-batch-5c-plan.md) for frozen bounds and [project plan](isw-project-plan.md) for remaining external numerical, regression and release gates. Arbitrary simulation meshes require source, temporal, spatial, radial, angular and volume convergence. Periodic repetition can imprint repeated structures. No all-scale nonlinear accuracy, missing-mode correction, production scaling or full CMB temperature-spectrum claim is made. The legacy density-shell CLI remains disabled.
