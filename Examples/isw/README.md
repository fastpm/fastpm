# ISW analytic example and diagnostic adapter

Follow [the offline workflow](../../docs/isw-offline.md) for fresh-directory build, generation, execution and independent validation commands. `make_linear_sources.py` generates deterministic analytic source meshes. `check_linear_example.py` checks theory and makes a plot. `bundle.py` implements the explicit binary/manifest helpers. `export_evolved_sources.py` converts only the archived gate3c diagnostic layout and does not certify a nonlinear sky.
