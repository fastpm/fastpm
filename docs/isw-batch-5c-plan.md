# Gate 5c — reproducible offline ray-tracing workflow

Proposed bounded integration batch after gates 5a and 5b pass. The source → rays → external comparison plan remains sound, but tested kernels and diagnostic executables alone do not provide a usable project deliverable. Insert an explicit offline/reference workflow gate before external nonlinear comparison and release. This implements the offline-first architecture already chosen in the project plan; it does not replace gate 6.

## Scope and decisions

Provide a documented reference executable using the existing validated ray-segment API. Read a versioned source manifest, canonical source meshes and an explicit ray-direction list; write dimensionless DeltaT/T with complete observer, box, cosmology, source-unit, time-window and numerical-resolution metadata. Use flat radiation-free LCDM, source unit `2d(Phi/c^2)/dln(a)`, Mpc/h positions/distances and no implicit temperature conversion. Retain the legacy density-shell CLI guard.

Keep the first workflow deliberately bounded to the validated reference implementation: meshes up to 128³, at most 131072 rays, at most 256 source times, at most 4 MPI ranks in local tests. Reject inconsistent sizes, missing/nonfinite data, invalid or repeated source times, bad unit tags and invalid ray directions. Canonical input ordering and byte order must be documented. Outputs must not be published as complete after a failed read or integration. No restart support in the first workflow: reject reuse/overwrite of an existing output by default. Avoid silently double-counting source intervals.

Provide a small analytic example and a documented adapter from the existing evolved-source validation output. The analytic generator is example data, not an external numerical benchmark. All full density–momentum claims retain gate 3c's narrow range; arbitrary real simulation inputs still need their own source/mesh/time convergence. No HEALPix, scalable production ray distribution or all-scale RS claim.

## Validation before advancement

1. Parse and round-trip manifest, mesh layout, units and output metadata; fail closed on malformed inputs. Verify outputs are absent or explicitly incomplete on failure.
2. Compare executable output with the independent finite-mode Bessel/direct-ray reference, using the existing 5a bounds (spectra <5%, map/harmonic RMS <1%, angular convergence <0.1%) and matching input fields/windows. Also require agreement with the previously validated in-memory ray path at 1e-5 relative RMS.
3. MPI 1/2/4 output agreement <1e-5 relative RMS; exact input-file preservation. Zero/static source null and hot/cold sign controls.
4. Regression: prior growth/source/ray controls remain passing; existing solver-disabled behavior must remain unchanged. No solver implementation modification is expected for this offline workflow.
5. Demonstrate a documented fresh-directory command that produces metadata, maps and validation plots without relying on hidden /tmp files or this conversation.

Plots: reference/executable map and residual; output-vs-reference spectra; MPI/invalid-input summary. Retain logs and failures. Local caps: 2 GiB RSS, 1 GiB evidence, 30 minutes compute. Freeze any interface details discovered during implementation before running acceptance comparisons. After this gate, review external numerical-reference options; no PR until remaining prerequisites pass.

## Interface frozen before implementation/acceptance

Executable: `src/fastpm-isw-raytrace manifest.txt output.csv [radial_intervals]`, default radial_intervals=4, accepted1..16. The manifest is a strict, versioned text format, not Lua or executable content. It identifies source units, float64 little-endian encoding, cubic mesh, box size, fixed initial control cosmology (Omega_m=.3,h=.7), observer, source-model label, ray file and ordered source times/files. Input file names are simple bundle-local basenames; a bundle may live in a path containing spaces. Source models are explicit linear/semilinear/full_momentum labels; importing an array does not certify that model's physics. Source times must lie within .5≤a≤1 and strictly increase. Grids are16/32/64/128; number of sources2..256.

Each source file contains exactly n³ float64 values in C order `((ix*n)+iy)*n+iz`. Ray file contains exactly nray×3 float64 unit-vector components. Byte order is explicitly little-endian; unsupported host byte order fails clearly. Rank0 reads and validates files; bounded canonical buffers are broadcast and copied into each PM slab. This favors a reviewable reference path, not scalable I/O. FNV-1a64 checksums in the manifest detect accidental input corruption; the Python bundle helper also writes SHA256 provenance. Finite values and float conversion range are checked.

Output is one CSV with comment-prefixed metadata: format/version, dimensionless quantity, source convention/model, cosmology, box/observer, window and source times, spatial/time/radial rules, periodic wrapping, ray count, input checksums and MPI size. Rows contain ray direction and DeltaT/T. Write to an exclusively created temporary file next to the destination, flush/sync/close, then publish with a no-overwrite atomic link. An existing destination is never replaced. Failures leave no completed destination; interrupted writes may leave an explicitly temporary file. No resume or implicit append.

Generate analytic example source meshes at64³ and65 log-time samples, preserving the same twelve modes and windows used in gate5a. Keep source construction and independent analytic validation separate. Compare with the archived in-memory 64³ ray result within1e-5 RMS, and exact Bessel/direct-map reference using the original5a bounds. Reuse source files across MPI/angular tests. A separate adapter converts the existing gate3c binary ordering (9 times × density/source × n³) with logs/provenance checks; conversion is not certification of all input scales.

### Acceptance comparison detail (before full-sky comparison)

The offline executable emits ISW only. Its density cross-spectrum uses the fixed independent analytic density tracer from the gate5a reference; it is not a second executable output. Reuse archived exact-reference arrays and record their SHA256 hashes. Harmonic transforms use the same tested angular convention. The 1e-8 spectral floor and all tolerances stay unchanged. Use both a_min=.5 and .7; compare in-memory agreement and angular192→256 convergence, then MPI1/2/4 on the primary .5 window.
