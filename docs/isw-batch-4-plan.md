# Gate4 — analytic ray integration

2026-12-17; standing authorization active. Gate3c passed22 limited-range controls; no cosmological sky result is implied. Implement and validate two sequential substeps, preserving each failure before dependent work.

## 4a: distributed spatial sampling

Add a collective read-only trilinear sampler of real PM source fields at periodic comoving positions (Mpc/h). Same point list/count on all ranks; output doubles replicated via reduction, no global mesh gather. Keep output untouched on error. Check finite inputs, invalid counts, zero points, wrapping, rank-boundary corners and input preservation. Cap point count at1048576 per call; callers can chunk.

Independent analytic reference: constants, exact grid nodes, affine field within a cell, signed sinusoidal waves (axis and oblique), periodic translations. Mesh16/32/64/128. At fixed evaluation points the float-scaled interpolation error must obey the analytic linear-interpolation curvature bound sum_j(k_j dx_j)^2/8 plus16 float eps times wave amplitude. Demonstrate second-order spatial convergence before integration. MPI1/2/4 agreement <=64 double eps times field scale (same float grid values). Invalid-on-one-rank inputs reject collectively, without output write.

## 4b: one radial/time segment

After4a passes, add an additive segment integrator consuming two source meshes at a_lo<a_hi, observer and unit directions, caller-supplied increasing sample log(a) and corresponding comoving chi values. Trilinear spatial and linear log(a) source interpolation; composite trapezoidal weights in log(a), returning dimensionless DeltaT/Tcmb contribution, no temperature multiplication. Caller owns segment ordering and accumulates disjoint intervals. Source timestamps must bracket all quadrature samples. Require same query data on ranks, valid directions and monotonic times/distances; output untouched on errors.

Separate source-time interpolation from quadrature error. Test zero source exactly, spatially constant source with analytic time integral, plane waves along straight rays with analytic integrals (synthetic linear chi(log a)), periodic-boundary crossing and opposite/signed directions. Compare with independent SciPy quadrature as additional reference. For physical distance samples validate FastPM ComovingDistance against independent quadrature of c/(a²H). Use multiple source intervals for nonlinear time dependence; refine both snapshot spacing and quadrature, rather than assuming extra quadrature repairs source interpolation.

Frozen integration targets: <0.1% relative error for nonzero analytic rays with magnitude>=0.25*max|S|*Delta ln(a); absolute error<=0.001*max|S|*Delta ln(a) near zeros. Demonstrate second-order convergence of trapezoid and source-time interpolation in separate controls. Finest spatial grid128³ for fundamental modes; higher-frequency modes use curvature bounds and are not asserted to meet0.1%. MPI consistency<=1e-12 of integral scale. Validate all before dependent sky statistics.

Plots: sampler error vs mesh spacing with second-order slope; ray recovered vs analytic values; radial/time refinement curves; null and MPI residuals. Save commands/source/config/metrics/failures. Local caps4ranks,2GiB RSS,1GiB evidence,30min diagnostic runtime. This is an experimental reference integration API, not a performance-tuned production lightcone or full-sky map writer. No angular pixelization claim yet.
