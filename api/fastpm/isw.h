FASTPM_BEGIN_DECLS

/* Collective trilinear sampling of a real PM source, with periodic wrapping.
 * Position units are comoving Mpc/h; returns source values without weights.
 * All ranks supply the SAME point list/count. Counts are checked collectively;
 * equality of coordinate lists is a caller precondition. Valid pm required.
 * 0<=npoint<=1048576; zero points is a no-op (NULL arrays permitted).
 * Input field and positions are read-only. Output doubles are replicated on
 * each rank, disjoint from both inputs, and unchanged on failure. Returns -1
 * collectively for invalid/nonfinite data, count mismatch, overlap or allocation
 * failure. Does not gather the mesh. Chunk large query lists at the caller.
 */
int fastpm_isw_sample_source(PM *pm, const FastPMFloat *field,
        ptrdiff_t npoint, const double (*position)[3], double *value);


/* Integrate one source-time segment: dimensionless integral S dln(a).
 * Spatial trilinear interpolation and linear interpolation in ln(a) between
 * two read-only source meshes at 0<a_lo<a_hi. Quadrature is trapezoidal over
 * caller-provided increasing log_a nodes within [ln(a_lo),ln(a_hi)]. chi is
 * nonnegative, nonincreasing comoving distance (Mpc/h) at those nodes; geometry
 * is observer+chi*unit_direction with periodic box wrapping. No Tcmb factor.
 * Same times, distances, observer, directions and counts on every rank;
 * valid pm required. Counts are checked collectively. 2<=nnode<=4097;
 * 0<=nray<=1048576. nray=0 is a no-op. For nonempty queries, result must not
 * overlap ANY input. Returns 0 on success, -1 collectively on invalid data,
 * nonfinite fields, overlap or allocation failure; result unchanged on failure.
 * Output is this segment's contribution, not an in-place accumulation. Caller
 * must avoid overlapping intervals and preserve source/observer metadata.
 * This reference implementation is not a scalable production ray distributor.
 */
int fastpm_isw_ray_segment(PM *pm, const FastPMFloat *source_lo,
        const FastPMFloat *source_hi, double a_lo, double a_hi,
        ptrdiff_t nray, const double observer[3], const double (*direction)[3],
        int nnode, const double *log_a, const double *chi, double *result);

struct FastPMDriftFactor;
struct FastPMKickFactor;
/* Experimental gate-3a adapter, ordinary PM only. Input velocities MUST be
 * internal a^2 dx/dt/H0; output velocities are physical km/s. Never feed the
 * output back as input. Input columns and metadata are not modified.
 * cosmology must be the initialized cosmology used to construct the factors.
 * Both forward and backward brackets are supported. Rebuilds local factors
 * at exact requested endpoints; the live integrator is unchanged.
 * Only x and v are time-transformed; other columns are copied as-is and must
 * not be interpreted as synchronized acceleration/potential fields.
 * Validated for radiation-free flat LCDM, without massive neutrinos.
 * out must be a distinct, uninitialized store; on success it owns a deep copy
 * (caller calls fastpm_store_destroy). On rejection out is untouched.
 * Nonfinite used fields and nonfinite transformed positions/velocities are
 * rejected; output ownership is published only after these checks pass.
 * Returns 0 on success, -1 for invalid arguments/brackets/fields or unsupported
 * modes (including PGDC). Local operation, no MPI collectives. Factors may be
 * NULL only when the corresponding input clock already equals a.
 */
int fastpm_isw_synchronized_state(FastPMStore * in, FastPMStore * out,
        struct FastPMDriftFactor * drift, struct FastPMKickFactor * kick,
        double a, const double box[3], FastPMCosmology * cosmology);

/* Collective on pm_comm(pm). Input must be synchronized, physical km/s,
 * wrapped and decomposed for this PM. Four distinct caller-owned pm_alloc
 * arrays receive 1+delta and (1+delta)*v (km/s). Does not mutate particles.
 * Returns -1 collectively on invalid fields, ownership, masses, clocks or
 * buffer aliasing. The caller must pass valid pm/store pointers on all ranks.
 */
int fastpm_isw_paint_momentum(PM * pm, FastPMStore * state,
        FastPMFloat * density, FastPMFloat * momentum[3]);

/* Eulerian density/momentum source S = 2 d(Phi/c^2)/dln(a).
 * delta_k is Fourier density contrast; momentum_k is FFT[(1+delta)*v] with
 * physical peculiar v in km/s at the same a. Uses continuum k in h/Mpc and
 * H=100 E(a) in km/s/(Mpc/h), preserving the caller's FFT normalization.
 * Each differentiated axis's Nyquist component is zero; continuum k^2 is
 * retained in Poisson inversion. The source zero mode is exactly zero.
 * No assignment-window deconvolution, Tcmb, or ray integration is applied.
 * Only initialized flat, radiation-free LCDM/EdS without massive neutrinos
 * is supported. Caller supplies the same cosmology/a on every rank.
 * Collective on pm_comm(pm); valid pm is required on every rank. Returns
 * -1 collectively for invalid arguments, unsupported cosmology, nonfinite
 * input Fourier values or output/input overlap. On failure output is untouched.
 * All four inputs are read-only; source_k is a separate pm_alloc-sized buffer.
 * Kernel controls do not establish evolved-field or sky-map convergence.
 */
int fastpm_isw_momentum_source(PM * pm, const FastPMFloat * delta_k,
        const FastPMFloat * const momentum_k[3], FastPMFloat * source_k,
        double a, FastPMCosmology * cosmology);

/*
 * Linear-theory helpers for the late-time Integrated Sachs-Wolfe effect.
 *
 * These routines follow FastPM's stored-potential convention:
 *
 *   psi(a) = -3/2 Omega_source(1) D(a) / (a R_H^2) * laplace(delta_0)
 *
 * where D(1) = 1 and laplace(delta_0) denotes FastPM's inverse-Laplacian
 * positive delta_0/k^2 result for the present-day linear density field.
 * R_H is HubbleDistance in Mpc/h. The scalar helpers below contain only
 * growth/prefactors: they omit the minus sign and R_H^-2 in psi.
 * The physical ISW source per logarithmic scale factor is 2 d psi/dlog(a).
 */

double
fastpm_isw_phi_growth(double a, FastPMCosmology * c);

double
fastpm_isw_dphi_growth_da(double a, FastPMCosmology * c);

double
fastpm_isw_dphi_growth_dloga(double a, FastPMCosmology * c);

double
fastpm_isw_potential_factor(double a, FastPMCosmology * c);

double
fastpm_isw_dpotential_factor_dloga(double a, FastPMCosmology * c);

double
fastpm_isw_temperature_source_dloga(double a, FastPMCosmology * c);

/*
 * UFalcon-style linear ISW source for an already evolved density field.
 *
 * UFalcon constructs dot(Phi) from the N-body density field and the linear
 * growth rate, dot(Phi) ~ delta(a) [1 - d ln D / d ln a].  This helper is the
 * FastPM-normalized source per logarithmic scale factor multiplying the current
 * density contrast, with the inverse-Laplacian supplied by the map/spherical
 * harmonic projection layer.
 */
double
fastpm_isw_linear_density_source_dloga(double a, FastPMCosmology * c);

/* Fourier linear/semilinear source S = 2 d(Phi/c^2)/dln(a).
 * delta_k is the CURRENT density contrast, not raw particle counts.
 * k is in h/Mpc, box size in Mpc/h. Uses continuum k^-2, sets k=0 to zero,
 * preserves FFT normalization and supports in-place operation.
 * An evolved nonlinear delta with linear growth gives a SEMILINEAR source,
 * not the nonlinear ISW+RS source. No Tcmb or ray quadrature is applied.
 * Validated for flat, radiation-free LCDM with no massive neutrinos.
 */
void
fastpm_isw_linear_source(PM * pm, FastPMFloat * delta_k,
        FastPMFloat * source_k, double a, FastPMCosmology * cosmology);

/* LEGACY, UNVALIDATED: density weighting only, NOT a temperature map.
 * Missing spatial Poisson inversion; disabled in the command-line solver. */
void
fastpm_isw_delta_t_from_hpmap(
        FastPMStore * map,
        int64_t nslice,
        int64_t npix,
        FastPMCosmology * cosmology,
        MPI_Comm comm);

typedef struct FastPMISWUFalconPaintData {
    FastPMCosmology * cosmology;
} FastPMISWUFalconPaintData;

void
fastpm_isw_ufalcon_hp_paintfunc(
        FastPMStore * store,
        ptrdiff_t i,
        FastPMStore * map,
        void * userdata);

FASTPM_END_DECLS
