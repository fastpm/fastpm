FASTPM_BEGIN_DECLS

/*
 * Linear-theory helpers for the late-time Integrated Sachs-Wolfe effect.
 *
 * These routines follow FastPM's stored-potential convention:
 *
 *   phi(a) = 3/2 Omega_source(1) D(a) / a * laplace(delta_0)
 *
 * where D(1) = 1 and laplace(delta_0) denotes FastPM's inverse-Laplacian
 * result for the present-day linear density field. The ISW source per
 * logarithmic scale factor is 2 d phi / d log(a).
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
