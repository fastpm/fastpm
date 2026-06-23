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

FASTPM_END_DECLS
