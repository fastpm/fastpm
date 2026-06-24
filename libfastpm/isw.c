#include <fastpm/libfastpm.h>

double
fastpm_isw_phi_growth(double a, FastPMCosmology * c)
{
    FastPMGrowthInfo growth_info;
    fastpm_growth_info_init(&growth_info, a, c);
    return growth_info.D1 / a;
}

double
fastpm_isw_dphi_growth_da(double a, FastPMCosmology * c)
{
    FastPMGrowthInfo growth_info;
    fastpm_growth_info_init(&growth_info, a, c);
    return DGrowthFactorDa(&growth_info) / a - growth_info.D1 / (a * a);
}

double
fastpm_isw_dphi_growth_dloga(double a, FastPMCosmology * c)
{
    FastPMGrowthInfo growth_info;
    fastpm_growth_info_init(&growth_info, a, c);
    return DGrowthFactorDa(&growth_info) - growth_info.D1 / a;
}

double
fastpm_isw_potential_factor(double a, FastPMCosmology * c)
{
    return 1.5 * Omega_source(1, c) * fastpm_isw_phi_growth(a, c);
}

double
fastpm_isw_dpotential_factor_dloga(double a, FastPMCosmology * c)
{
    return 1.5 * Omega_source(1, c) * fastpm_isw_dphi_growth_dloga(a, c);
}

double
fastpm_isw_temperature_source_dloga(double a, FastPMCosmology * c)
{
    return 2 * fastpm_isw_dpotential_factor_dloga(a, c);
}

double
fastpm_isw_linear_density_source_dloga(double a, FastPMCosmology * c)
{
    FastPMGrowthInfo growth_info;
    fastpm_growth_info_init(&growth_info, a, c);
    return 3 * Omega_source(1, c)
         * (a * DGrowthFactorDa(&growth_info) / growth_info.D1 - 1) / a;
}

void
fastpm_isw_ufalcon_hp_paintfunc(
        FastPMStore * store,
        ptrdiff_t i,
        FastPMStore * map,
        void * userdata)
{
    FastPMISWUFalconPaintData * data = (FastPMISWUFalconPaintData *) userdata;
    double a = store->aemit[i];
    double mass = store->meta.M0 + (store->mass ? store->mass[i] : 0);
    double source = fastpm_isw_linear_density_source_dloga(a, data->cosmology);

    map->mass[i] = mass * source;
    map->rmom[i] = 0;
}
