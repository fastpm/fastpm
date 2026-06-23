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
