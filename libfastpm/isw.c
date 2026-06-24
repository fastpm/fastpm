#include <math.h>
#include <stdint.h>
#include <stdlib.h>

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
         * (1 - a * DGrowthFactorDa(&growth_info) / growth_info.D1) / a;
}

void
fastpm_isw_delta_t_from_hpmap(
        FastPMStore * map,
        int64_t nslice,
        int64_t npix,
        FastPMCosmology * cosmology,
        MPI_Comm comm)
{
    int64_t local_max_slice = -1;
    for (ptrdiff_t i = 0; i < map->np; i++) {
        int64_t slice = map->id[i] / npix;
        if (slice > local_max_slice) {
            local_max_slice = slice;
        }
    }

    int64_t max_slice = -1;
    MPI_Allreduce(&local_max_slice, &max_slice, 1, MPI_LONG_LONG, MPI_MAX, comm);

    size_t nbins = nslice;
    if (max_slice + 1 > nbins) {
        nbins = max_slice + 1;
    }

    double * local_mass = calloc(nbins, sizeof(local_mass[0]));
    double * total_mass = calloc(nbins, sizeof(total_mass[0]));

    for (ptrdiff_t i = 0; i < map->np; i++) {
        int64_t slice = map->id[i] / npix;
        if (slice >= 0 && slice < nbins) {
            local_mass[slice] += map->mass[i];
        }
    }

    MPI_Allreduce(local_mass, total_mass, nbins, MPI_DOUBLE, MPI_SUM, comm);

    for (ptrdiff_t i = 0; i < map->np; i++) {
        int64_t slice = map->id[i] / npix;
        double mean_mass = 0;
        if (slice >= 0 && slice < nbins) {
            mean_mass = total_mass[slice] / npix;
        }

        if (mean_mass > 0) {
            double a = map->aemit[i];
            double delta = map->mass[i] / mean_mass - 1;
            double dloga = 1. / (nslice * a);
            map->mass[i] = cosmology->T_cmb
                         * fastpm_isw_linear_density_source_dloga(a, cosmology)
                         * delta
                         * dloga;
        } else {
            map->mass[i] = 0;
        }
        map->rmom[i] = 0;
    }

    free(local_mass);
    free(total_mass);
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
