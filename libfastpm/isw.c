#include <math.h>
#include <gsl/gsl_math.h>
#include <stdint.h>
#include <stdlib.h>

#include <fastpm/libfastpm.h>
#include <fastpm/transfer.h>

static int
isw_buffers_overlap(const void * x, const void * y, size_t bytes)
{
    uintptr_t u = (uintptr_t)x, v = (uintptr_t)y;
    return u <= v ? v - u < bytes : u - v < bytes;
}

int
fastpm_isw_momentum_source(PM * pm, const FastPMFloat * delta_k,
        const FastPMFloat * const momentum_k[3], FastPMFloat * source_k,
        double a, FastPMCosmology * cosmology)
{
    int bad = !delta_k || !momentum_k || !source_k || !cosmology ||
        !isfinite(a) || a <= 0;
    double H = 0, prefactor = 0;
    if (cosmology) {
        bad |= !isfinite(cosmology->Omega_m) || cosmology->Omega_m <= 0 ||
            cosmology->Omega_m > 1 || cosmology->Omega_k != 0 ||
            cosmology->w0 != -1 || cosmology->wa != 0 ||
            cosmology->T_cmb != 0 || cosmology->N_ncdm != 0 ||
            cosmology->Omega_ncdm != 0;
        if (!bad) {
            H = HubbleConstant * HubbleEa(a, cosmology);
            prefactor = 3 * cosmology->Omega_m /
                (a * HubbleDistance * HubbleDistance);
            bad |= !isfinite(H) || H <= 0 || !isfinite(prefactor) ||
                !isfinite(1 / (a * H));
        }
    }
    size_t bytes = pm_allocsize(pm) * sizeof(FastPMFloat);
    if (delta_k && source_k)
        bad |= isw_buffers_overlap(delta_k, source_k, bytes);
    if (momentum_k) for (int d = 0; d < 3; d++) {
        bad |= !momentum_k[d];
        if (momentum_k[d] && source_k)
            bad |= isw_buffers_overlap(momentum_k[d], source_k, bytes);
    }
    /* Check only live Fourier cells, not unused allocation padding. All ranks
     * participate even when an argument is invalid on just one rank. */
    if (!bad) {
        PMKIter k;
        for (pm_kiter_init(pm, &k); !pm_kiter_stop(&k); pm_kiter_next(&k))
            for (int q = 0; q < 2; q++) {
                bad |= !isfinite(delta_k[k.ind+q]);
                for (int d = 0; d < 3; d++)
                    bad |= !isfinite(momentum_k[d][k.ind+q]);
            }
    }
    int any_bad;
    MPI_Allreduce(&bad, &any_bad, 1, MPI_INT, MPI_MAX, pm_comm(pm));
    if (any_bad) return -1;

    const ptrdiff_t * n = pm_nmesh(pm);
    const double * box = pm_boxsize(pm);
    PMKIter k;
    for (pm_kiter_init(pm, &k); !pm_kiter_stop(&k); pm_kiter_next(&k)) {
        double k2 = 0, div_re = 0, div_im = 0;
        for (int d = 0; d < 3; d++) {
            ptrdiff_t mode = k.iabs[d];
            if (mode > n[d]/2) mode -= n[d];
            double kd = 2 * M_PI * mode / box[d];
            k2 += kd * kd;
            /* Do not use the shared derivative helper: its Nyquist handling
             * is not the per-axis real-grid convention required here. */
            if (n[d] % 2 == 0 && k.iabs[d] == n[d]/2) kd = 0;
            div_re -= kd * momentum_k[d][k.ind+1];
            div_im += kd * momentum_k[d][k.ind];
        }
        if (k2 == 0) {
            source_k[k.ind] = source_k[k.ind+1] = 0;
        } else {
            double scale = prefactor / k2;
            source_k[k.ind] = scale * (delta_k[k.ind] + div_re/(a*H));
            source_k[k.ind+1] = scale * (delta_k[k.ind+1] + div_im/(a*H));
        }
    }
    return 0;
}

static int
isw_in_interval(double a, double lo, double hi)
{
    return isfinite(a) && isfinite(lo) && isfinite(hi) &&
        lo > 0 && hi > 0 && a >= fmin(lo, hi) && a <= fmax(lo, hi);
}

int
fastpm_isw_paint_momentum(PM * pm, FastPMStore * state,
        FastPMFloat * density, FastPMFloat * momentum[3])
{
    int bad = !state->x || !state->v || !density || !momentum ||
        !isfinite(state->meta.a_x) || state->meta.a_x <= 0 ||
        state->meta.a_x != state->meta.a_v;
    if (momentum) for (int d = 0; d < 3; d++) {
        bad |= !momentum[d] || momentum[d] == density;
        for (int e = 0; e < d; e++) bad |= momentum[d] == momentum[e];
    }
    int rank;
    MPI_Comm_rank(pm_comm(pm), &rank);
    double mass = 0, total;
    if (state->x && state->v) for (ptrdiff_t i = 0; i < state->np; i++) {
        double m = fastpm_store_get_mass(state, i);
        bad |= !isfinite(m) || m <= 0;
        if (isfinite(m)) mass += m;
        int valid = 1;
        for (int d = 0; d < 3; d++) {
            valid &= isfinite(state->x[i][d]) && state->x[i][d] >= 0 &&
                state->x[i][d] < pm_boxsize(pm)[d];
            bad |= !isfinite(state->v[i][d]);
        }
        bad |= !valid;
        if (valid) bad |= pm_pos_to_rank(pm, state->x[i]) != rank;
    }
    int any_bad;
    MPI_Allreduce(&bad, &any_bad, 1, MPI_INT, MPI_MAX, pm_comm(pm));
    MPI_Allreduce(&mass, &total, 1, MPI_DOUBLE, MPI_SUM, pm_comm(pm));
    if (any_bad || !isfinite(total) || total <= 0) return -1;
    ptrdiff_t * n = pm_nmesh(pm);
    double mean = total / ((double)n[0]*n[1]*n[2]);
    FastPMPainter painter;
    fastpm_painter_init(&painter, pm, FASTPM_PAINTER_CIC, 2);
    fastpm_paint(&painter, density, state, FASTPM_FIELD_DESCR_NONE);
    for (int d = 0; d < 3; d++)
        fastpm_paint(&painter, momentum[d], state,
                (FastPMFieldDescr){COLUMN_VEL, d});
    PMXIter x;
    for (pm_xiter_init(pm, &x); !pm_xiter_stop(&x); pm_xiter_next(&x)) {
        density[x.ind] /= mean;
        for (int d = 0; d < 3; d++) momentum[d][x.ind] /= mean;
    }
    return 0;
}

int
fastpm_isw_synchronized_state(FastPMStore * in, FastPMStore * out,
        FastPMDriftFactor * drift, FastPMKickFactor * kick,
        double a, const double box[3], FastPMCosmology * cosmology)
{
    if (!in || !out || in == out || !box || !cosmology || !isfinite(a) || a <= 0 ||
        !in->x || !in->v || in->pgdc) return -1;
    for (int d = 0; d < 3; d++)
        if (!isfinite(box[d]) || box[d] <= 0) return -1;
    if (drift) {
        if (drift->forcemode != FASTPM_FORCE_PM ||
            drift->nsamples < 2 || drift->nsamples > 32 ||
            !isw_in_interval(a, drift->ai, drift->af) ||
            !isw_in_interval(in->meta.a_x, drift->ai, drift->af)) return -1;
    } else if (in->meta.a_x != a) return -1;
    if (kick) {
        if (kick->forcemode != FASTPM_FORCE_PM || !in->acc ||
            kick->nsamples < 2 || kick->nsamples > 32 ||
            !isw_in_interval(a, kick->ai, kick->af) ||
            !isw_in_interval(in->meta.a_v, kick->ai, kick->af)) return -1;
    } else if (in->meta.a_v != a) return -1;

    /* Validate fields actually used by this transformation before allocating.
     * Acceleration need not be synchronized/copied-finite when no kick is used. */
    for (ptrdiff_t i = 0; i < in->np; i++)
        for (int d = 0; d < 3; d++)
            if (!isfinite(in->x[i][d]) || !isfinite(in->v[i][d]) ||
                (kick && in->meta.a_v != a && !isfinite(in->acc[i][d])))
                return -1;

    /* Publish ownership only after finite transformed output is established.
     * A finite input can still overflow the physical-velocity conversion. */
    FastPMStore *destination = out, scratch;
    out = &scratch;

    fastpm_store_init(out, "ISW synchronized state", in->np_upper,
            in->attributes, FASTPM_MEMORY_FLOATING);
    fastpm_store_copy(in, out);
    /* Both operations read the original state, so drift never sees kicked or
     * converted velocities. No columns are stolen from the live solver. */
    /* The global 32-node tables interpolate intermediate times. Rebuild local
     * factors whose endpoints are precisely the input/output clocks so this
     * diagnostic adapter does not inherit that interpolation error. The live
     * factors and integrator are unchanged. This favors correctness over cost. */
    FastPMSolver local = {0};
    *local.cosmology = *cosmology; /* borrowed, read-only cosmology resources */
    local.config->FORCE_TYPE = FASTPM_FORCE_PM;
    if (drift && in->meta.a_x != a) {
        FastPMDriftFactor exact;
        fastpm_drift_init(&exact, &local, fmin(in->meta.a_x, a),
                drift->ac, fmax(in->meta.a_x, a));
        fastpm_drift_store(&exact, in, out, a);
    }
    if (kick && in->meta.a_v != a) {
        FastPMKickFactor exact;
        fastpm_kick_init(&exact, &local, fmin(in->meta.a_v, a),
                kick->ac, fmax(in->meta.a_v, a));
        fastpm_kick_store(&exact, in, out, a);
    }
    for (ptrdiff_t i = 0; i < out->np; i++)
        for (int d = 0; d < 3; d++) {
            out->v[i][d] *= HubbleConstant / a;
            double x = fmod(out->x[i][d], box[d]);
            out->x[i][d] = x < 0 ? x + box[d] : x;
            if (!isfinite(out->x[i][d]) || !isfinite(out->v[i][d])) {
                fastpm_store_destroy(out);
                return -1;
            }
        }
    *destination = scratch;
    return 0;
}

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
fastpm_isw_linear_source(PM * pm, FastPMFloat * delta_k,
        FastPMFloat * source_k, double a, FastPMCosmology * cosmology)
{
    /* transfer.c uses POSITIVE 1/k^2. The growth coefficient is positive
     * for a decaying overdense potential, hence a positive ISW source. */
    double factor = fastpm_isw_linear_density_source_dloga(a, cosmology)
                  / (HubbleDistance * HubbleDistance);
    fastpm_apply_laplace_transfer(pm, delta_k, source_k, 0);
    fastpm_apply_multiply_transfer(pm, source_k, source_k, factor);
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
