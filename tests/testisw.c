#include <stdio.h>
#include <math.h>
#include <gsl/gsl_math.h>
#include <string.h>
#include <mpi.h>

#include <fastpm/libfastpm.h>
#include <fastpm/logging.h>

static int failures = 0;

static void
require_close(const char * name, double value, double expected, double rtol, double atol)
{
    double tolerance = atol + rtol * fabs(expected);
    if (!isfinite(value) || !isfinite(expected) || fabs(value - expected) > tolerance) {
        fprintf(stderr, "%s: got %.17g expected %.17g tolerance %.17g\n",
                name, value, expected, tolerance);
        failures++;
    }
}

static void
require_true(const char * name, int condition)
{
    if (!condition) {
        fprintf(stderr, "%s failed\n", name);
        failures++;
    }
}

static void
init_cosmology(FastPMCosmology * c, double Omega_m)
{
    *c = (FastPMCosmology) {
        .h = 0.7,
        .Omega_m = Omega_m,
        .Omega_k = 0,
        .w0 = -1,
        .wa = 0,
        .T_cmb = 0,
        .N_eff = 0,
        .N_nu = 0,
        .N_ncdm = 0,
        .growth_mode = FASTPM_GROWTH_MODE_LCDM,
    };
    fastpm_cosmology_init(c);
}

static void
test_eds_has_no_linear_isw(void)
{
    FastPMCosmology c;
    init_cosmology(&c, 1.0);

    const double avals[] = {0.1, 0.25, 0.5, 1.0};
    for (int i = 0; i < 4; i++) {
        double a = avals[i];
        require_close("EdS phi growth", fastpm_isw_phi_growth(a, &c), 1.0, 1e-10, 1e-12);
        require_close("EdS dphi/dloga", fastpm_isw_dphi_growth_dloga(a, &c), 0.0, 0.0, 2e-11);
        require_close("EdS ISW source", fastpm_isw_temperature_source_dloga(a, &c), 0.0, 0.0, 4e-11);
    }

    fastpm_cosmology_destroy(&c);
}

static void
test_lcdm_matches_finite_difference(void)
{
    FastPMCosmology c;
    init_cosmology(&c, 0.3);

    const double a = 0.7;
    const double da = 1e-5;
    double finite = (fastpm_isw_phi_growth(a + da, &c) - fastpm_isw_phi_growth(a - da, &c)) / (2 * da);
    double analytic = fastpm_isw_dphi_growth_da(a, &c);

    require_close("LCDM dphi/da finite difference", analytic, finite, 2e-5, 2e-9);
    require_close("LCDM dphi/dloga relation", fastpm_isw_dphi_growth_dloga(a, &c), a * analytic, 1e-12, 1e-12);
    require_close("LCDM potential factor",
            fastpm_isw_potential_factor(a, &c),
            1.5 * Omega_source(1, &c) * fastpm_isw_phi_growth(a, &c),
            1e-12,
            1e-12);
    require_close("LCDM ISW source factor",
            fastpm_isw_temperature_source_dloga(a, &c),
            2 * fastpm_isw_dpotential_factor_dloga(a, &c),
            1e-12,
            1e-12);
    require_close("LCDM current-density source",
            fastpm_isw_linear_density_source_dloga(a, &c),
            - fastpm_isw_temperature_source_dloga(a, &c) / fastpm_isw_phi_growth(a, &c) * (1 / a),
            1e-12,
            1e-12);
    require_true("LCDM UFalcon density source is positive",
            fastpm_isw_linear_density_source_dloga(a, &c) > 0);

    require_true("LCDM FastPM-convention potential decays",
            fastpm_isw_dpotential_factor_dloga(a, &c) < 0);

    fastpm_cosmology_destroy(&c);
}

static void
test_linear_mesh(int table)
{
    const int n = 16;
    const double box = 400, a = 0.7;
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    libfastpm_init();
    fastpm_set_msg_handler(fastpm_default_msg_handler, MPI_COMM_WORLD, NULL);
    PM * pm = fastpm_create_pm(n, 0, 1, box, MPI_COMM_WORLD);
    FastPMFloat * real = pm_alloc(pm);
    FastPMFloat * delta = pm_alloc(pm);
    FastPMFloat * source = pm_alloc(pm);
    FastPMCosmology c;
    init_cosmology(&c, 0.3);
    /* Independent finite difference of potential growth: no source helper. */
    double eps = 1e-4;
    double derivative = (fastpm_isw_phi_growth(a*exp(eps), &c)
                       - fastpm_isw_phi_growth(a*exp(-eps), &c))/(2*eps);
    double coeff = -3*c.Omega_m*derivative
                 / (a*fastpm_isw_phi_growth(a, &c)*HubbleDistance*HubbleDistance);
    const int modes[][3] = {{0,0,0}, {1,0,0}, {0,1,0}, {0,0,1},
                            {1,2,3}, {2,0,0}, {4,0,0}, {8,0,0}};
    if (table == 1 && rank == 0)
        puts("mx,my,mz,k,expected_amplitude,max_relative_error,max_absolute_error,inplace_error");
    for (int j = 0; j < 8; j++) {
        const int * m = modes[j];
        double k2 = pow(2*M_PI/box, 2)*(m[0]*m[0]+m[1]*m[1]+m[2]*m[2]);
        double amp = k2 > 0 ? coeff/k2 : 0;
        PMXIter x;
        pm_clear(pm, real);
        for (pm_xiter_init(pm, &x); !pm_xiter_stop(&x); pm_xiter_next(&x)) {
            double phase = 2*M_PI/n*(m[0]*x.iabs[0]+m[1]*x.iabs[1]+m[2]*x.iabs[2]);
            real[x.ind] = 2 + cos(phase) + 0.3*sin(phase);
        }
        pm_r2c(pm, real, delta);
        fastpm_isw_linear_source(pm, delta, source, a, &c);
        fastpm_isw_linear_source(pm, delta, delta, a, &c);
        double local_alias = 0, alias;
        PMKIter k;
        for (pm_kiter_init(pm, &k); !pm_kiter_stop(&k); pm_kiter_next(&k)) {
            for (int d = 0; d < 2; d++)
                local_alias = fmax(local_alias, fabs(delta[k.ind+d]-source[k.ind+d]));
        }
        MPI_Allreduce(&local_alias, &alias, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        pm_c2r(pm, source);
        double local_error = 0, error;
        double local_slice[256] = {0}, slice[256];
        for (pm_xiter_init(pm, &x); !pm_xiter_stop(&x); pm_xiter_next(&x)) {
            double phase = 2*M_PI/n*(m[0]*x.iabs[0]+m[1]*x.iabs[1]+m[2]*x.iabs[2]);
            double expected = amp*(cos(phase)+0.3*sin(phase));
            if (x.iabs[2] == 0)
                local_slice[x.iabs[0]*n+x.iabs[1]] = source[x.ind];
            require_true("finite mesh source", isfinite(source[x.ind]));
            local_error = fmax(local_error, fabs(source[x.ind]-expected));
        }
        if (table == 2 && j == 4) {
            MPI_Reduce(local_slice, slice, 256, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
            if (rank == 0) {
                puts("x,y,measured,expected");
                for (int ix = 0; ix < n; ix++) for (int iy = 0; iy < n; iy++) {
                    double phase = 2*M_PI/n*(m[0]*ix+m[1]*iy);
                    printf("%d,%d,%.17g,%.17g\n", ix, iy, slice[ix*n+iy],
                        amp*(cos(phase)+0.3*sin(phase)));
                }
            }
        }
        MPI_Allreduce(&local_error, &error, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        /* PM wave-number tables use float even in a double-precision build. */
        require_close("plane-wave mesh source", error, 0, 0, 2e-6*fabs(amp)+1e-12);
        require_close("in-place Fourier source", alias, 0, 0, 0);
        if (table == 1 && rank == 0)
            printf("%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                m[0], m[1], m[2], sqrt(k2), amp,
                amp ? error/fabs(amp) : 0, error, alias);
    }
    fastpm_cosmology_destroy(&c);
    pm_free(pm, source);
    pm_free(pm, delta);
    pm_free(pm, real);
    fastpm_free_pm(pm);
    libfastpm_cleanup();
}

int
main(int argc, char * argv[])
{
    MPI_Init(&argc, &argv);

    test_eds_has_no_linear_isw();
    test_lcdm_matches_finite_difference();

    if (argc == 1 || (argc == 2 && (strcmp(argv[1], "--mesh-table") == 0 || strcmp(argv[1], "--mesh-slice") == 0)))
        test_linear_mesh(argc == 1 ? 0 : (strcmp(argv[1], "--mesh-slice") == 0 ? 2 : 1));

    /* Machine-readable values from the actual C implementation, for an
     * independent growth-ODE reference in validate-isw-growth.py. */
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (argc == 2 && strcmp(argv[1], "--table") == 0 && rank == 0) {
        puts("omega_m,a,phi_growth,dphi_dloga,density_source");
        const double omegas[] = {1.0, 0.3};
        for (int j = 0; j < 2; j++) {
            FastPMCosmology c;
            init_cosmology(&c, omegas[j]);
            for (int i = 0; i <= 100; i++) {
                double a = exp(log(0.05) * (1.0 - i / 100.0));
                printf("%.17g,%.17g,%.17g,%.17g,%.17g\n", omegas[j], a,
                        fastpm_isw_phi_growth(a, &c),
                        fastpm_isw_dphi_growth_dloga(a, &c),
                        fastpm_isw_linear_density_source_dloga(a, &c));
            }
            fastpm_cosmology_destroy(&c);
        }
    }

    int total_failures;
    MPI_Allreduce(&failures, &total_failures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Finalize();

    return total_failures ? 1 : 0;
}
