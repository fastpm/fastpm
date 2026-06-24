#include <stdio.h>
#include <math.h>
#include <mpi.h>

#include <fastpm/libfastpm.h>

static int failures = 0;

static void
require_close(const char * name, double value, double expected, double rtol, double atol)
{
    double tolerance = atol + rtol * fabs(expected);
    if (fabs(value - expected) > tolerance) {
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

int
main(int argc, char * argv[])
{
    MPI_Init(&argc, &argv);

    test_eds_has_no_linear_isw();
    test_lcdm_matches_finite_difference();

    MPI_Finalize();

    return failures ? 1 : 0;
}
