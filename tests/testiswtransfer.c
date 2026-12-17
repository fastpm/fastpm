/* Tabulate validated FastPM scalar source coefficients for external comparison.
 * Source coefficient is per present-day density and must be divided by k_h^2.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <mpi.h>
#include <fastpm/libfastpm.h>
int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    int rank; MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    int n = argc == 2 ? atoi(argv[1]) : 0;
    if (n < 16 || n > 2048) {
        if (rank == 0) fprintf(stderr, "usage: testiswtransfer intervals[16..2048]\n");
        MPI_Finalize(); return 2;
    }
    FastPMCosmology c = {.h=.7, .Omega_m=.3, .w0=-1,
        .growth_mode=FASTPM_GROWTH_MODE_LCDM};
    fastpm_cosmology_init(&c);
    if (rank == 0) {
        puts("a,D,f,potential_coefficient,source_coefficient,chi_mpc_h");
        for (int i=0; i<=n; i++) {
            double a=exp(log(.5)*(1-i/(double)n));
            FastPMGrowthInfo g; fastpm_growth_info_init(&g,a,&c);
            double phi=-1.5*c.Omega_m*g.D1/(a*HubbleDistance*HubbleDistance);
            double source=fastpm_isw_linear_density_source_dloga(a,&c)*g.D1
                /(HubbleDistance*HubbleDistance);
            printf("%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                a,g.D1,g.f1,phi,source,HubbleDistance*ComovingDistance(a,&c));
        }
    }
    fastpm_cosmology_destroy(&c); MPI_Finalize(); return 0;
}
