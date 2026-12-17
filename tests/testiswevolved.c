/* Bounded evolved-source diagnostic. Binary output: 9 samples of density
 * contrast then source, each canonical nmesh^3 doubles, root rank only. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <sys/resource.h>
#include <mpi.h>
#include <fastpm/libfastpm.h>
#include <fastpm/logging.h>
typedef struct {PM *pm; FILE *file; int done[9],n,enabled;} Observer;
static void require(int ok,const char *message) {
 int bad=!ok,any;MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
 if(any){fprintf(stderr,"ISW EVOLVED FAILURE: %s\n",message);MPI_Abort(MPI_COMM_WORLD,2);}
}
static void dump(PM *pm,FastPMFloat *field,FILE *file,int n,int rank) {
 size_t count=(size_t)n*n*n;double *local=calloc(count,sizeof(double)),*global=calloc(count,sizeof(double));
 require(local&&global,"gather allocation");PMXIter x;
 for(pm_xiter_init(pm,&x);!pm_xiter_stop(&x);pm_xiter_next(&x))local[(x.iabs[0]*n+x.iabs[1])*n+x.iabs[2]]=field[x.ind];
 MPI_Reduce(local,global,count,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
 int ok=1;if(rank==0)ok=fwrite(global,sizeof(double),count,file)==count;require(ok,"write fields");free(global);free(local);
}
static int observe(void *context,FastPMEvent *event,void *userdata) {
 FastPMSolver *solver=context;FastPMInterpolationEvent *e=(FastPMInterpolationEvent*)event;Observer *o=userdata;
 for(int j=0;j<9;j++) {
 double a=.7*exp((j-4)*.005);
 if(o->done[j] || !(a>fmin(e->a1,e->a2) && a<=fmax(e->a1,e->a2)))continue;
 FastPMStore state;require(fastpm_isw_synchronized_state(solver->cdm,&state,e->drift,e->kick,a,pm_boxsize(o->pm),solver->cosmology)==0,"synchronized state");
 require(fastpm_store_decompose(&state,(fastpm_store_target_func)FastPMTargetPM,o->pm,solver->comm)==0,"scratch decomposition");
 FastPMFloat *rho=pm_alloc(o->pm),*p[3],*source=pm_alloc(o->pm);
 for(int d=0;d<3;d++)p[d]=pm_alloc(o->pm);
 require(fastpm_isw_paint_momentum(o->pm,&state,rho,p)==0,"painting");
 PMXIter x;for(pm_xiter_init(o->pm,&x);!pm_xiter_stop(&x);pm_xiter_next(&x))rho[x.ind]-=1;
 dump(o->pm,rho,o->file,o->n,solver->ThisTask);
 pm_r2c(o->pm,rho,source);pm_assign(o->pm,source,rho);
 for(int d=0;d<3;d++){pm_r2c(o->pm,p[d],source);pm_assign(o->pm,source,p[d]);}
 require(fastpm_isw_momentum_source(o->pm,rho,(const FastPMFloat * const *)p,source,a,solver->cosmology)==0,"source kernel");
 pm_c2r(o->pm,source);dump(o->pm,source,o->file,o->n,solver->ThisTask);
 for(int d=2;d>=0;d--)pm_free(o->pm,p[d]);pm_free(o->pm,source);pm_free(o->pm,rho);fastpm_store_destroy(&state);
 o->done[j]=1;if(solver->ThisTask==0)fprintf(stderr,"SAMPLE %d %.17g\n",j,a);
 }
 return 0;
}
int main(int argc,char **argv) {
 MPI_Init(&argc,&argv);libfastpm_init();fastpm_set_msg_handler(fastpm_default_msg_handler,MPI_COMM_WORLD,NULL);
 libfastpm_set_memory_bound(384UL*1024*1024);require(argc==5||argc==6,"usage: testiswevolved particles mesh intervals output.bin [EH_norm]");
 int nc=atoi(argv[1]),nm=atoi(argv[2]),steps=atoi(argv[3]),rank;MPI_Comm_rank(MPI_COMM_WORLD,&rank);
 require(nc>=16&&nc<=64&&nm>=16&&nm<=128&&steps>=20&&steps<=640,"bounded dimensions");
 FastPMCosmology c={.h=.7,.Omega_m=.3,.w0=-1,.growth_mode=FASTPM_GROWTH_MODE_LCDM};
 VPMInit vpm[]={{.a_start=0,.pm_nc_factor=1},{.a_start=-1}};
 FastPMConfig config={.nc=nc,.boxsize=400,.alloc_factor=3,.cosmology=&c,.vpminit=vpm,.FORCE_TYPE=FASTPM_FORCE_PM,.PAINTER_TYPE=FASTPM_PAINTER_CIC,.painter_support=2,.KERNEL_TYPE=FASTPM_KERNEL_3_4,.SOFTENING_TYPE=FASTPM_SOFTENING_NONE};
 FastPMSolver solver;fastpm_solver_init(&solver,&config,MPI_COMM_WORLD);
 FastPMFloat *delta=pm_alloc(solver.lptpm);
 double norm=argc==6?atof(argv[5]):10000;require(isfinite(norm)&&norm>0&&norm<=1e8,"bounded spectrum normalization");
 struct fastpm_powerspec_eh_params eh={.Norm=norm,.hubble_param=.7,.omegam=.3,.omegab=.05};
 fastpm_ic_fill_gaussiank(solver.lptpm,delta,1234,FASTPM_DELTAK_GADGET);
 fastpm_ic_induce_correlation(solver.lptpm,delta,(fastpm_fkfunc)fastpm_utils_powerspec_eh,&eh);
 fastpm_solver_setup_lpt(&solver,FASTPM_SPECIES_CDM,delta,NULL,.1);pm_free(solver.lptpm,delta);
 Observer o={.pm=fastpm_create_pm(nm,0,1,400,MPI_COMM_WORLD),.n=nm};
 if(rank==0)o.file=fopen(argv[4],"wb");require(rank!=0||o.file,"open output");
 fastpm_add_event_handler(&solver.event_handlers,FASTPM_EVENT_INTERPOLATION,FASTPM_EVENT_STAGE_BEFORE,observe,&o);
 double *times=malloc((steps+1)*sizeof(double));require(times!=NULL,"times allocation");
 for(int i=0;i<=steps;i++)times[i]=.1*exp(log(8.)*i/steps);
 fastpm_solver_evolve(&solver,times,steps+1);for(int j=0;j<9;j++)require(o.done[j],"missing sample");
 if(rank==0)fclose(o.file);free(times);fastpm_free_pm(o.pm);fastpm_solver_destroy(&solver);
 struct rusage r;getrusage(RUSAGE_SELF,&r);double rss=r.ru_maxrss;
#ifndef __APPLE__
 rss*=1024;
#endif
 double total;MPI_Reduce(&rss,&total,1,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);if(rank==0)fprintf(stderr,"sum_rank_peak_rss_bytes=%.0f\n",total);
 libfastpm_cleanup();MPI_Finalize();return 0;
}
