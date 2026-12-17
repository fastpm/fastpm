/* Finite-mode linear-sky control, not a production cosmological map command. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <gsl/gsl_math.h>
#include <sys/resource.h>
#include <mpi.h>
#include <fastpm/libfastpm.h>
#include <fastpm/logging.h>
static void require(int ok,const char *message) {
 int bad=!ok,any;MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
 if(any){fprintf(stderr,"SKY FAILURE: %s\n",message);MPI_Abort(MPI_COMM_WORLD,2);}
}
static void source(PM *pm,FastPMFloat *present,FastPMFloat *evolved,FastPMFloat *out,double a,FastPMCosmology *c) {
 FastPMGrowthInfo growth;fastpm_growth_info_init(&growth,a,c);PMKIter k;
 for(pm_kiter_init(pm,&k);!pm_kiter_stop(&k);pm_kiter_next(&k))for(int q=0;q<2;q++)evolved[k.ind+q]=present[k.ind+q]*growth.D1;
 fastpm_isw_linear_source(pm,evolved,out,a,c);pm_c2r(pm,out);
}
int main(int argc,char **argv) {
 MPI_Init(&argc,&argv);libfastpm_init();fastpm_set_msg_handler(fastpm_default_msg_handler,MPI_COMM_WORLD,NULL);libfastpm_set_memory_bound(384UL*1024*1024);
 int rank;MPI_Comm_rank(MPI_COMM_WORLD,&rank);require(argc==6,"usage: testiswsky mesh time_intervals radial_intervals fixture.txt output.bin");
 int n=atoi(argv[1]),nt=atoi(argv[2]),nr=atoi(argv[3]);require(n>=16&&n<=128&&nt>=4&&nt<=256&&nr>=1&&nr<=16,"bounded dimensions");
 FILE *fixture=fopen(argv[4],"r");require(fixture!=NULL,"fixture open");int nm,np;double box,obs[3],amin;
 require(fscanf(fixture,"%d %d %lf %lf %lf %lf %lf",&nm,&np,&box,&obs[0],&obs[1],&obs[2],&amin)==7,"fixture header");
 require(nm>0&&nm<=24&&np>0&&np<=131072&&box>0&&amin>0&&amin<.75,"fixture bounds");
 int mode[24][3];double coeff[24][2];
 for(int j=0;j<nm;j++)require(fscanf(fixture,"%d %d %d %lf %lf",&mode[j][0],&mode[j][1],&mode[j][2],&coeff[j][0],&coeff[j][1])==5,"mode read");
 double (*dir)[3]=malloc(np*sizeof(*dir)),(*pos)[3]=malloc(np*sizeof(*pos));double *map=calloc(np,sizeof(*map)),*density=malloc(np*sizeof(*density)),*part=malloc(np*sizeof(*part));require(dir&&pos&&map&&density&&part,"ray allocation");
 for(int i=0;i<np;i++){double weight;require(fscanf(fixture,"%lf %lf %lf %lf",&dir[i][0],&dir[i][1],&dir[i][2],&weight)==4,"ray read");}fclose(fixture);
 FastPMCosmology c={.h=.7,.Omega_m=.3,.w0=-1,.growth_mode=FASTPM_GROWTH_MODE_LCDM};fastpm_cosmology_init(&c);
 PM *pm=fastpm_create_pm(n,0,1,box,MPI_COMM_WORLD);FastPMFloat *present=pm_alloc(pm),*evolved=pm_alloc(pm),*f0=pm_alloc(pm),*f1=pm_alloc(pm);
 PMXIter x;for(pm_xiter_init(pm,&x);!pm_xiter_stop(&x);pm_xiter_next(&x)) {
  double val=0;for(int j=0;j<nm;j++){double phase=0;for(int d=0;d<3;d++)phase+=2*M_PI*mode[j][d]*x.iabs[d]/n;val+=coeff[j][0]*cos(phase)+coeff[j][1]*sin(phase);}f0[x.ind]=val;
 }
 /* Keep the painted real density for the independent shell tracer.
  * A forward/inverse FFT round trip is unnecessary for density readout and
  * injects single-precision noise into very weak shell multipoles. */
 FastPMFloat *density_real=pm_alloc(pm);pm_assign(pm,f0,density_real);
 pm_r2c(pm,f0,present);source(pm,present,evolved,f0,amin,&c);
 double tmin=log(amin),ts[17],chi[17];
 for(int seg=0;seg<nt;seg++) {
  double a0=exp(tmin*(1-seg/(double)nt)),a1=exp(tmin*(1-(seg+1)/(double)nt));if(seg==0)a0=amin;if(seg==nt-1)a1=1;
  double t0=log(a0),t1=log(a1);source(pm,present,evolved,f1,a1,&c);
  for(int j=0;j<=nr;j++){ts[j]=t0+(t1-t0)*j/nr;chi[j]=HubbleDistance*ComovingDistance(exp(ts[j]),&c);}ts[0]=t0;ts[nr]=t1;
  require(fastpm_isw_ray_segment(pm,f0,f1,a0,a1,np,obs,(const double (*)[3])dir,nr+1,ts,chi,part)==0,"ray segment");
  for(int i=0;i<np;i++)map[i]+=part[i];FastPMFloat *swap=f0;f0=f1;f1=swap;
 }
 FastPMGrowthInfo growth;fastpm_growth_info_init(&growth,.75,&c);for(pm_xiter_init(pm,&x);!pm_xiter_stop(&x);pm_xiter_next(&x))density_real[x.ind]*=growth.D1;
 double dist=HubbleDistance*ComovingDistance(.75,&c);
 for(int i=0;i<np;i++)for(int d=0;d<3;d++)pos[i][d]=obs[d]+dist*dir[i][d];
 require(fastpm_isw_sample_source(pm,density_real,np,(const double (*)[3])pos,density)==0,"density shell");
 int ok=1;if(rank==0){FILE *out=fopen(argv[5],"wb");ok=out!=NULL;if(out){ok=fwrite(map,sizeof(double),np,out)==np&&fwrite(density,sizeof(double),np,out)==np;fclose(out);}}require(ok,"write maps");
 /* f0/f1 may be swapped; free the two distinct allocations in allocation order. */
 if(nt%2){FastPMFloat *swap=f0;f0=f1;f1=swap;}
 pm_free(pm,density_real);pm_free(pm,f1);pm_free(pm,f0);pm_free(pm,evolved);pm_free(pm,present);fastpm_free_pm(pm);fastpm_cosmology_destroy(&c);free(part);free(density);free(map);free(pos);free(dir);
 struct rusage usage;getrusage(RUSAGE_SELF,&usage);double rss=usage.ru_maxrss;
#ifndef __APPLE__
 rss*=1024;
#endif
 double total;MPI_Reduce(&rss,&total,1,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);if(rank==0)fprintf(stderr,"SKY sum_rank_peak_rss_bytes=%.0f\n",total);
 libfastpm_cleanup();MPI_Finalize();return 0;
}
