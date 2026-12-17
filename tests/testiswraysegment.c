#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <gsl/gsl_math.h>
#include <sys/resource.h>
#include <mpi.h>
#include <fastpm/libfastpm.h>
#include <fastpm/logging.h>
static int failed;
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);failed++;}}while(0)
static void fill(PM *pm,FastPMFloat *f,int c,double amplitude) {
 PMXIter x;int n=pm_nmesh(pm)[0];for(pm_xiter_init(pm,&x);!pm_xiter_stop(&x);pm_xiter_next(&x)) {
 double u=x.iabs[0]/(double)n;
 f[x.ind]=c==0?0:c==1||c==4?amplitude:c==6?amplitude*(2+u):amplitude*cos(2*M_PI*u+.37);
 }
}
int main(int argc,char **argv) {
 MPI_Init(&argc,&argv);libfastpm_init();fastpm_set_msg_handler(fastpm_default_msg_handler,MPI_COMM_WORLD,NULL);libfastpm_set_memory_bound(256UL*1024*1024);
 int rank;MPI_Comm_rank(MPI_COMM_WORLD,&rank);if(argc!=2)MPI_Abort(MPI_COMM_WORLD,2);int n=atoi(argv[1]);if(n<16||n>128)MPI_Abort(MPI_COMM_WORLD,2);
 PM *pm=fastpm_create_pm(n,0,1,400,MPI_COMM_WORLD);FastPMFloat *f0=pm_alloc(pm),*f1=pm_alloc(pm),*saved=pm_alloc(pm);
 double dir[14][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
 for(int i=6;i<14;i++)for(int d=0;d<3;d++)dir[i][d]=(((i-6)>>d)&1?1:-1)/sqrt(3.);
 double t0=log(.5),t1=log(.8),dt=t1-t0,ts[257],chi[257],out[14],obs[3]={399,5,200};
 for(int c=0;c<7;c++) {
  int nodes=c==6?5:257;obs[0]=c==5?400*(.25-.37/(2*M_PI)):c==6?100:399;
  for(int pass=0;pass<(c==6?6:1);pass++,nodes=2*nodes-1) {
   if(c==4)continue;
   fill(pm,f0,c,c==1?2:1);fill(pm,f1,c,c==1?4:c==3||c==6?2:1);pm_assign(pm,f0,saved);
   for(int j=0;j<nodes;j++){ts[j]=t0+dt*j/(nodes-1);chi[j]=80*(1-j/(double)(nodes-1));}ts[0]=t0;ts[nodes-1]=t1;
   CHECK(fastpm_isw_ray_segment(pm,f0,f1,.5,.8,14,obs,(const double (*)[3])dir,nodes,ts,chi,out)==0);
   CHECK(!memcmp(f0,saved,pm_allocsize(pm)*sizeof(*f0)));
   if(c==0)for(int i=0;i<14;i++)CHECK(out[i]==0);
   if(rank==0)for(int i=0;i<14;i++)printf("RAY,%d,%d,%d,%.17g,%.17g,%.17g,%.17g\n",c,nodes,i,dir[i][0],dir[i][1],dir[i][2],out[i]);
  }
 }
 obs[0]=399;
 for(int ns=2;ns<=32;ns*=2) {
  double total[14]={0};
  for(int seg=0;seg<ns;seg++) {
   ts[0]=t0+dt*seg/ns;ts[1]=t0+dt*(seg+1)/ns;
   double a0=exp(ts[0]),a1=exp(ts[1]);ts[0]=log(a0);ts[1]=log(a1);
   chi[0]=80*(1-seg/(double)ns);chi[1]=80*(1-(seg+1)/(double)ns);
   fill(pm,f0,4,a0*a0);fill(pm,f1,4,a1*a1);
   CHECK(fastpm_isw_ray_segment(pm,f0,f1,a0,a1,14,obs,(const double (*)[3])dir,2,ts,chi,out)==0);
   for(int i=0;i<14;i++)total[i]+=out[i];
  }
  if(rank==0)for(int i=0;i<14;i++)printf("RAY,4,%d,%d,%.17g,%.17g,%.17g,%.17g\n",ns,i,dir[i][0],dir[i][1],dir[i][2],total[i]);
 }
 /* Collective rejection must not modify the result. */
 double sentinel[14];for(int i=0;i<14;i++)out[i]=sentinel[i]=12345;
 ts[0]=t0;ts[1]=t1;chi[0]=80;chi[1]=0;double save=dir[0][0];if(rank==0)dir[0][0]=2;
 CHECK(fastpm_isw_ray_segment(pm,f0,f1,.5,.8,14,obs,(const double (*)[3])dir,2,ts,chi,out)==-1);dir[0][0]=save;CHECK(!memcmp(out,sentinel,sizeof(out)));
 ts[1]=t0;CHECK(fastpm_isw_ray_segment(pm,f0,f1,.5,.8,14,obs,(const double (*)[3])dir,2,ts,chi,out)==-1);ts[1]=t1;
 chi[1]=90;CHECK(fastpm_isw_ray_segment(pm,f0,f1,.5,.8,14,obs,(const double (*)[3])dir,2,ts,chi,out)==-1);chi[1]=0;
 CHECK(fastpm_isw_ray_segment(pm,f0,f1,.5,.8,14,obs,(const double (*)[3])dir,2,ts,chi,(double*)f0)==-1);CHECK(!memcmp(out,sentinel,sizeof(out)));
 double saved_time=ts[1];if(rank==0)ts[1]=t1+.1;
 CHECK(fastpm_isw_ray_segment(pm,f0,f1,.5,.8,14,obs,(const double (*)[3])dir,2,ts,chi,out)==-1);ts[1]=saved_time;
 PMXIter cell;pm_xiter_init(pm,&cell);FastPMFloat stored=f1[cell.ind];if(rank==0)f1[cell.ind]=NAN;
 CHECK(fastpm_isw_ray_segment(pm,f0,f1,.5,.8,14,obs,(const double (*)[3])dir,2,ts,chi,out)==-1);f1[cell.ind]=stored;
 CHECK(!memcmp(out,sentinel,sizeof(out)));
 int nrank;MPI_Comm_size(MPI_COMM_WORLD,&nrank);
 if(nrank>1)CHECK(fastpm_isw_ray_segment(pm,f0,f1,.5,.8,rank==0?13:14,obs,(const double (*)[3])dir,2,ts,chi,out)==-1);
 FastPMCosmology cosm={.h=.7,.Omega_m=.3,.w0=-1,.growth_mode=FASTPM_GROWTH_MODE_LCDM};fastpm_cosmology_init(&cosm);
 if(rank==0)for(int j=1;j<=10;j++){double a=.1*j;printf("DIST,%.17g,%.17g\n",a,HubbleDistance*ComovingDistance(a,&cosm));}fastpm_cosmology_destroy(&cosm);
 pm_free(pm,saved);pm_free(pm,f1);pm_free(pm,f0);fastpm_free_pm(pm);int total;MPI_Allreduce(&failed,&total,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
 struct rusage usage;getrusage(RUSAGE_SELF,&usage);double rss=usage.ru_maxrss;
#ifndef __APPLE__
 rss*=1024;
#endif
 double sum;MPI_Reduce(&rss,&sum,1,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
 if(rank==0)fprintf(stderr,"RAY failures=%d sum_rank_peak_rss_bytes=%.0f\n",total,sum);libfastpm_cleanup();MPI_Finalize();return total?1:0;
}
