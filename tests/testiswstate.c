#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <gsl/gsl_math.h>
#include <float.h>
#include <sys/resource.h>
#include <mpi.h>
#include <fastpm/libfastpm.h>
#include <fastpm/logging.h>
static int failures;
#define CHECK(c) do {if(!(c)){fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#c);failures++;}}while(0)
static int finish(void) {
 struct rusage usage;getrusage(RUSAGE_SELF,&usage);double rss=usage.ru_maxrss;
#ifndef __APPLE__
 rss*=1024;
#endif
 double aggregate;int total,rank;MPI_Comm_rank(MPI_COMM_WORLD,&rank);
 MPI_Allreduce(&failures,&total,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
 MPI_Reduce(&rss,&aggregate,1,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
 if(rank==0)fprintf(stderr,"ISW_TEST failures=%d sum_rank_peak_rss_bytes=%.0f\n",total,aggregate);
 libfastpm_cleanup();MPI_Finalize();return total?1:0;
}
static void unchanged(FastPMStore *p,FastPMStore *save,FastPMStore *header) {
 CHECK(p->np==header->np && p->np_upper==header->np_upper && p->attributes==header->attributes);
 CHECK(!memcmp(&p->meta,&header->meta,sizeof(p->meta)));
 for(int j=0;j<32;j++) {CHECK(p->columns[j]==header->columns[j]);if(p->columns[j])
 CHECK(!memcmp(p->columns[j],save->columns[j],p->np*p->_column_info[j].elsize));}
}
static void paint_test(int rank) {
 PM *pm=fastpm_create_pm(16,0,1,400,MPI_COMM_WORLD);
 FastPMStore p,save;
 FastPMColumnTags attrs=COLUMN_POS|COLUMN_VEL|COLUMN_ID|COLUMN_MASS;
 fastpm_store_init(&p,"paint fixture",4096,attrs,FASTPM_MEMORY_FLOATING);
 p.np=0;p.meta.M0=1;p.meta.a_x=p.meta.a_v=.5;
 for(int id=0;id<4096;id++) {
 int ijk[3]={id/256,(id/16)%16,id%16};double x[3];
 for(int d=0;d<3;d++) x[d]=fmod(25*(ijk[d]+.25)+8*sin(2*M_PI*ijk[d]/16)+395,400);
 if(pm_pos_to_rank(pm,x)!=rank)continue;
 int i=p.np++;p.id[i]=id;p.mass[i]=.25*(id%3);memcpy(p.x[i],x,sizeof(x));
 }
 fastpm_store_init(&save,"paint saved",4096,attrs,FASTPM_MEMORY_FLOATING);
 FastPMFloat *rho=pm_alloc(pm),*mom[3];for(int d=0;d<3;d++)mom[d]=pm_alloc(pm);
 if(rank==0) puts("paint,case,index,density,px,py,pz");
 for(int c=0;c<3;c++) {
 for(int i=0;i<p.np;i++){int id=p.id[i];p.v[i][0]=c==2?0:100+(c==1?id%7:0);p.v[i][1]=c==2?0:-50+(c==1?id%5:0);p.v[i][2]=c==1?id%3-1:0;}
 fastpm_store_copy(&p,&save);FastPMStore header=p;
 CHECK(fastpm_isw_paint_momentum(pm,&p,rho,mom)==0);unchanged(&p,&save,&header);
 double local[4*4096]={0},global[4*4096];PMXIter x;
 for(pm_xiter_init(pm,&x);!pm_xiter_stop(&x);pm_xiter_next(&x)) {
 int k=x.iabs[0]*256+x.iabs[1]*16+x.iabs[2];local[4*k]=rho[x.ind];
 for(int d=0;d<3;d++)local[4*k+d+1]=mom[d][x.ind];
 if(c==2)for(int d=0;d<3;d++)CHECK(mom[d][x.ind]==0);
 }
 MPI_Reduce(local,global,4*4096,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
 if(rank==0)for(int i=0;i<4096;i++)printf("paint,%d,%d,%.17g,%.17g,%.17g,%.17g\n",c,i,global[4*i],global[4*i+1],global[4*i+2],global[4*i+3]);
 }
 /* Collective rejection, including a fault on only rank zero. */
 p.meta.a_v=rank==0?.4:.5;CHECK(fastpm_isw_paint_momentum(pm,&p,rho,mom)==-1);p.meta.a_v=.5;
 FastPMFloat *aliased[3]={rho,mom[1],mom[2]};CHECK(fastpm_isw_paint_momentum(pm,&p,rho,aliased)==-1);
 for(int d=2;d>=0;d--)pm_free(pm,mom[d]);pm_free(pm,rho);
 fastpm_store_destroy(&save);fastpm_store_destroy(&p);fastpm_free_pm(pm);
}
typedef struct {int enabled,checkpoint;} Observer;
static int observer(void *context,FastPMEvent *event,void *userdata) {
 FastPMSolver *solver=context;FastPMInterpolationEvent *e=(FastPMInterpolationEvent*)event;Observer *o=userdata;
 FastPMStore *p=solver->cdm;
 if(o->enabled) {
  FastPMStore save,out;fastpm_store_init(&save,"observer saved",p->np_upper,p->attributes,FASTPM_MEMORY_FLOATING);
  fastpm_store_copy(p,&save);FastPMStore header=*p;
  double a=(e->a1+e->a2)/2;
  int rc=fastpm_isw_synchronized_state(p,&out,e->drift,e->kick,a,pm_boxsize(solver->basepm),solver->cosmology);
  if(rc)fprintf(stderr,"adapter rejected a=%g x=%g v=%g drift=[%g,%g] kick=[%g,%g]\n",a,p->meta.a_x,p->meta.a_v,e->drift->ai,e->drift->af,e->kick->ai,e->kick->af);
  CHECK(rc==0);
  if(rc==0){CHECK(out.meta.a_x==a && out.meta.a_v==a);fastpm_store_destroy(&out);}
  unchanged(p,&save,&header);fastpm_store_destroy(&save);
 }
 double local[4096*6]={0},global[4096*6];int count[4096]={0},counts[4096];
 for(int i=0;i<p->np;i++){int id=p->id[i];CHECK(id>=0&&id<4096);if(id<0||id>=4096)continue;count[id]++;
 for(int d=0;d<3;d++){local[6*id+d]=p->x[i][d];local[6*id+3+d]=p->v[i][d];}}
 MPI_Reduce(local,global,4096*6,MPI_DOUBLE,MPI_SUM,0,solver->comm);
 MPI_Reduce(count,counts,4096,MPI_INT,MPI_SUM,0,solver->comm);
 if(solver->ThisTask==0)for(int i=0;i<4096;i++){CHECK(counts[i]==1);printf("evolve,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",o->checkpoint,i,p->meta.a_x,p->meta.a_v,global[6*i],global[6*i+1],global[6*i+2],global[6*i+3],global[6*i+4],global[6*i+5]);}
 o->checkpoint++;return 0;
}
static void evolve_test(int enabled,int rank) {
 FastPMCosmology c={.h=.7,.Omega_m=.3,.w0=-1,.growth_mode=FASTPM_GROWTH_MODE_LCDM};
 VPMInit vpm[]={{.a_start=0,.pm_nc_factor=1},{.a_start=-1}};
 FastPMConfig config={.nc=16,.boxsize=400,.alloc_factor=2,.cosmology=&c,.vpminit=vpm,
 .FORCE_TYPE=FASTPM_FORCE_PM,.PAINTER_TYPE=FASTPM_PAINTER_CIC,.painter_support=2,
 .KERNEL_TYPE=FASTPM_KERNEL_3_4,.SOFTENING_TYPE=FASTPM_SOFTENING_NONE};
 FastPMSolver solver;fastpm_solver_init(&solver,&config,MPI_COMM_WORLD);
 FastPMFloat *delta=pm_alloc(solver.lptpm);
 struct fastpm_powerspec_eh_params eh={.Norm=10000,.hubble_param=.7,.omegam=.3,.omegab=.05};
 fastpm_ic_fill_gaussiank(solver.lptpm,delta,1234,FASTPM_DELTAK_GADGET);
 fastpm_ic_induce_correlation(solver.lptpm,delta,(fastpm_fkfunc)fastpm_utils_powerspec_eh,&eh);
 fastpm_solver_setup_lpt(&solver,FASTPM_SPECIES_CDM,delta,NULL,.1);
 pm_free(solver.lptpm,delta);Observer o={enabled,0};
 fastpm_add_event_handler(&solver.event_handlers,FASTPM_EVENT_INTERPOLATION,FASTPM_EVENT_STAGE_BEFORE,observer,&o);
 if(rank==0)puts("evolve,checkpoint,id,ax,av,x,y,z,vx,vy,vz");
 double times[]={.1,.2,.3};fastpm_solver_evolve(&solver,times,3);
 CHECK(o.checkpoint>=3);fastpm_solver_destroy(&solver);
}
static void invalid_state_test(void) {
 FastPMStore p,out,sentinel;const double box[3]={400,400,400};
 FastPMSolver solver={0};solver.config->FORCE_TYPE=FASTPM_FORCE_PM;
 *solver.cosmology=(FastPMCosmology){.h=.7,.Omega_m=.3,.w0=-1,.growth_mode=FASTPM_GROWTH_MODE_LCDM};
 fastpm_cosmology_init(solver.cosmology);
 fastpm_store_init(&p,"invalid state",1,COLUMN_POS|COLUMN_VEL|COLUMN_ACC,FASTPM_MEMORY_FLOATING);p.np=1;
 FastPMKickFactor kick;fastpm_kick_init(&kick,&solver,.1,.1,.2);
 for(int c=0;c<4;c++) {
  p.meta.a_x=p.meta.a_v=.2;
  for(int d=0;d<3;d++){p.x[0][d]=10;p.v[0][d]=1;p.acc[0][d]=0;}
  if(c==0)p.x[0][0]=NAN;
  if(c==1)p.v[0][0]=NAN;
  if(c==2){p.acc[0][0]=NAN;p.meta.a_v=.15;}
  if(c==3)p.v[0][0]=FLT_MAX;
  memset(&out,0x5a,sizeof(out));sentinel=out;
  int rc=fastpm_isw_synchronized_state(&p,&out,NULL,c==2?&kick:NULL,.2,box,solver.cosmology);
  CHECK(rc==-1);
  if(rc==0)fastpm_store_destroy(&out);
  else CHECK(!memcmp(&out,&sentinel,sizeof(out)));
 }
 fastpm_store_destroy(&p);fastpm_cosmology_destroy(solver.cosmology);
}
int main(int argc,char **argv) {
 MPI_Init(&argc,&argv);libfastpm_init();
 fastpm_set_msg_handler(fastpm_default_msg_handler,MPI_COMM_WORLD,NULL);
 libfastpm_set_memory_bound(256UL*1024*1024);
 int rank;MPI_Comm_rank(MPI_COMM_WORLD,&rank);
 if(argc==2 && (!strcmp(argv[1],"--evolve-on")||!strcmp(argv[1],"--evolve-off"))){evolve_test(!strcmp(argv[1],"--evolve-on"),rank);return finish();}
 if(argc==2 && !strcmp(argv[1],"--invalid")){invalid_state_test();return finish();}
 if(argc==2 && !strcmp(argv[1],"--paint")){paint_test(rank);return finish();}
 FastPMSolver solver={0};solver.config->FORCE_TYPE=FASTPM_FORCE_PM;
 *solver.cosmology=(FastPMCosmology){.h=.7,.Omega_m=.3,.w0=-1,.growth_mode=FASTPM_GROWTH_MODE_LCDM};
 fastpm_cosmology_init(solver.cosmology);
 FastPMStore p,save,out; const double box[3]={400,400,400};
 FastPMColumnTags attrs=COLUMN_POS|COLUMN_VEL|COLUMN_ACC|COLUMN_ID|COLUMN_MASS;
 fastpm_store_init(&p,"fixture",4096,attrs,FASTPM_MEMORY_FLOATING);p.np=4096;
 p.meta.M0=1;
 for(int i=0;i<p.np;i++){p.id[i]=i;p.mass[i]=.25*(i%3);for(int d=0;d<3;d++){
 p.x[i][d]=fmod(399.9+25*(i%16)+.13*d,400);p.v[i][d]=(float[]){1,-2,0}[d];p.acc[i][d]=0;}}
 fastpm_store_init(&save,"saved",4096,attrs,FASTPM_MEMORY_FLOATING);
 if(rank==0) puts("case,a,ax,av,x0,x1,x2,v0,v1,v2,unchanged");
 double avals[]={.1,.5,1};
 for(int j=0;j<3;j++) {
 p.meta.a_x=p.meta.a_v=avals[j];fastpm_store_copy(&p,&save);FastPMStore header=p;
 CHECK(fastpm_isw_synchronized_state(&p,&out,NULL,NULL,avals[j],box,solver.cosmology)==0);
 for(int i=0;i<p.np;i++)for(int d=0;d<3;d++)CHECK(fabs(out.v[i][d]-p.v[i][d]*HubbleConstant/avals[j])<=8*FLT_EPSILON*fmax(1,2*HubbleConstant/avals[j]));
 CHECK(out.x!=p.x && out.v!=p.v);unchanged(&p,&save,&header);
 if(rank==0)printf("unit,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d\n",avals[j],out.meta.a_x,out.meta.a_v,out.x[0][0],out.x[0][1],out.x[0][2],out.v[0][0],out.v[0][1],out.v[0][2],failures==0);
 fastpm_store_destroy(&out);
 }
 FastPMDriftFactor drift;FastPMKickFactor kick;
 fastpm_drift_init(&drift,&solver,.1,.15,.2);fastpm_kick_init(&kick,&solver,.1,.1,.2);
 p.meta.a_x=.1;p.meta.a_v=.15;fastpm_store_copy(&p,&save);FastPMStore header=p;
 double times[]={.1,.15,.2};
 for(int j=0;j<3;j++) {
 CHECK(fastpm_isw_synchronized_state(&p,&out,&drift,&kick,times[j],box,solver.cosmology)==0);
 CHECK(out.meta.a_x==times[j] && out.meta.a_v==times[j]);unchanged(&p,&save,&header);
 if(rank==0)printf("drift,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d\n",times[j],out.meta.a_x,out.meta.a_v,out.x[0][0],out.x[0][1],out.x[0][2],out.v[0][0],out.v[0][1],out.v[0][2],failures==0);
 fastpm_store_destroy(&out);
 }
 CHECK(fastpm_isw_synchronized_state(&p,&out,&drift,&kick,.21,box,solver.cosmology)==-1);
 CHECK(fastpm_isw_synchronized_state(&p,&p,&drift,&kick,.15,box,solver.cosmology)==-1);
 drift.forcemode=FASTPM_FORCE_COLA;CHECK(fastpm_isw_synchronized_state(&p,&out,&drift,&kick,.15,box,solver.cosmology)==-1);drift.forcemode=FASTPM_FORCE_PM;
 float (*acc)[3]=p.acc;p.acc=NULL;CHECK(fastpm_isw_synchronized_state(&p,&out,&drift,&kick,.15,box,solver.cosmology)==-1);p.acc=acc;
 unchanged(&p,&save,&header);
 for(int i=0;i<p.np;i++)for(int d=0;d<3;d++)p.v[i][d]=0;
 CHECK(fastpm_isw_synchronized_state(&p,&out,&drift,&kick,.15,box,solver.cosmology)==0);
 CHECK(!memcmp(out.x,p.x,p.np*sizeof(*p.x)));CHECK(!memcmp(out.v,p.v,p.np*sizeof(*p.v)));fastpm_store_destroy(&out);
 fastpm_store_destroy(&save);fastpm_store_destroy(&p);fastpm_cosmology_destroy(solver.cosmology);
 return finish();
}
