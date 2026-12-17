#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <gsl/gsl_math.h>
#include <float.h>
#include <mpi.h>
#include <fastpm/libfastpm.h>
#include <fastpm/logging.h>
static int failed;
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL %d: %s\n",__LINE__,#x);failed++;}}while(0)
int main(int argc,char **argv) {
 MPI_Init(&argc,&argv);libfastpm_init();fastpm_set_msg_handler(fastpm_default_msg_handler,MPI_COMM_WORLD,NULL);
 libfastpm_set_memory_bound(256UL*1024*1024);int rank,nrank;MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&nrank);
 if(argc!=2)MPI_Abort(MPI_COMM_WORLD,2);int n=atoi(argv[1]);if(n<16||n>128)MPI_Abort(MPI_COMM_WORLD,2);
 PM *pm=fastpm_create_pm(n,0,1,400,MPI_COMM_WORLD);FastPMFloat *field=pm_alloc(pm),*save=pm_alloc(pm);
 double pos[257][3],value[257],sentinel[257];
 if(rank==0)puts("SAMPLE_HEADER,case,point,x,y,z,value");
 for(int c=0;c<5;c++) {
  PMXIter x;for(pm_xiter_init(pm,&x);!pm_xiter_stop(&x);pm_xiter_next(&x)) {
   double u=x.iabs[0]/(double)n,v=x.iabs[1]/(double)n,w=x.iabs[2]/(double)n;
   field[x.ind]=c==0?2:c==1?u+.5*v+.25*w:cos(2*M_PI*(u+(c>=3?v+w:0))+.37);
  }
  pm_assign(pm,field,save);
  for(int i=0;i<257;i++)for(int d=0;d<3;d++) {
   double u=((i*(int[]){37,71,113}[d])%257+.37)/257;
   if(c==1)u=.1+.8*u;
   pos[i][d]=400*(u+(c==1?0:d-1));
   if(c==4)pos[i][d]=400.*((i*(d+1))%n)/n;
  }
  CHECK(fastpm_isw_sample_source(pm,field,257,(const double (*)[3])pos,value)==0);
  CHECK(!memcmp(field,save,pm_allocsize(pm)*sizeof(*field)));
  if(rank==0)for(int i=0;i<257;i++)printf("SAMPLE,%d,%d,%.17g,%.17g,%.17g,%.17g\n",c,i,pos[i][0],pos[i][1],pos[i][2],value[i]);
 }
 for(int i=0;i<257;i++)value[i]=sentinel[i]=12345;
 double old=pos[0][0];if(rank==0)pos[0][0]=NAN;
 CHECK(fastpm_isw_sample_source(pm,field,257,(const double (*)[3])pos,value)==-1);CHECK(!memcmp(value,sentinel,sizeof(value)));pos[0][0]=old;
 CHECK(fastpm_isw_sample_source(pm,field,257,(const double (*)[3])pos,(double*)field)==-1);
 CHECK(fastpm_isw_sample_source(pm,field,257,(const double (*)[3])pos,(double*)pos)==-1);
 CHECK(fastpm_isw_sample_source(pm,NULL,0,NULL,NULL)==0);
 CHECK(fastpm_isw_sample_source(pm,field,-1,(const double (*)[3])pos,value)==-1);
 if(nrank>1)CHECK(fastpm_isw_sample_source(pm,field,rank==0?256:257,(const double (*)[3])pos,value)==-1);
 PMXIter x;pm_xiter_init(pm,&x);FastPMFloat oldf=field[x.ind];if(rank==0)field[x.ind]=NAN;
 CHECK(fastpm_isw_sample_source(pm,field,257,(const double (*)[3])pos,value)==-1);field[x.ind]=oldf;CHECK(!memcmp(value,sentinel,sizeof(value)));
 pm_free(pm,save);pm_free(pm,field);fastpm_free_pm(pm);int total;MPI_Allreduce(&failed,&total,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
 if(rank==0)fprintf(stderr,"SAMPLER failures=%d\n",total);libfastpm_cleanup();MPI_Finalize();return total?1:0;
}
