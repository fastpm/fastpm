/* Optional external-fixture diagnostic, not an IC/restart format.
 * Input LE: ISWREF1\0, uint64 N, double a,L, N rows of x[3],v_kms[3].
 * Output LE: ISWFLD1\0, uint64 mesh, double a,L, six canonical XYZ
 * float64 fields: delta, px, py, pz, full source, semilinear source. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <sys/resource.h>
#include <mpi.h>
#include <fastpm/libfastpm.h>
#include <fastpm/logging.h>
static void require(int ok,const char *message) {
 int bad=!ok,any;MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
 if(any){fprintf(stderr,"ISW REFERENCE FAILURE: %s\n",message);MPI_Abort(MPI_COMM_WORLD,2);}
}
static void dump(PM *pm,FastPMFloat *field,FILE *file,int n,int rank) {
 size_t count=(size_t)n*n*n;double *local=calloc(count,sizeof(double)),*global=calloc(count,sizeof(double));
 require(local&&global,"gather allocation");PMXIter x;
 for(pm_xiter_init(pm,&x);!pm_xiter_stop(&x);pm_xiter_next(&x))local[(x.iabs[0]*n+x.iabs[1])*n+x.iabs[2]]=field[x.ind];
 MPI_Reduce(local,global,(int)count,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
 int ok=1;if(rank==0)ok=fwrite(global,sizeof(double),count,file)==count;require(ok,"write field");free(global);free(local);
}
int main(int argc,char **argv) {
 MPI_Init(&argc,&argv);libfastpm_init();fastpm_set_msg_handler(fastpm_default_msg_handler,MPI_COMM_WORLD,NULL);
 libfastpm_set_memory_bound(384UL*1024*1024);int rank;MPI_Comm_rank(MPI_COMM_WORLD,&rank);
 require(argc==4,"usage: testiswreference input.bin output.bin mesh");
 uint16_t endian=1;require(*(unsigned char*)&endian==1 && sizeof(double)==8,"little-endian float64 host required");
 char *end;long parsed=strtol(argv[3],&end,10);require(*end==0&&(parsed==32||parsed==64||parsed==128),"bounded mesh");int n=(int)parsed;
 FILE *in=fopen(argv[1],"rb");require(in!=NULL,"open input");char magic[8];uint64_t count;double a,box;
 int ok=fread(magic,1,8,in)==8 && fread(&count,8,1,in)==1 && fread(&a,8,1,in)==1 && fread(&box,8,1,in)==1;
 require(ok&&!memcmp(magic,"ISWREF1",8)&&count>0&&count<=128UL*128*128&&isfinite(a)&&a>=.4&&a<=1&&box==400,"input header");
 double (*data)[6]=malloc(count*sizeof(*data));require(data!=NULL,"input allocation");
 ok=fread(data,sizeof(*data),count,in)==count && fgetc(in)==EOF;ok&=fclose(in)==0;require(ok,"input length");
 int finite=1;for(uint64_t i=0;i<count;i++)for(int d=0;d<3;d++)finite&=isfinite(data[i][d])&&data[i][d]>=0&&data[i][d]<box&&isfinite(data[i][d+3])&&fabs(data[i][d+3])<1e6;
 require(finite,"finite wrapped physical state");
 PM *pm=fastpm_create_pm(n,0,1,box,MPI_COMM_WORLD);FastPMStore state;
 fastpm_store_init(&state,"independent physical state",count,COLUMN_POS|COLUMN_VEL|COLUMN_ID,FASTPM_MEMORY_FLOATING);
 state.np=0;state.meta.M0=1;state.meta.a_x=state.meta.a_v=a;
 for(uint64_t i=0;i<count;i++)if(pm_pos_to_rank(pm,data[i])==rank){ptrdiff_t j=state.np++;state.id[j]=i;for(int d=0;d<3;d++){state.x[j][d]=data[i][d];state.v[j][d]=data[i][d+3];}}
 long long local=state.np,total;MPI_Allreduce(&local,&total,1,MPI_LONG_LONG,MPI_SUM,MPI_COMM_WORLD);require((uint64_t)total==count,"particle ownership/count");free(data);
 FastPMCosmology c={.h=.7,.Omega_m=.3,.w0=-1,.growth_mode=FASTPM_GROWTH_MODE_LCDM};fastpm_cosmology_init(&c);
 FastPMFloat *rho=pm_alloc(pm),*momentum[3],*source=pm_alloc(pm);for(int d=0;d<3;d++)momentum[d]=pm_alloc(pm);
 require(fastpm_isw_paint_momentum(pm,&state,rho,momentum)==0,"paint independent state");
 FILE *out=NULL;if(rank==0)out=fopen(argv[2],"wbx");require(rank!=0||out!=NULL,"exclusive output");
 uint64_t mesh=n;ok=1;if(rank==0)ok=fwrite("ISWFLD1",1,8,out)==8&&fwrite(&mesh,8,1,out)==1&&fwrite(&a,8,1,out)==1&&fwrite(&box,8,1,out)==1;require(ok,"output header");
 PMXIter x;for(pm_xiter_init(pm,&x);!pm_xiter_stop(&x);pm_xiter_next(&x))rho[x.ind]-=1;
 dump(pm,rho,out,n,rank);for(int d=0;d<3;d++)dump(pm,momentum[d],out,n,rank);
 pm_r2c(pm,rho,source);pm_assign(pm,source,rho);
 for(int d=0;d<3;d++){pm_r2c(pm,momentum[d],source);pm_assign(pm,source,momentum[d]);}
 require(fastpm_isw_momentum_source(pm,rho,(const FastPMFloat * const *)momentum,source,a,&c)==0,"full momentum source");pm_c2r(pm,source);dump(pm,source,out,n,rank);
 fastpm_isw_linear_source(pm,rho,source,a,&c);pm_c2r(pm,source);dump(pm,source,out,n,rank);
 ok=1;if(rank==0)ok=fclose(out)==0;require(ok,"close output");
 for(int d=2;d>=0;d--)pm_free(pm,momentum[d]);pm_free(pm,source);pm_free(pm,rho);
 fastpm_store_destroy(&state);fastpm_free_pm(pm);fastpm_cosmology_destroy(&c);
 struct rusage usage;getrusage(RUSAGE_SELF,&usage);double rss=usage.ru_maxrss;
#ifndef __APPLE__
 rss*=1024;
#endif
 double aggregate;MPI_Reduce(&rss,&aggregate,1,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);if(rank==0)fprintf(stderr,"sum_rank_peak_rss_bytes=%.0f\n",aggregate);
 libfastpm_cleanup();MPI_Finalize();return 0;
}
