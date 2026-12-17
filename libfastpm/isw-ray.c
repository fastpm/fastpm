/* Experimental ISW source sampling and ray quadrature. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <fastpm/libfastpm.h>

static int collective_bad(PM *pm,int bad) {
    int any;MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,pm_comm(pm));return any;
}
static int overlap(const void *a,size_t na,const void *b,size_t nb) {
    uintptr_t x=(uintptr_t)a,y=(uintptr_t)b;
    return x<=y ? y-x<na : x-y<nb;
}
static int sample_values(PM *pm,const FastPMFloat *field,ptrdiff_t npoint,
        const double (*position)[3],double *value)
{
    double *local=calloc(npoint,sizeof(*local)),*total=malloc(npoint*sizeof(*total));
    if(collective_bad(pm,!local||!total)){free(local);free(total);return -1;}
    PMRegion *r=pm_i_region(pm);const ptrdiff_t *n=pm_nmesh(pm);const double *box=pm_boxsize(pm);
    for(ptrdiff_t i=0;i<npoint;i++) {
        ptrdiff_t base[3];double fraction[3];
        for(int d=0;d<3;d++) {
            double x=fmod(position[i][d],box[d]);if(x<0)x+=box[d];
            double u=x*n[d]/box[d];if(u>=n[d])u=0;
            base[d]=(ptrdiff_t)floor(u);fraction[d]=u-base[d];
        }
        for(int corner=0;corner<8;corner++) {
            ptrdiff_t index=0;int owned=1;double weight=1;
            for(int d=0;d<3;d++) {
                int bit=(corner>>d)&1;ptrdiff_t j=(base[d]+bit)%n[d]-r->start[d];
                owned &= j>=0 && j<r->size[d];index+=j*r->strides[d];
                weight*=bit?fraction[d]:1-fraction[d];
            }
            if(owned)local[i]+=weight*field[index];
        }
    }
    MPI_Allreduce(local,total,(int)npoint,MPI_DOUBLE,MPI_SUM,pm_comm(pm));
    memcpy(value,total,npoint*sizeof(*value));free(total);free(local);return 0;
}

int fastpm_isw_sample_source(PM *pm,const FastPMFloat *field,
        ptrdiff_t npoint,const double (*position)[3],double *value)
{
    long long count=npoint,lo,hi;
    MPI_Allreduce(&count,&lo,1,MPI_LONG_LONG,MPI_MIN,pm_comm(pm));
    MPI_Allreduce(&count,&hi,1,MPI_LONG_LONG,MPI_MAX,pm_comm(pm));
    if(lo!=hi || lo<0 || hi>1048576)return -1;
    if(npoint==0)return 0;
    int bad=!field || !position || !value;
    if(!bad)bad=overlap(field,pm_allocsize(pm)*sizeof(*field),value,npoint*sizeof(*value)) ||
        overlap(position,npoint*sizeof(*position),value,npoint*sizeof(*value));
    if(!bad) {
        for(ptrdiff_t i=0;i<npoint;i++)for(int d=0;d<3;d++)bad|=!isfinite(position[i][d]);
        PMXIter x;for(pm_xiter_init(pm,&x);!pm_xiter_stop(&x);pm_xiter_next(&x))bad|=!isfinite(field[x.ind]);
    }
    if(collective_bad(pm,bad))return -1;
    return sample_values(pm,field,npoint,position,value);
}

int fastpm_isw_ray_segment(PM *pm,const FastPMFloat *source_lo,
        const FastPMFloat *source_hi,double a_lo,double a_hi,
        ptrdiff_t nray,const double observer[3],const double (*direction)[3],
        int nnode,const double *log_a,const double *chi,double *result)
{
    long long count[2]={nray,nnode},lo[2],hi[2];
    MPI_Allreduce(count,lo,2,MPI_LONG_LONG,MPI_MIN,pm_comm(pm));
    MPI_Allreduce(count,hi,2,MPI_LONG_LONG,MPI_MAX,pm_comm(pm));
    if(lo[0]!=hi[0]||lo[1]!=hi[1]||nray<0||nray>1048576||nnode<2||nnode>4097)return -1;
    if(nray==0)return 0;
    int bad=!source_lo||!source_hi||!observer||!direction||!log_a||!chi||!result||
        !isfinite(a_lo)||!isfinite(a_hi)||a_lo<=0||a_hi<=a_lo;
    double t0=bad?0:log(a_lo),t1=bad?0:log(a_hi);
    bad|=!isfinite(t0)||!isfinite(t1)||t1<=t0;
    if(!bad) {
        size_t outbytes=nray*sizeof(*result),meshbytes=pm_allocsize(pm)*sizeof(*source_lo);
        bad|=overlap(result,outbytes,source_lo,meshbytes)||overlap(result,outbytes,source_hi,meshbytes)||
            overlap(result,outbytes,observer,3*sizeof(*observer))||overlap(result,outbytes,direction,nray*sizeof(*direction))||
            overlap(result,outbytes,log_a,nnode*sizeof(*log_a))||overlap(result,outbytes,chi,nnode*sizeof(*chi));
        for(int d=0;d<3;d++)bad|=!isfinite(observer[d]);
        for(ptrdiff_t i=0;i<nray;i++) {
            double norm=0;for(int d=0;d<3;d++){bad|=!isfinite(direction[i][d]);norm+=direction[i][d]*direction[i][d];}
            bad|=!isfinite(norm)||fabs(norm-1)>1e-10;
        }
        for(int j=0;j<nnode;j++)bad|=!isfinite(log_a[j])||log_a[j]<t0||log_a[j]>t1||
            !isfinite(chi[j])||chi[j]<0||(j>0&&(log_a[j]<=log_a[j-1]||chi[j]>chi[j-1]));
        PMXIter x;for(pm_xiter_init(pm,&x);!pm_xiter_stop(&x);pm_xiter_next(&x))bad|=!isfinite(source_lo[x.ind])||!isfinite(source_hi[x.ind]);
    }
    if(collective_bad(pm,bad))return -1;
    double (*pos)[3]=malloc(nray*sizeof(*pos));
    double *v0=malloc(nray*sizeof(*v0)),*v1=malloc(nray*sizeof(*v1)),*prev=malloc(nray*sizeof(*prev)),*sum=calloc(nray,sizeof(*sum));
    int rc=-1;
    if(collective_bad(pm,!pos||!v0||!v1||!prev||!sum))goto done;
    for(int j=0;j<nnode;j++) {
        bad=0;for(ptrdiff_t i=0;i<nray;i++)for(int d=0;d<3;d++) {
            pos[i][d]=observer[d]+chi[j]*direction[i][d];bad|=!isfinite(pos[i][d]);
        }
        if(collective_bad(pm,bad))goto done;
        if(sample_values(pm,source_lo,nray,(const double (*)[3])pos,v0)||
           sample_values(pm,source_hi,nray,(const double (*)[3])pos,v1))goto done;
        double f=(log_a[j]-t0)/(t1-t0);
        for(ptrdiff_t i=0;i<nray;i++) {
            double v=(1-f)*v0[i]+f*v1[i];
            if(j>0)sum[i]+=.5*(log_a[j]-log_a[j-1])*(prev[i]+v);
            prev[i]=v;
        }
    }
    bad=0;for(ptrdiff_t i=0;i<nray;i++)bad|=!isfinite(sum[i]);
    if(collective_bad(pm,bad))goto done;
    memcpy(result,sum,nray*sizeof(*result));rc=0;
 done:
    free(sum);free(prev);free(v1);free(v0);free(pos);return rc;
}
