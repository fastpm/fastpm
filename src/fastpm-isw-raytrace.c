#if defined(__linux__) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif
/* Bounded offline reference workflow for the validated ISW ray API.
 * See docs/isw-offline.md for the input contract and scientific limitations. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <string.h>
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <float.h>
#include <limits.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/stat.h>
#include <sys/resource.h>
#include <mpi.h>
#include <fastpm/libfastpm.h>
#include <fastpm/logging.h>

#define MAX_SOURCES 256
#define MAX_RAYS 131072
#define NAME_SIZE 256

typedef struct {
    int nmesh, nrays, nsources;
    double box, omega_m, h, observer[3], a[MAX_SOURCES];
    char model[32], rays[NAME_SIZE], source[MAX_SOURCES][NAME_SIZE];
    uint64_t ray_hash, source_hash[MAX_SOURCES];
} Manifest;

static void require_all(int ok, const char *message)
{
    int bad=!ok, any, rank;
    MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    if (any) {
        MPI_Comm_rank(MPI_COMM_WORLD,&rank);
        if (rank==0) fprintf(stderr,"ISW input/run error: %s\n",message);
        MPI_Abort(MPI_COMM_WORLD,2);
    }
}

static int word(FILE *f, const char *expected)
{
    char value[64];
    return fscanf(f,"%63s",value)==1 && strcmp(value,expected)==0;
}

static int integer(FILE *f, int *value)
{
    char token[64], *end;
    if (fscanf(f,"%63s",token)!=1) return 0;
    errno=0; long result=strtol(token,&end,10);
    if (errno || !*token || *end || result<INT_MIN || result>INT_MAX) return 0;
    *value=(int)result; return 1;
}

static int read_hash(FILE *f, uint64_t *value)
{
    char token[64], *end;
    if (fscanf(f,"%63s",token)!=1 || strlen(token)!=16) return 0;
    for (int i=0;i<16;i++) if (!isxdigit((unsigned char)token[i])) return 0;
    errno=0; unsigned long long result=strtoull(token,&end,16);
    if (errno || *end) return 0;
    *value=(uint64_t)result; return 1;
}

static int basename_ok(const char *name)
{
    if (!name[0] || !strcmp(name,".") || !strcmp(name,"..")) return 0;
    for (const unsigned char *p=(const unsigned char *)name; *p; p++)
        if (!(isalnum(*p) || *p=='_' || *p=='-' || *p=='.')) return 0;
    return 1;
}

static int read_manifest(const char *path, Manifest *m)
{
    FILE *f=fopen(path,"r");
    if (!f) return 0;
    int version=0, ok=word(f,"FASTPM_ISW_SOURCE") && integer(f,&version) && version==1;
    ok=ok && word(f,"units") && word(f,"S_DLOGA_PHI_C2") && word(f,"Mpc_h");
    ok=ok && word(f,"encoding") && word(f,"float64_le");
    ok=ok && word(f,"grid") && integer(f,&m->nmesh) && fscanf(f,"%lf",&m->box)==1;
    ok=ok && (m->nmesh==16 || m->nmesh==32 || m->nmesh==64 || m->nmesh==128)
        && isfinite(m->box) && m->box>0;
    ok=ok && word(f,"cosmology") && word(f,"flat_lcdm")
        && fscanf(f,"%lf %lf",&m->omega_m,&m->h)==2;
    /* Initial control range; extending cosmology needs its own validation. */
    ok=ok && m->omega_m==0.3 && m->h==0.7;
    ok=ok && word(f,"observer") && fscanf(f,"%lf %lf %lf",&m->observer[0],&m->observer[1],&m->observer[2])==3;
    for (int j=0;j<3;j++) ok=ok && isfinite(m->observer[j]);
    ok=ok && word(f,"source_model") && fscanf(f,"%31s",m->model)==1
        && (!strcmp(m->model,"linear") || !strcmp(m->model,"semilinear") || !strcmp(m->model,"full_momentum"));
    ok=ok && word(f,"rays") && integer(f,&m->nrays) && fscanf(f,"%255s",m->rays)==1 && read_hash(f,&m->ray_hash);
    ok=ok && m->nrays>0 && m->nrays<=MAX_RAYS && basename_ok(m->rays);
    ok=ok && word(f,"sources") && integer(f,&m->nsources)
        && m->nsources>=2 && m->nsources<=MAX_SOURCES;
    for (int i=0;ok && i<m->nsources;i++) {
        ok=fscanf(f,"%lf %255s",&m->a[i],m->source[i])==2 && read_hash(f,&m->source_hash[i]);
        ok=ok && isfinite(m->a[i]) && m->a[i]>=.5 && m->a[i]<=1
            && (i==0 || m->a[i]>m->a[i-1]) && basename_ok(m->source[i]);
    }
    int ch;
    do { ch=fgetc(f); } while (ch!=EOF && isspace((unsigned char)ch));
    ok=ok && ch==EOF && !ferror(f);
    fclose(f); return ok;
}

static uint64_t checksum(const void *data, size_t size)
{
    const unsigned char *p=data;
    uint64_t hash=UINT64_C(14695981039346656037);
    for (size_t i=0;i<size;i++) { hash^=p[i]; hash*=UINT64_C(1099511628211); }
    return hash;
}

static int read_array(const char *base, const char *name, double *data,
        size_t count, uint64_t expected, int as_float)
{
    char path[PATH_MAX];
    int n=snprintf(path,sizeof(path),"%s/%s",base,name);
    if (n<0 || (size_t)n>=sizeof(path)) return 0;
    FILE *f=fopen(path,"rb");
    if (!f) return 0;
    int ok=fread(data,sizeof(double),count,f)==count;
    ok=ok && fgetc(f)==EOF && !ferror(f);
    fclose(f);
    if (!ok || checksum(data,count*sizeof(double))!=expected) return 0;
    for (size_t i=0;i<count;i++)
        if (!isfinite(data[i]) || (as_float && fabs(data[i])>FLT_MAX)) return 0;
    return 1;
}

static void import_grid(PM *pm, const Manifest *m, const char *base,
        int sample, double *canonical, FastPMFloat *field, int rank)
{
    size_t count=(size_t)m->nmesh*m->nmesh*m->nmesh;
    int ok=rank!=0 || read_array(base,m->source[sample],canonical,count,m->source_hash[sample],1);
    require_all(ok,"source file missing, wrong size/checksum, nonfinite or out of range");
    MPI_Bcast(canonical,(int)count,MPI_DOUBLE,0,MPI_COMM_WORLD);
    PMXIter x;
    for (pm_xiter_init(pm,&x);!pm_xiter_stop(&x);pm_xiter_next(&x))
        field[x.ind]=canonical[((size_t)x.iabs[0]*m->nmesh+x.iabs[1])*m->nmesh+x.iabs[2]];
}

static void json_string(FILE *f, const char *s)
{
    fputc('"',f);
    for (const unsigned char *p=(const unsigned char *)s;*p;p++) {
        if (*p=='"' || *p=='\\') { fputc('\\',f); fputc(*p,f); }
        else if (*p<32) fprintf(f,"\\u%04x",*p);
        else fputc(*p,f);
    }
    fputc('"',f);
}

static int write_map(const char *path, const char *manifest, const Manifest *m,
        const double (*direction)[3], const double *map, int radial, int ranks)
{
    char temporary[PATH_MAX];
    int n=snprintf(temporary,sizeof(temporary),"%s.tmp.%ld",path,(long)getpid());
    if (n<0 || (size_t)n>=sizeof(temporary)) return 0;
    int fd=open(temporary,O_WRONLY|O_CREAT|O_EXCL,0666);
    if (fd<0) return 0;
    FILE *f=fdopen(fd,"w");
    if (!f) { close(fd); unlink(temporary); return 0; }
    fprintf(f,"# FASTPM_ISW_MAP 1\n# metadata={\"status\":\"complete\",\"quantity\":\"DeltaT_over_T\",\"source_units\":\"S_DLOGA_PHI_C2\",\"distance_units\":\"Mpc_h\",\"source_model\":\"%s\",",m->model);
    fprintf(f,"\"input_encoding\":\"float64_le\",\"mesh_precision_bits\":%zu,\"Tcmb_applied\":false,\"optical_depth_weighting\":false,",8*sizeof(FastPMFloat));
    fprintf(f,"\"mesh\":%d,\"box\":%.17g,\"omega_m\":%.17g,\"h\":%.17g,\"radiation\":false,\"observer\":[%.17g,%.17g,%.17g],",m->nmesh,m->box,m->omega_m,m->h,m->observer[0],m->observer[1],m->observer[2]);
    fprintf(f,"\"window\":[%.17g,%.17g],\"spatial\":\"trilinear\",\"time\":\"linear_log_a\",\"quadrature\":\"trapezoidal_dlog_a\",\"periodic\":true,\"radial_intervals_per_segment\":%d,\"mpi_ranks\":%d,\"nrays\":%d,",m->a[0],m->a[m->nsources-1],radial,ranks,m->nrays);
    fprintf(f,"\"source_validation\":\"caller-supplied; model and convergence require independent validation\",\"manifest\":");json_string(f,manifest);
    fprintf(f,",\"ray_file\":\"%s\",\"ray_fnv1a64\":\"%016" PRIx64 "\",\"sources\":[",m->rays,m->ray_hash);
    for (int i=0;i<m->nsources;i++) fprintf(f,"%s{\"a\":%.17g,\"file\":\"%s\",\"fnv1a64\":\"%016" PRIx64 "\"}",i?",":"",m->a[i],m->source[i],m->source_hash[i]);
    fprintf(f,"]}\n# nx,ny,nz,DeltaT_over_T\n");
    for (int i=0;i<m->nrays;i++) fprintf(f,"%.17g,%.17g,%.17g,%.17g\n",direction[i][0],direction[i][1],direction[i][2],map[i]);
    fprintf(f,"# end rows=%d\n",m->nrays);
    int ok=!ferror(f);
    if (fflush(f)!=0) ok=0;
    if (fsync(fd)!=0) ok=0;
    if (fclose(f)!=0) ok=0;
    /* link is atomic and fails if the destination appeared during the run. */
    if (ok && link(temporary,path)!=0) ok=0;
    unlink(temporary);
    return ok;
}

int main(int argc, char **argv)
{
    MPI_Init(&argc,&argv);
    int rank,ranks; MPI_Comm_rank(MPI_COMM_WORLD,&rank); MPI_Comm_size(MPI_COMM_WORLD,&ranks);
    require_all(argc==3 || argc==4,"usage: fastpm-isw-raytrace manifest.txt output.csv [radial_intervals]");
    int radial=4;
    if (argc==4) { char *end; long x=strtol(argv[3],&end,10); require_all(*argv[3] && !*end && x>=1 && x<=16,"radial_intervals must be an integer in 1..16"); radial=(int)x; }
    uint16_t endian=1;
    require_all(*(unsigned char *)&endian==1 && sizeof(double)==8 && DBL_MANT_DIG==53 && DBL_MAX_EXP==1024,"IEEE float64 little-endian host required");
    Manifest m={0};
    require_all(rank!=0 || read_manifest(argv[1],&m),"invalid manifest format, units, cosmology, dimensions or source times");
    MPI_Bcast(&m,sizeof(m),MPI_BYTE,0,MPI_COMM_WORLD);
    struct stat st;
    require_all(rank!=0 || (lstat(argv[2],&st)!=0 && errno==ENOENT),"output already exists or cannot be inspected");
    char base[PATH_MAX];
    require_all(strlen(argv[1])<sizeof(base),"manifest path too long");
    strcpy(base,argv[1]); char *slash=strrchr(base,'/');
    if (slash) { if (slash==base) slash[1]='\0'; else *slash='\0'; } else strcpy(base,".");
    double start=MPI_Wtime();
    double (*direction)[3]=malloc((size_t)m.nrays*sizeof(*direction));
    double *map=calloc((size_t)m.nrays,sizeof(*map)), *part=malloc((size_t)m.nrays*sizeof(*part));
    size_t count=(size_t)m.nmesh*m.nmesh*m.nmesh;
    double *canonical=malloc(count*sizeof(*canonical));
    require_all(direction && map && part && canonical,"allocation failed");
    require_all(rank!=0 || read_array(base,m.rays,(double *)direction,(size_t)m.nrays*3,m.ray_hash,0),"invalid ray file size, checksum or values");
    MPI_Bcast(direction,m.nrays*3,MPI_DOUBLE,0,MPI_COMM_WORLD);
    int valid=1;
    for (int i=0;i<m.nrays;i++) {
        double norm=0;for (int j=0;j<3;j++) norm+=direction[i][j]*direction[i][j];
        if (!isfinite(norm) || fabs(norm-1)>1e-10) valid=0;
    }
    require_all(valid,"ray directions must be unit vectors");
    libfastpm_init();fastpm_set_msg_handler(fastpm_default_msg_handler,MPI_COMM_WORLD,NULL);
    libfastpm_set_memory_bound(384UL*1024*1024);
    FastPMCosmology c={.h=m.h,.Omega_m=m.omega_m,.w0=-1,.growth_mode=FASTPM_GROWTH_MODE_LCDM};fastpm_cosmology_init(&c);
    PM *pm=fastpm_create_pm(m.nmesh,0,1,m.box,MPI_COMM_WORLD);
    FastPMFloat *allocation0=pm_alloc(pm),*allocation1=pm_alloc(pm),*previous=allocation0,*current=allocation1;
    import_grid(pm,&m,base,0,canonical,previous,rank);
    for (int i=1;i<m.nsources;i++) {
        import_grid(pm,&m,base,i,canonical,current,rank);
        double times[17],chi[17],lo=log(m.a[i-1]),hi=log(m.a[i]);
        for (int j=0;j<=radial;j++) { times[j]=lo+(hi-lo)*j/radial;chi[j]=HubbleDistance*ComovingDistance(exp(times[j]),&c); }
        times[0]=lo;times[radial]=hi;
        require_all(fastpm_isw_ray_segment(pm,previous,current,m.a[i-1],m.a[i],m.nrays,m.observer,(const double (*)[3])direction,radial+1,times,chi,part)==0,"ray integration rejected input");
        for (int j=0;j<m.nrays;j++) { map[j]+=part[j]; if (!isfinite(map[j])) valid=0; }
        require_all(valid,"nonfinite accumulated map");
        FastPMFloat *swap=previous;previous=current;current=swap;
    }
    require_all(rank!=0 || write_map(argv[2],argv[1],&m,(const double (*)[3])direction,map,radial,ranks),"atomic output publication failed; existing output is never replaced");
    pm_free(pm,allocation1);pm_free(pm,allocation0);fastpm_free_pm(pm);fastpm_cosmology_destroy(&c);libfastpm_cleanup();
    free(canonical);free(part);free(map);free(direction);
    struct rusage usage;getrusage(RUSAGE_SELF,&usage);double rss=usage.ru_maxrss;
#ifndef __APPLE__
    rss*=1024;
#endif
    double total;MPI_Reduce(&rss,&total,1,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
    if (rank==0) fprintf(stderr,"ISW_MAP rows=%d seconds=%.6f sum_rank_peak_rss_bytes=%.0f\n",m.nrays,MPI_Wtime()-start,total);
    MPI_Finalize();return 0;
}
