#include "wr_grscience.h"
#include <stdio.h>
#include <math.h>
#include <string.h>
int wr_plasma_load(wr_plasma_grid *g,const char *path) {
    if(!g||!path)return 0;
    size_t len=strlen(path);if((len>=3&&!strcmp(path+len-3,".h5"))||(len>=5&&!strcmp(path+len-5,".hdf5")))return wr_plasma_load_hdf5(g,path);
    FILE *f=fopen(path,"r");if(!f)return 0;
    char magic[32]; int n; double e;
    int ok=fscanf(f,"%31s%d%lf",magic,&n,&e)==3;
    if(!ok||n<2||n>WR_PLASMA_N||!isfinite(e)||e<=0){fclose(f);return 0;}
    if(strcmp(magic,"WRPLASMA1")){fclose(f);return 0;}
    g->n=0;g->extent=e;g->has_velocity=0;
    for(int i=0;i<n*n*n;i++){
        wr_plasma_cell *c=&g->cell[i]; *c=(wr_plasma_cell){0};
        if(fscanf(f,"%lf%lf%lf%lf%lf",&c->density,&c->temperature,&c->bx,&c->by,&c->bz)!=5 || !isfinite(c->density)||c->density<0||!isfinite(c->temperature)||c->temperature<=0||!isfinite(c->bx)||!isfinite(c->by)||!isfinite(c->bz)){fclose(f);return 0;}
    }
    fclose(f);g->n=n;return 1;
}
/* Geometry shared by all fields and time-adjacent compatible snapshots. */
typedef struct {
    size_t base;
    int offset[8];
    double weight[8];
} plasma_location;
static int locate_cell(const wr_plasma_grid *g,wr_vec3 p,plasma_location *loc){
    if(!g||g->n<2||g->n>WR_PLASMA_N||!(g->extent>0))return 0;
    double a[3]={p.x,p.y,p.z},t[3];int b[3],n=g->n;
    for(int i=0;i<3;i++){
        double q=(a[i]/g->extent+1)*.5*(n-1);
        if(!isfinite(q)||q<0||q>n-1)return 0;
        b[i]=(int)floor(q);if(b[i]==n-1)b[i]--;t[i]=q-b[i];
    }
    loc->base=(size_t)(b[2]*n+b[1])*n+b[0];
    for(int k=0;k<8;k++){
        int x=k&1,y=(k>>1)&1,z=(k>>2)&1;
        loc->offset[k]=(z*n+y)*n+x;
        loc->weight[k]=(x?t[0]:1-t[0])*(y?t[1]:1-t[1])*(z?t[2]:1-t[2]);
    }
    return 1;
}
/* Eight doubles per cell; SIMD lanes represent physical fields, not rays.
 * Runtime dispatch retains a portable scalar path on older processors. */
#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#include <stddef.h>
_Static_assert(sizeof(wr_plasma_cell)==8*sizeof(double) && offsetof(wr_plasma_cell,vz)==7*sizeof(double),"cell layout");
__attribute__((target("avx2")))
static void sample_avx2(const wr_plasma_cell *base,const plasma_location *loc,wr_plasma_cell *out){
    __m256d a=_mm256_setzero_pd(),b=a;
    for(int k=0;k<8;k++){
        __m256d u,v,weight=_mm256_set1_pd(loc->weight[k]);
        const wr_plasma_cell *c=base+loc->offset[k];
        memcpy(&u,c,sizeof u);memcpy(&v,(const unsigned char*)c+sizeof u,sizeof v);
        a=_mm256_add_pd(a,_mm256_mul_pd(weight,u));b=_mm256_add_pd(b,_mm256_mul_pd(weight,v));
    }
    memcpy(out,&a,sizeof a);memcpy((unsigned char*)out+sizeof a,&b,sizeof b);
}
#endif
static void sample_at(const wr_plasma_grid *g,const plasma_location *loc,wr_plasma_cell *out,int simd){
    (void)simd;
    const wr_plasma_cell *base=g->cell+loc->base;
#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
    if(simd && __builtin_cpu_supports("avx2")){sample_avx2(base,loc,out);return;}
#endif
    *out=(wr_plasma_cell){0};
    for(int k=0;k<8;k++){
        double w=loc->weight[k];wr_plasma_cell c=base[loc->offset[k]];
        out->density+=w*c.density;out->temperature+=w*c.temperature;
        out->bx+=w*c.bx;out->by+=w*c.by;out->bz+=w*c.bz;
        out->vx+=w*c.vx;out->vy+=w*c.vy;out->vz+=w*c.vz;
    }
}
static int sample_impl(const wr_plasma_grid *g,wr_vec3 p,wr_plasma_cell *out,int simd){
    plasma_location loc;if(!out||!locate_cell(g,p,&loc))return 0;
    sample_at(g,&loc,out,simd);return 1;
}
int wr_plasma_sample(const wr_plasma_grid *g,wr_vec3 p,wr_plasma_cell *out){return sample_impl(g,p,out,1);}
int wr_plasma_sample_scalar(const wr_plasma_grid *g,wr_vec3 p,wr_plasma_cell *out){return sample_impl(g,p,out,0);}
int wr_plasma_sample_pair(const wr_plasma_grid *a,const wr_plasma_grid *b,wr_vec3 p,wr_plasma_cell *out_a,wr_plasma_cell *out_b){
    plasma_location loc;
    if(!a||!b||!out_a||!out_b||out_a==out_b||a->n!=b->n||a->extent!=b->extent||!locate_cell(a,p,&loc))return 0;
    sample_at(a,&loc,out_a,1);sample_at(b,&loc,out_b,1);return 1;
}
