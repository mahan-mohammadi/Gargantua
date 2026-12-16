/* CPU execution of exact OpenCL kernel source; not an OpenCL device test. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "wr_render.h"
#include "../src/kerr_gpu_params.h"
extern void wr_kernel_host_pixel(const double *,int,int,int,size_t,double *);
extern void wr_kernel_host_range(const double *,int,int,int,size_t,int,double *);
int main(void){
    wr_scene s; wr_render r; char err[256];
    if(!wr_render_load("scenes/gargantua_atmosphere.scene",&s,&r,err,sizeof err)){fprintf(stderr,"%s\n",err);return 1;}
    s.camera.width=48;s.camera.height=27;s.camera.tan_half_h=s.camera.tan_half_v*48./27.;r.spp=2;r.bh.rk45=1;
    int w=s.camera.width,h=s.camera.height;size_t count=(size_t)w*h;
    double *ref=calloc(count*3,sizeof *ref);if(!ref)return 1;
    if(!wr_render_image(&s,&r,ref,err,sizeof err)){fprintf(stderr,"%s\n",err);return 1;}
    double p[WR_KERR_PARAM_COUNT];pack_kerr(p,&r.bh,&s.camera,r.sky);
    double peak=0,maxerr=0,sum=0,base=0;int invalid=0;
    for(size_t i=0;i<count;i++){double got[3];wr_kernel_host_pixel(p,w,h,r.spp,i,got);for(int j=0;j<3;j++){double a=ref[3*i+j],b=got[j];if(!isfinite(b))invalid++;peak=fmax(peak,fabs(a));maxerr=fmax(maxerr,fabs(a-b));sum+=(a-b)*(a-b);base+=a*a;}}
    printf("Kernel host comparison: %zu pixels, %d spp, max absolute %.9g, peak-normalized max %.9g, relative L2 %.9g, invalid %d\n",count,r.spp,maxerr,maxerr/peak,sqrt(sum/base),invalid);
    double passerr=0,passpeak=0;for(size_t i=0;i<count;i+=13){double full[3],a[3],b[3],c[3];wr_kernel_host_range(p,w,h,7,i,0,full);wr_kernel_host_range(p,w,h,2,i,0,a);wr_kernel_host_range(p,w,h,3,i,2,b);wr_kernel_host_range(p,w,h,2,i,5,c);for(int j=0;j<3;j++){double avg=a[j]+(b[j]-a[j])*3./5.;avg+=(c[j]-avg)*2./7.;passerr=fmax(passerr,fabs(avg-full[j]));passpeak=fmax(passpeak,fabs(full[j]));}}
    printf("Progressive 2+3+2 vs 7 spp: max normalized error %.9g\n",passerr/passpeak);
    free(ref);wr_render_free(&r);wr_scene_free(&s);return !(passpeak>0)||passerr/passpeak>1e-12||invalid||!(peak>0)||maxerr/peak>1e-6;
}
