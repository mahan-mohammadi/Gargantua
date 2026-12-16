#define _XOPEN_SOURCE 700
#include "wr_phase11.h"
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define PI 3.14159265358979323846
#define C 299792458.0
int wr_observation_band(const char *name,double *lo,double *hi){
 static const struct {const char *name;double a,b;} bands[]={ {"radio",220e9,240e9},{"infrared",1e14,2e14},{"visible",4e14,7.5e14},{"uv",1e15,3e15},{"xray",2.42e17,2.42e18},{"gamma",2.42e20,2.42e21} };
 if(!name||!lo||!hi)return 0;
 for(size_t i=0;i<sizeof bands/sizeof *bands;i++)if(!strcmp(name,bands[i].name)){*lo=bands[i].a;*hi=bands[i].b;return 1;}
 return 0;
}
int wr_orbit_camera(wr_camera *out,const wr_camera *base,wr_vec3 center,wr_vec3 axis,double radius,double el,double az){
 if(!out||!base||!isfinite(radius)||radius<=0||!isfinite(el)||fabs(el)>=PI/2||!isfinite(az)||!(wr_v3_len2(axis)>0))return 0;
 axis=wr_v3_normalize(axis);wr_vec3 u,v;wr_v3_basis(axis,&u,&v);wr_vec3 p=wr_v3_add(center,wr_v3_scale(wr_v3_add(wr_v3_scale(axis,sin(el)),wr_v3_scale(wr_v3_add(wr_v3_scale(u,cos(az)),wr_v3_scale(v,sin(az))),cos(el))),radius));
 return wr_camera_pinhole(out,p,center,axis,2*atan(base->tan_half_v),base->width,base->height);
}
int wr_observer_aberration(wr_vec3 look,wr_vec3 beta,wr_vec3 *d,double *ratio){
 double b2=wr_v3_len2(beta);if(!d||!ratio||!isfinite(b2)||b2>=1||!(wr_v3_len2(look)>0))return 0;
 look=wr_v3_normalize(look);double gamma=1/sqrt(1-b2),dot=wr_v3_dot(beta,look),e=gamma*(1-dot);
 *d=wr_v3_normalize(wr_v3_madd(look,beta,-gamma+gamma*gamma/(gamma+1)*dot));*ratio=1/e;return 1;
}
int wr_plasma_blend(wr_plasma_grid *out,const wr_plasma_grid *a,const wr_plasma_grid *b,double f){
 if(!out||!a||!b||a->n<2||a->n>WR_PLASMA_N||a->n!=b->n||a->extent!=b->extent||a->has_velocity!=b->has_velocity||!isfinite(f)||f<0||f>1)return 0;
 out->n=a->n;out->extent=a->extent;out->has_velocity=a->has_velocity;
 for(int i=0;i<a->n*a->n*a->n;i++){
 wr_plasma_cell x=a->cell[i],y=b->cell[i];
 #define MIX(k) out->cell[i].k=(1-f)*x.k+f*y.k
 MIX(density);MIX(temperature);MIX(bx);MIX(by);MIX(bz);MIX(vx);MIX(vy);MIX(vz);
 #undef MIX
 }return 1;
}
int wr_airy_psf(double *rgb,int w,int h,double radius){
 if(!rgb||w<1||h<1||!isfinite(radius)||radius<=0||radius>8||(size_t)w>SIZE_MAX/((size_t)h*3*sizeof(double)))return 0;
 int n=(int)ceil(3*radius),side=2*n+1;double *k=malloc((size_t)side*side*sizeof *k),*out=calloc((size_t)w*h*3,sizeof *out);if(!k||!out){free(k);free(out);return 0;}
 for(int y=-n;y<=n;y++)for(int x=-n;x<=n;x++){double z=3.831705970*hypot(x,y)/radius;double a=z>1e-10?2*j1(z)/z:1;k[(y+n)*side+x+n]=a*a;}
 double missing=0;for(int i=0;i<side*side;i++)missing+=k[i];
 /* Gather with rejected out-of-frame weights returned to the source pixel. */
 #pragma omp parallel for schedule(static)
 for(int y=0;y<h;y++)for(int x=0;x<w;x++){double sum=0;for(int j=-n;j<=n;j++)for(int i=-n;i<=n;i++){int xx=x+i,yy=y+j;double a=k[(j+n)*side+i+n];if(xx<0||xx>=w||yy<0||yy>=h)continue;sum+=a;for(int c=0;c<3;c++)out[((size_t)y*w+x)*3+c]+=a*rgb[((size_t)yy*w+xx)*3+c];}for(int c=0;c<3;c++){size_t idx=((size_t)y*w+x)*3+c;out[idx]=(out[idx]+(missing-sum)*rgb[idx])/missing;}}
 memcpy(rgb,out,(size_t)w*h*3*sizeof *rgb);free(k);free(out);return 1;
}
double wr_observe_ray(const wr_blackhole *bh,wr_ray ray,wr_vec3 sky,double lo,double hi,int n){
 if(!bh||!(lo>0)||!(hi>lo)||!isfinite(hi)||n<1||n>128)return NAN;
 double sum=0,weight=0,d=log(hi/lo)/n,nu[128],l[128],v[128];for(int i=0;i<n;i++){nu[i]=lo*exp((i+.5)*d);l[i]=C/nu[i];}if(!wr_blackhole_trace_multi(bh,ray,sky,l,n,v))return NAN;for(int i=0;i<n;i++){sum+=v[i]*(l[i]/550e-9)*(l[i]/550e-9)*nu[i];weight+=nu[i];}return sum/weight;
}
