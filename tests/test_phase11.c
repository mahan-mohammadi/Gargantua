#include <assert.h>
#include <stdio.h>
#include <math.h>
#include "wr_phase11.h"
int main(void){
 double lo,hi,g;wr_vec3 d;assert(wr_observation_band("radio",&lo,&hi)&&lo==220e9&&hi==240e9);assert(!wr_observation_band("bad",&lo,&hi));
 assert(wr_observer_aberration(wr_v3(1,0,0),wr_v3(.6,0,0),&d,&g));assert(fabs(g-2)<1e-12&&fabs(d.x-1)<1e-12);
 assert(wr_observer_aberration(wr_v3(0,1,0),wr_v3(.6,0,0),&d,&g));assert(fabs(d.x+.6)<1e-12&&fabs(d.y-.8)<1e-12&&fabs(g-.8)<1e-12);
 assert(!wr_observer_aberration(wr_v3(1,0,0),wr_v3(1,0,0),&d,&g));
 wr_camera c;assert(wr_camera_pinhole(&c,wr_v3(0,2,30),wr_v3_zero(),wr_v3(0,1,0),.5,160,90));assert(wr_orbit_camera(&c,&c,wr_v3_zero(),wr_v3(0,1,0),40,.3,1));assert(fabs(wr_v3_len(c.pos)-40)<1e-10&&fabs(c.pos.y-40*sin(.3))<1e-10);
 static wr_plasma_grid a={.n=2,.extent=4,.has_velocity=1},b={.n=2,.extent=4,.has_velocity=1},out;for(int i=0;i<8;i++){a.cell[i]=(wr_plasma_cell){.density=2,.temperature=1,.vx=.2};b.cell[i]=(wr_plasma_cell){.density=6,.temperature=3,.vx=.6};}assert(wr_plasma_blend(&out,&a,&b,.25));assert(out.cell[0].density==3&&fabs(out.cell[0].vx-.3)<1e-12);assert(!wr_plasma_blend(&out,&a,&b,2));
 double rgb[9*9*3]={0};rgb[0]=1;rgb[3*(4*9+4)+1]=2;assert(wr_airy_psf(rgb,9,9,2));double sum[3]={0};for(int i=0;i<243;i++)sum[i%3]+=rgb[i];assert(fabs(sum[0]-1)<1e-12&&fabs(sum[1]-2)<1e-12);for(int i=0;i<243;i++)rgb[i]=2;assert(wr_airy_psf(rgb,9,9,2));for(int i=0;i<243;i++)assert(fabs(rgb[i]-2)<1e-12);
 wr_blackhole bh;wr_blackhole_default(&bh);bh.relativistic=1;bh.starfield=0;bh.disk_intensity=0;assert(wr_blackhole_prepare(&bh));double v=wr_observe_ray(&bh,wr_ray_make(wr_v3(0,0,30),wr_v3(0,0,1)),wr_v3_zero(),220e9,240e9,4);assert(v==0);assert(isnan(wr_observe_ray(&bh,wr_ray_make(wr_v3(0,0,30),wr_v3(0,0,1)),wr_v3_zero(),0,1,4)));
 puts("Phase 11 camera, aberration, snapshot, Airy PSF and band checks passed");return 0;
}
