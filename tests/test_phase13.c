#include "wr_grwave.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>
int main(void){
 wr_cplx z;wr_grwave_path p[]={{0,1,0,0},{.5,1,0,0}};
 assert(wr_grwave_sum(p,2,1,&z)&&wr_cabs2(z)<1e-25);
 p[1].delay=1;assert(wr_grwave_sum(p,2,1,&z)&&fabs(wr_cabs2(z)-4)<1e-12);
 p[1].delay=0;p[1].maslov=1;assert(wr_grwave_sum(p,2,1,&z)&&fabs(wr_cabs2(z)-2)<1e-12);
 p[1].magnification=0;p[0].tau=2;assert(wr_grwave_sum(p,2,1,&z)&&fabs(wr_cabs2(z)-exp(-2))<1e-12);
 assert(wr_grwave_point_exact(0,0,&z)&&z.re==1&&z.im==0);
 for(int i=1;i<=20;i++){double w=i*.5,pi=acos(-1);assert(wr_grwave_point_exact(w,0,&z));assert(fabs(wr_cabs2(z)-pi*w/(-expm1(-pi*w)))<1e-9);}
 assert(!wr_grwave_point_exact(11,0,&z));assert(!wr_grwave_point_geo(10,0,&z));
 wr_blackhole b;wr_blackhole_default(&b);b.relativistic=1;b.spin=.9;b.disk_inner=-1;b.max_dist=180;assert(wr_blackhole_prepare(&b));
 wr_ray r=wr_ray_make(wr_v3(0,0,35),wr_v3(.35,0,-1));wr_grwave_hit a,c;
 assert(wr_grwave_plane(&b,r,wr_v3(0,0,-35),wr_v3(0,0,1),&a));assert(fabs(a.position.z+35)<1e-9);assert(a.null_error<1e-6);
 b.step_scale*=.5;assert(wr_grwave_plane(&b,r,wr_v3(0,0,-35),wr_v3(0,0,1),&c));
 printf("Kerr plane crossing: delay %.12g, null residual %.3g, step refinement delay delta %.3g\n",a.delay,a.null_error,fabs(a.delay-c.delay));
 assert(fabs(a.delay-c.delay)<1e-4);assert(wr_v3_dist(a.position,c.position)<1e-4);
 assert(!wr_grwave_plane(&b,wr_ray_make(wr_v3(0,0,35),wr_v3(0,0,-1)),wr_v3(0,0,-35),wr_v3(0,0,1),&c));
 b.spin=0;assert(wr_blackhole_prepare(&b));
 assert(wr_grwave_plane(&b,wr_ray_make(wr_v3(0,0,35),wr_v3(0,0,1)),wr_v3(0,0,45),wr_v3(0,0,1),&c));
 double radial=10+4*log(43./33.);assert(fabs(c.delay-radial)<1e-6);
 assert(wr_grwave_plane(&b,wr_ray_make(wr_v3(0,0,35),wr_v3(0,0,-1)),wr_v3(0,0,25),wr_v3(0,0,1),&c));assert(fabs(c.delay-10)<1e-6);
 wr_grwave_image primary,secondary;
 wr_vec3 o=wr_v3(0,0,35),f=wr_v3(0,0,-1),u=wr_v3(1,0,0),target=wr_v3(3,0,-35);
 assert(wr_grwave_shoot(&b,o,f,u,target,.31,0,&primary));
 assert(wr_grwave_shoot(&b,o,f,u,target,-.275,0,&secondary));
 assert(wr_v3_dist(primary.hit.position,secondary.hit.position)<1e-7);
 assert(primary.parity==1&&secondary.parity==-1);
 assert(secondary.hit.delay>primary.hit.delay);
 printf("Same-source images: delay difference %.9g, magnifications %.6g %.6g\n",secondary.hit.delay-primary.hit.delay,primary.magnification,secondary.magnification);
 wr_grwave_scatter coarse,fine;
 for(int ell=0;ell<3;ell++){
  assert(wr_grwave_scalar_scatter(ell,.3,400,.08,&coarse));
  assert(wr_grwave_scalar_scatter(ell,.3,400,.04,&fine));
  assert(fine.flux_error<1e-6&&coarse.flux_error<1e-5);
  assert(fabs(coarse.transmission-fine.transmission)<1e-5);
  assert(fine.transmission>=0&&fine.transmission<=1.000001);
  printf("Scalar Schwarzschild ell=%d: T=%.8g R=%.8g flux error=%.3g\n",ell,fine.transmission,fine.reflection,fine.flux_error);
 }
 assert(wr_grwave_scalar_scatter(0,.01,2000,.08,&fine));
 assert(fabs(fine.transmission/(16*.01*.01)-1)<.25);
 puts("Phase 13 coherent path, point lens and Kerr endpoint tests passed");return 0;
}
