#include <assert.h>
#include <math.h>
#include <stdio.h>
#include "wr_blackhole.h"
int main(void) {
 for(int j=-9;j<=9;j++) {double a=j/10., r=wr_blackhole_isco(1,a); assert(wr_nt_flux(r,a,r)==0); assert(wr_nt_flux(r*1.5,a,r)>0); double R=10000; double expected=1.5/pow(R,3)*(1-sqrt(r/R)); assert(fabs(wr_nt_flux(R,a,r)/expected-1)<.1);}
 wr_blackhole b;wr_blackhole_default(&b); b.relativistic=1;b.physical_disk=1;b.thickness=.025;b.nt_disk=1;b.disk_inner=-1;b.turbulence=1;b.synchrotron=.2;b.plasma_tau=.1;b.faraday=.2;assert(wr_blackhole_prepare(&b));
 wr_ray ray=wr_ray_make(wr_v3(0,4,35),wr_v3(9,-4,-35));
 wr_stokes s=wr_blackhole_trace_stokes(&b,ray,wr_v3_zero(),550e-9);double i=wr_blackhole_trace_spectral(&b,ray,wr_v3_zero(),550e-9,0); assert(isfinite(s.I)&&s.I>0);assert(fabs(i-s.I)<1e-10*fmax(1,i));assert(hypot(s.Q,s.U)<=s.I+1e-10);assert(s.V==0);assert(hypot(s.Q,s.U)>0);
 b.time=100; double t=wr_blackhole_trace_spectral(&b,ray,wr_v3_zero(),550e-9,0);assert(fabs(t-i)>1e-10);
 wr_gr_bundle g=wr_blackhole_bundle(&b,wr_ray_make(wr_v3(0,4,35),wr_v3(1,0,1)),1e-4);assert(g.valid);assert(isfinite(wr_v3_len(g.dd_du))&&wr_v3_len(g.dd_du)>0);
 puts("phase9 checks passed");return 0;
}
