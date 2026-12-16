#include "wr_blackhole.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
int main(void){
 wr_blackhole b;wr_blackhole_default(&b); b.relativistic=1;b.disk_inner=-1;b.spin=.9;b.thickness=.025;b.physical_disk=1;b.nt_disk=1;b.synchrotron=.1;b.plasma_tau=.15;b.jet=.03;assert(wr_blackhole_prepare(&b));
 double l[]={1.3e-3,650e-9,400e-9,1e-8,1e-6},v[5],maxerr=0;
 for(int i=-5;i<=5;i++)for(int j=-3;j<=3;j++){
 wr_ray r=wr_ray_make(wr_v3(0,5,35),wr_v3(i*.06,-.14+j*.04,-1));assert(wr_blackhole_trace_multi(&b,r,wr_v3(.1,.2,.3),l,5,v));
 for(int k=0;k<5;k++){double ref=wr_blackhole_trace_spectral(&b,r,wr_v3(.1,.2,.3),l[k],NULL);double e=fabs(ref-v[k])/(1+fabs(ref));maxerr=fmax(maxerr,e);assert(e<1e-12);}}
 printf("385 spectral comparisons, max scaled error %.9g\n",maxerr);
 /* Exercise the maximum lane count, repeated wavelengths, and invalid input. */
 double wavelengths[128],values[128];for(int i=0;i<128;i++)wavelengths[i]=l[i%5];
 wr_ray sample=wr_ray_make(wr_v3(0,5,35),wr_v3(.05,-.14,-1));
 assert(wr_blackhole_trace_multi(&b,sample,wr_v3_zero(),wavelengths,128,values));
 for(int i=0;i<128;i++)assert(fabs(values[i]-values[i%5])<1e-14*(1+fabs(values[i])));
 assert(!wr_blackhole_trace_multi(&b,sample,wr_v3_zero(),wavelengths,129,values));
 wavelengths[0]=0;assert(!wr_blackhole_trace_multi(&b,sample,wr_v3_zero(),wavelengths,128,values));
 /* Legacy and thermal-only paths must match independently traced wavelengths. */
 for(int mode=0;mode<3;mode++){
     wr_blackhole test=b;test.jet=0;test.synchrotron=0;test.plasma_tau=0;
     if(mode==1){test.thickness=0;test.physical_disk=0;test.nt_disk=0;}
     if(mode==2){test.thickness=0;test.physical_disk=0;test.nt_disk=0;test.relativistic=0;}
     assert(wr_blackhole_prepare(&test));
     for(int j=-2;j<=2;j++){
         wr_ray ray=wr_ray_make(wr_v3(0,5,35),wr_v3(j*.05,-.14,-1));
         assert(wr_blackhole_trace_multi(&test,ray,wr_v3(.1,.2,.3),l,5,v));
         for(int k=0;k<5;k++){double ref=wr_blackhole_trace_spectral(&test,ray,wr_v3(.1,.2,.3),l[k],NULL);assert(fabs(v[k]-ref)<1e-12*(1+fabs(ref)));}
     }
 }
 puts("128-channel and 75 legacy/thermal wavelength comparisons passed");
 b.thickness=0;b.disk_intensity=0;b.jet=0;b.starfield=0;wr_ray r=wr_ray_make(wr_v3(0,0,35),wr_v3(.3,0,-1));wr_geodesic_info a,c;wr_blackhole_trace_rgb(&b,r,wr_v3_zero(),&a);b.rk45=1;wr_blackhole_trace_rgb(&b,r,wr_v3_zero(),&c);assert(a.escaped&&c.escaped);double e=wr_v3_len(wr_v3_sub(a.final_dir,c.final_dir));printf("RK45 escape direction difference %.9g\n",e);assert(e<1e-5);
 static wr_plasma_grid grid={.n=16,.extent=8,.has_velocity=1},grid2;
 for(int i=0;i<16*16*16;i++){double f=sin(i*.1);grid.cell[i]=(wr_plasma_cell){1+f,2+f,f,f*.2,f*.3,f*.4,f*.5,f*.6};}
 grid2=grid;for(int i=0;i<16*16*16;i++)grid2.cell[i].density+=1;
 double maxcell=0;for(int i=0;i<1000;i++){wr_vec3 p=wr_v3(8*sin(i*.27),8*cos(i*.39),8*sin(i*.17));wr_plasma_cell a,b;assert(wr_plasma_sample(&grid,p,&a)&&wr_plasma_sample_scalar(&grid,p,&b));wr_plasma_cell pair_a,pair_b,ref_b;assert(wr_plasma_sample_pair(&grid,&grid2,p,&pair_a,&pair_b));assert(wr_plasma_sample(&grid2,p,&ref_b));assert(!memcmp(&a,&pair_a,sizeof a)&&!memcmp(&pair_b,&ref_b,sizeof ref_b));double x[8],y[8];memcpy(x,&a,sizeof x);memcpy(y,&b,sizeof y);for(int k=0;k<8;k++){maxcell=fmax(maxcell,fabs(x[k]-y[k]));assert(fabs(x[k]-y[k])<1e-14);}}
 printf("1000 SIMD/scalar and paired-grid interpolation comparisons, max absolute error %.9g\n",maxcell);
 return 0;
}
