/* CSV demo: weak-field point-mass diffraction vs geometric optics. */
#include "wr_grwave.h"
#include <stdio.h>
#include <string.h>
int main(int argc,char **argv){
 if(argc==2&&!strcmp(argv[1],"fold")){
  puts("x,amplitude,intensity");for(int i=-100;i<=100;i++){double x=i*.05,a;if(!wr_grwave_fold(x,&a))return 1;printf("%.8g,%.17g,%.17g\n",x,a,a*a);}return 0;
 }
 if(argc==2&&!strcmp(argv[1],"band")){
  wr_grwave_path p[]={{0,3.08354,0,0},{1.72604,2.09023,0,1}};
  puts("frequency_M,width_M,intensity");for(int i=0;i<=200;i++)for(int j=0;j<=4;j++){double f=.5+i*.025,w=j*.25,a;if(!wr_grwave_band_intensity(p,2,f,w,&a))return 1;printf("%.8g,%.8g,%.17g\n",f,w,a);}return 0;
 }
 if(argc==2&&(!strcmp(argv[1],"scatter")||!strcmp(argv[1],"em"))){
  int em=!strcmp(argv[1],"em");
  puts("omega_M,ell,reflection,transmission,flux_error,outer_potential_ratio");
  for(int ell=em;ell<3+em;ell++)for(int i=1;i<=100;i++){
   double w=i*.01;wr_grwave_scatter s;if(!(em?wr_grwave_em_scatter(ell,w,2000,.08,&s):wr_grwave_scalar_scatter(ell,w,2000,.08,&s)))return 1;
   printf("%.8g,%d,%.17g,%.17g,%.17g,%.17g\n",w,ell,s.reflection,s.transmission,s.flux_error,s.outer_potential_ratio);
  }return 0;
 }
 if(argc==2&&!strcmp(argv[1],"paths")){
  wr_blackhole b;wr_blackhole_default(&b);b.relativistic=1;b.spin=0;b.disk_inner=-1;b.max_dist=180; if(!wr_blackhole_prepare(&b))return 1;
  wr_grwave_image a,c;wr_vec3 o=wr_v3(0,0,35),f=wr_v3(0,0,-1),u=wr_v3(1,0,0),target=wr_v3(3,0,-35);
  if(!wr_grwave_shoot(&b,o,f,u,target,.31,0,&a)||!wr_grwave_shoot(&b,o,f,u,target,-.275,0,&c))return 1;
  /* Example minimum/saddle phases, manually assigned for this two-image case.
   * Frequency is cycles per M, so the delay is in M rather than seconds. */
  wr_grwave_path p[]={{a.hit.delay,a.magnification,0,0},{c.hit.delay,c.magnification,0,1}};
  fprintf(stderr,"Two images: delay difference %.12g M; magnifications %.9g %.9g\n",c.hit.delay-a.hit.delay,a.magnification,c.magnification);
  puts("frequency_M,amplitude_re,amplitude_im,intensity");
  for(int i=0;i<=500;i++){double f=i*.02;wr_cplx z;if(!wr_grwave_sum(p,2,f,&z))return 1;printf("%.8g,%.17g,%.17g,%.17g\n",f,z.re,z.im,wr_cabs2(z));}return 0;
 }
 if(argc!=1){fprintf(stderr,"usage: wr_grwave [paths|scatter|em|fold|band]\n");return 2;}
 puts("w,y,exact_re,exact_im,exact_intensity,geometric_intensity");
 for(int i=0;i<=100;i++)for(int j=0;j<=100;j++){
  double w=i*.1,y=j*.02;wr_cplx a,b;
  if(!wr_grwave_point_exact(w,y,&a))return 1;
  printf("%.8g,%.8g,%.17g,%.17g,%.17g,",w,y,a.re,a.im,wr_cabs2(a));
  if(wr_grwave_point_geo(w,y,&b))printf("%.17g",wr_cabs2(b));
  puts("");
 }
 return 0;
}
