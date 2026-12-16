#include "wr_grwave.h"
#include <stdio.h>
#include <stdlib.h>
#define CHECK(x) do {if(!(x)){fprintf(stderr,"FAIL line %d\n",__LINE__);return 1;} }while(0)
int main(void){
 wr_grwave_path p[]={{0,1,0,0},{2,1,0,0}};double a,b;wr_cplx z;
 CHECK(wr_grwave_band_intensity(p,2,1,0,&a)&&fabs(a-4)<1e-13);
 CHECK(wr_grwave_band_intensity(p,2,1,.5,&a)&&fabs(a-2)<1e-13);
 p[1].maslov=1;p[1].tau=.3;
 CHECK(wr_grwave_band_intensity(p,2,.8,.4,&a)); b=0;
 for(int i=0;i<10000;i++){CHECK(wr_grwave_sum(p,2,.6+(i+.5)*.4/10000,&z));b+=wr_cabs2(z)/10000;}
 CHECK(fabs(a-b)<1e-8);
 CHECK(wr_grwave_fold(0,&a)&&fabs(a-.355028053887817)<1e-14);
 CHECK(wr_grwave_fold(-2,&a)&&fabs(a-.227407428201686)<1e-13);
 CHECK(wr_grwave_fold(5,&a)&&fabs(a-.000108344428136074)<1e-12);
 CHECK(!wr_grwave_fold(6,&a));
 wr_grwave_scatter s,t;CHECK(!wr_grwave_em_scatter(0,.3,1000,.05,&s));
 for(int l=1;l<=3;l++){CHECK(wr_grwave_em_scatter(l,.3,1000,.05,&s));CHECK(wr_grwave_em_scatter(l,.3,2000,.025,&t));CHECK(s.flux_error<1e-6&&t.flux_error<1e-6);CHECK(fabs(s.transmission-t.transmission)<1e-4);printf("ell=%d R=%.12g T=%.12g flux error=%.3g refinement=%.3g\n",l,t.reflection,t.transmission,t.flux_error,fabs(s.transmission-t.transmission));}
 puts("Phase 13.2 tests passed");return 0;
}
