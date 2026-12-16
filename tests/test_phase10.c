#include <assert.h>
#include <math.h>
#include <stdio.h>
#include "wr_blackhole.h"
#include "wr_phase10.h"
int main(void){
 wr_plasma_grid g={.n=2,.extent=1};for(int i=0;i<8;i++)g.cell[i]=(wr_plasma_cell){.density=i+1,.temperature=2,.by=1};
 wr_plasma_cell c;assert(wr_plasma_sample(&g,wr_v3_zero(),&c));assert(fabs(c.density-4.5)<1e-12);assert(c.temperature==2&&c.by==1);assert(!wr_plasma_sample(&g,wr_v3(2,0,0),&c));
 double rgb[27]={0};rgb[12]=rgb[13]=rgb[14]=10;assert(wr_anamorphic_glare(rgb,9,1,.4));double sum=0;for(int i=0;i<27;i++)sum+=rgb[i];assert(fabs(sum-30)<1e-10);assert(rgb[9]>0&&rgb[15]>0);
 puts("phase10 interpolation and glare checks passed");return 0;
}
