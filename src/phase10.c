#include "wr_phase10.h"
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
int wr_anamorphic_glare(double *rgb,int w,int h,double amount){
 if(!rgb||w<1||h<1||!isfinite(amount)||amount<0||amount>1||(size_t)w>SIZE_MAX/sizeof(double)/3/(size_t)h)return 0;
 size_t n=(size_t)w*h*3;double *a=calloc(n,sizeof *a);if(!a)return 0;
 int rad=w/18;if(rad<1)rad=1;if(rad>128)rad=128;
 for(int y=0;y<h;y++)for(int x=0;x<w;x++){
  size_t i=((size_t)y*w+x)*3;double lum=.2126*rgb[i]+.7152*rgb[i+1]+.0722*rgb[i+2];
  double f=lum>1?amount*(1-1/lum):0, norm=0;
  int lo=x-rad<0?-x:-rad,hi=x+rad>=w?w-1-x:rad;
  for(int k=lo;k<=hi;k++)norm+=exp(-3.*abs(k)/rad);
  for(int c=0;c<3;c++){double v=rgb[i+c]*f;a[i+c]+=rgb[i+c]-v;for(int k=lo;k<=hi;k++)a[((size_t)y*w+x+k)*3+c]+=v*exp(-3.*abs(k)/rad)/norm;}
 }
 for(size_t i=0;i<n;i++)rgb[i]=a[i];
 free(a);return 1;
}
