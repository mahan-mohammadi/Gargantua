#include "wr_gpu.h"
#include "wr_phase11.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
int main(void){
 double a[9*9*3]={0},b[9*9*3];a[0]=1;a[3*(4*9+4)+1]=2;memcpy(b,a,sizeof a);char error[160];
 assert(!wr_airy_psf_gpu(a,9,9,0,error,sizeof error));assert(!memcmp(a,b,sizeof a));
 if(!wr_airy_psf_gpu(a,9,9,2,error,sizeof error)){
     assert(!memcmp(a,b,sizeof a));
     if(strstr(error,"no OpenCL GPU")||strstr(error,"loader unavailable")||strstr(error,"Linux only")){
         printf("GPU execution skipped: %s; failure leaves image unchanged\n",error);return 0;
     }
     fprintf(stderr,"GPU implementation failed: %s\n",error);return 1;
 }
 assert(wr_airy_psf(b,9,9,2));double sum[3]={0};for(int i=0;i<243;i++){assert(fabs(a[i]-b[i])<2e-5);sum[i%3]+=a[i];}assert(fabs(sum[0]-1)<2e-5&&fabs(sum[1]-2)<2e-5);puts("OpenCL PSF reference and flux checks passed");return 0;
}
