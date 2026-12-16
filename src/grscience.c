#include "wr_grscience.h"
#include <math.h>
#include <string.h>
int wr_gr_metric(double m,double a,wr_vec3 x,double g[4][4],double inv[4][4]){
 if(!isfinite(m)||m<0||!isfinite(a)||fabs(a)>1)return 0;
 double A=m*a,q=wr_v3_len2(x)-A*A,r2=.5*(q+hypot(q,2*A*x.y)),r=sqrt(r2),D=r2+A*A;
 if(!(r>0)||!isfinite(r))return 0;
 double H=m*r*r2/(r2*r2+A*A*x.y*x.y),l[4]={-1,(r*x.x+A*x.z)/D,x.y/r,(r*x.z-A*x.x)/D};
 for(int i=0;i<4;i++)for(int j=0;j<4;j++){double eta=i==j?(i==0?-1:1):0;g[i][j]=eta+2*H*l[i]*l[j];inv[i][j]=eta-2*H*l[i]*l[j]*(i==0?-1:1)*(j==0?-1:1);}return 1;
}
int wr_gr_fluid(double m,double a,wr_vec3 x,wr_vec3 v,wr_vec3 B,double u[4],double b[4]){
 double g[4][4],iv[4][4],w[4]={1,v.x,v.y,v.z},c[4]={0,B.x,B.y,B.z},n=0,d=0;
 if(!wr_gr_metric(m,a,x,g,iv))return 0;
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)n+=g[i][j]*w[i]*w[j];if(!(n<0)||!isfinite(n))return 0;
 for(int i=0;i<4;i++)u[i]=w[i]/sqrt(-n);
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)d+=g[i][j]*u[i]*c[j];
 for(int i=0;i<4;i++){b[i]=c[i]+d*u[i];if(!isfinite(b[i]))return 0;}return 1;
}
int wr_gr_connection(double m,double a,wr_vec3 x,double G[4][4][4]){
 double g[4][4],iv[4][4],dg[4][4][4]={0};if(!wr_gr_metric(m,a,x,g,iv))return 0;
 double h=1e-5*fmax(m,wr_v3_len(x));if(!(h>0))return 0;
 for(int d=1;d<4;d++){wr_vec3 e=wr_v3(d==1?h:0,d==2?h:0,d==3?h:0);double p[4][4],n[4][4],tmp[4][4];if(!wr_gr_metric(m,a,wr_v3_add(x,e),p,tmp)||!wr_gr_metric(m,a,wr_v3_sub(x,e),n,tmp))return 0;for(int i=0;i<4;i++)for(int j=0;j<4;j++)dg[d][i][j]=(p[i][j]-n[i][j])/(2*h);}
 for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int k=0;k<4;k++){G[i][j][k]=0;for(int l=0;l<4;l++)G[i][j][k]+=.5*iv[i][l]*(dg[j][l][k]+dg[k][l][j]-dg[l][j][k]);}return 1;
}
/* Frozen midpoint connection; Cayley step preserves metric norm for constant metric. */
static int solve4(double A[4][5],double f[4]){for(int i=0;i<4;i++){int p=i;for(int j=i+1;j<4;j++)if(fabs(A[j][i])>fabs(A[p][i]))p=j;if(!isfinite(A[p][i])||fabs(A[p][i])<1e-14)return 0;for(int k=i;k<5;k++){double t=A[i][k];A[i][k]=A[p][k];A[p][k]=t;}double v=A[i][i];for(int k=i;k<5;k++)A[i][k]/=v;for(int j=0;j<4;j++)if(j!=i){v=A[j][i];for(int k=i;k<5;k++)A[j][k]-=v*A[i][k];}}for(int i=0;i<4;i++)f[i]=A[i][4];return 1;}
int wr_gr_transport_step(double m,double a,wr_vec3 x,const double k[4],double h,double f[4]){
 double G[4][4][4],A[4][5];if(!wr_gr_connection(m,a,x,G)||!isfinite(h))return 0;
 for(int i=0;i<4;i++){A[i][4]=f[i];for(int j=0;j<4;j++){double c=0;for(int l=0;l<4;l++)c+=G[i][l][j]*k[l];A[i][j]=(i==j)+.5*h*c;A[i][4]-=.5*h*c*f[j];}}return solve4(A,f);
}
int wr_stokes_step(wr_stokes *s,const wr_stokes *j,const double a[4],const double r[3],double h){
 if(!s||!j||!isfinite(h)||h<0)return 0;
 double K[4][4]={{a[0],a[1],a[2],a[3]},{a[1],a[0],r[2],-r[1]},{a[2],-r[2],a[0],r[0]},{a[3],r[1],-r[0],a[0]}};
 double v[4]={s->I,s->Q,s->U,s->V},src[4]={j->I,j->Q,j->U,j->V},norm=0;
 for(int i=0;i<4;i++){double sum=0;for(int k=0;k<4;k++)sum+=fabs(K[i][k]);norm=fmax(norm,sum);if(!isfinite(src[i])||!isfinite(v[i])||!isfinite(sum))return 0;}
 if(h*norm>10000)return 0;
 /* Exact scalar solution for non-coupled transfer; implicit midpoint otherwise. */
 if(a[1]==0&&a[2]==0&&a[3]==0&&r[0]==0&&r[1]==0&&r[2]==0){double t=exp(-h*a[0]),w=a[0]==0?h:-expm1(-h*a[0])/a[0];for(int i=0;i<4;i++)v[i]=t*v[i]+w*src[i];}
 else {int n=1+(int)ceil(h*norm/.03);double d=h/n;for(int q=0;q<n;q++){double A[4][5];for(int i=0;i<4;i++){A[i][4]=v[i]+d*src[i];for(int k=0;k<4;k++){A[i][k]=(i==k)+.5*d*K[i][k];A[i][4]-=.5*d*K[i][k]*v[k];}}if(!solve4(A,v))return 0;}}
 *s=(wr_stokes){v[0],v[1],v[2],v[3]};return isfinite(v[0])&&isfinite(v[1])&&isfinite(v[2])&&isfinite(v[3]);
}
