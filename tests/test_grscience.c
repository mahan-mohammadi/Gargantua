#include "wr_grscience.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
int main(void){
 double g[4][4],iv[4][4],u[4],b[4],G[4][4][4];wr_vec3 x=wr_v3(8,3,7);
 assert(wr_gr_metric(1,.9,x,g,iv));for(int i=0;i<4;i++)for(int j=0;j<4;j++){double q=0;for(int k=0;k<4;k++)q+=g[i][k]*iv[k][j];assert(fabs(q-(i==j))<1e-12);}
 assert(wr_gr_fluid(1,.9,x,wr_v3(.1,.02,-.1),wr_v3(1,2,3),u,b));double uu=0,ub=0;for(int i=0;i<4;i++)for(int j=0;j<4;j++){uu+=g[i][j]*u[i]*u[j];ub+=g[i][j]*u[i]*b[j];}assert(fabs(uu+1)<1e-12&&fabs(ub)<1e-12);
 assert(wr_gr_connection(0,0,x,G));for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int k=0;k<4;k++)assert(G[i][j][k]==0);
 double k[4]={1,1,0,0},f[4]={0,0,1,0};assert(wr_gr_transport_step(0,0,x,k,1,f));assert(f[2]==1&&f[0]==0&&f[1]==0&&f[3]==0);
 wr_stokes s={0},j={2,0,0,0};double a[4]={.7,0,0,0},r[3]={0};assert(wr_stokes_step(&s,&j,a,r,3));assert(fabs(s.I-2*(-expm1(-2.1))/.7)<1e-12);
 s=(wr_stokes){1,1,0,0};j=(wr_stokes){0};a[0]=0;r[2]=1;assert(wr_stokes_step(&s,&j,a,r,1));assert(fabs(s.Q-cos(1))<.0001&&fabs(s.U-sin(1))<.0001);
 s=(wr_stokes){1,0,1,0};r[2]=0;r[0]=1;assert(wr_stokes_step(&s,&j,a,r,1));assert(fabs(s.V-sin(1))<.0001);
#ifdef WR_HAVE_HDF5
 wr_plasma_grid grid;wr_plasma_cell c;assert(wr_plasma_load(&grid,"scenes/science_demo.h5"));assert(grid.has_velocity);assert(wr_plasma_sample(&grid,wr_v3_zero(),&c));assert(fabs(c.density-1)<1e-12&&fabs(c.vx-.02)<1e-12);
#endif
 wr_blackhole bh;wr_blackhole_default(&bh);double J[6][6],L[6][6];assert(wr_gr_tangent(&bh,wr_v3(20,2,4),wr_v3(1,0,0),2,64,J));assert(wr_gr_tangent(&bh,wr_v3(20,2,4),wr_v3(1,0,0),2,128,L));for(int i=0;i<6;i++)for(int j=0;j<6;j++)assert(fabs(J[i][j]-L[i][j])<1e-7);
 puts("GR science checks passed");return 0;
}
