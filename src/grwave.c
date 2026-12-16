#include "wr_grwave.h"
#include <float.h>
#include <math.h>
#define PI 3.14159265358979323846264338327950288
int wr_grwave_sum(const wr_grwave_path *p,int n,double hz,wr_cplx *out){
 if(!p||!out||n<1||!isfinite(hz)||hz<0)return 0;
 double t0=INFINITY;for(int i=0;i<n;i++){
  if(!isfinite(p[i].delay)||!isfinite(p[i].magnification)||p[i].magnification<0||!isfinite(p[i].tau)||p[i].tau<0||p[i].maslov<0)return 0;
  t0=fmin(t0,p[i].delay);
 }
 double re=0,im=0,cr=0,ci=0;
 for(int i=0;i<n;i++){
  long double cycles=(long double)hz*((long double)p[i].delay-t0);
  if(!isfinite(cycles))return 0;
  double phase=(double)(2*PI*remainderl(cycles,1.L))-PI*.5*(p[i].maslov%4);
  wr_cplx z=wr_cpolar(sqrt(p[i].magnification)*exp(-.5*p[i].tau),phase);
  double a=z.re-cr,b=re+a;cr=(b-re)-a;re=b;a=z.im-ci;b=im+a;ci=(b-im)-a;im=b;
 }
 *out=wr_c(re,im);return isfinite(re)&&isfinite(im);
}
int wr_grwave_point_geo(double w,double y,wr_cplx *out){
 if(!out||!isfinite(w)||w<=0||!isfinite(y)||y<=0)return 0;
 double s=hypot(y,2),xp=(y+s)/2,xm=-1/xp;
 double neg=1/(pow(xp,4)-1),pos=1+neg;
 double dt=.5*y*s+2*log(xp);
 if(!isfinite(dt)||!isfinite(neg)||!isfinite(w*dt))return 0;
 *out=wr_cadd(wr_c(sqrt(pos),0),wr_cpolar(sqrt(neg),remainder(w*dt,2*PI)-PI/2));
 (void)xm;return isfinite(out->re)&&isfinite(out->im);
}
/* Lanczos log Gamma for Re(z)>=0.5. */
static wr_cplx clogz(wr_cplx z){return wr_c(log(wr_cabs(z)),wr_carg(z));}
static wr_cplx lgamma_z(wr_cplx z){
 static const double p[]={676.5203681218851,-1259.1392167224028,771.32342877765313,-176.61502916214059,12.507343278686905,-.13857109526572012,9.9843695780195716e-6,1.5056327351493116e-7};
 z=wr_csub(z,wr_c(1,0));wr_cplx a=wr_c(.99999999999980993,0);
 for(int i=0;i<8;i++)a=wr_cadd(a,wr_cdiv(wr_c(p[i],0),wr_cadd(z,wr_c(i+1,0))));
 wr_cplx t=wr_cadd(z,wr_c(7.5,0));
 return wr_cadd(wr_csub(wr_cmul(wr_cadd(z,wr_c(.5,0)),clogz(t)),t),wr_cadd(wr_c(.5*log(2*PI),0),clogz(a)));
}
int wr_grwave_point_exact(double w,double y,wr_cplx *out){
 if(!out||!isfinite(w)||!isfinite(y)||w<0||w>10||y<0||y>2)return 0;
 if(w==0){*out=wr_c(1,0);return 1;}
 /* Extended precision reduces cancellation in the confluent hypergeometric series. */
 long double tr=1,ti=0,sr=1,si=0,z=.5L*w*y*y;
 int converged=0;
 for(int k=1;k<=512;k++){
  long double ar=-.5L*w*z/(k*(long double)k),ai=(k-1)*z/(k*(long double)k);
  long double r=tr*ar-ti*ai;ti=tr*ai+ti*ar;tr=r;sr+=tr;si+=ti;
  if(hypotl(tr,ti)<4*LDBL_EPSILON*fmaxl(1,hypotl(sr,si))){converged=1;break;}
 }
 if(!converged)return 0;
 double xp=.5*(y+hypot(y,2)),phi=.5/(xp*xp)-log(xp);
 wr_cplx logpre=wr_cadd(wr_c(PI*w/4,.5*w*(log(w/2)-2*phi)),lgamma_z(wr_c(1,-w/2)));
 *out=wr_cmul(wr_cexp(logpre),wr_c((double)sr,(double)si));return isfinite(out->re)&&isfinite(out->im);
}

static int shoot_ray(const wr_blackhole *bh,wr_vec3 o,wr_vec3 f,wr_vec3 u,wr_vec3 v,wr_vec3 target,double a,double b,wr_grwave_hit *hit){
 return wr_grwave_plane(bh,wr_ray_make(o,wr_v3_madd(wr_v3_madd(f,u,a),v,b)),target,f,hit);
}
int wr_grwave_shoot(const wr_blackhole *bh,wr_vec3 o,wr_vec3 f,wr_vec3 u,wr_vec3 target,double a,double b,wr_grwave_image *out){
 if(!bh||!out||!(wr_v3_len2(f)>0)||!isfinite(a)||!isfinite(b)||wr_v3_len2(bh->observer_beta)>0)return 0;
 f=wr_v3_normalize(f);u=wr_v3_madd(u,f,-wr_v3_dot(u,f));if(!(wr_v3_len2(u)>0))return 0;
 u=wr_v3_normalize(u);wr_vec3 v=wr_v3_cross(f,u),delta=wr_v3_sub(target,o);double D=wr_v3_dot(delta,f);
 if(!(D>0))return 0;
 for(int i=0;i<24;i++){
  wr_grwave_hit h,ap,am,bp,bm;double e=1e-5;
  if(!shoot_ray(bh,o,f,u,v,target,a,b,&h)||!shoot_ray(bh,o,f,u,v,target,a+e,b,&ap)||!shoot_ray(bh,o,f,u,v,target,a-e,b,&am)||!shoot_ray(bh,o,f,u,v,target,a,b+e,&bp)||!shoot_ray(bh,o,f,u,v,target,a,b-e,&bm))return 0;
  wr_vec3 A=wr_v3_scale(wr_v3_sub(ap.position,am.position),.5/e),B=wr_v3_scale(wr_v3_sub(bp.position,bm.position),.5/e),r=wr_v3_sub(h.position,target);
  double j00=wr_v3_dot(A,u),j10=wr_v3_dot(A,v),j01=wr_v3_dot(B,u),j11=wr_v3_dot(B,v),det=j00*j11-j10*j01;
  if(!isfinite(det)||fabs(det)<1e-10*D*D)return 0;
  double rx=wr_v3_dot(r,u),ry=wr_v3_dot(r,v);
  if(hypot(rx,ry)<1e-8*bh->mass){
   double a0=wr_v3_dot(delta,u)/D,b0=wr_v3_dot(delta,v)/D;
   double mag=D*D/fabs(det)*pow((1+a0*a0+b0*b0)/(1+a*a+b*b),1.5);
   if(!isfinite(mag))return 0;
   *out=(wr_grwave_image){h,a,b,mag,det>0?1:-1};return 1;
  }
  double da=(j11*rx-j01*ry)/det,db=(-j10*rx+j00*ry)/det,scale=fmin(1,.05/fmax(hypot(da,db),1e-30));
  a-=scale*da;b-=scale*db;
 }
 return 0;
}

/* Scalar Schwarzschild wave equation in the tortoise coordinate r*:
 * u'' + [omega^2 - (1-2/r)(ell(ell+1)/r^2 + 2/r^3)] u = 0.
 * Evolve r simultaneously with dr/dr*=1-2/r. */
typedef struct { double r; wr_cplx u,v; } wave_state;
static double mode_potential(double r,int ell,int spin){return (1-2/r)*((double)ell*(ell+1)+2.0*(1-spin*spin)/r)/(r*r);}
static wave_state scalar_rhs(wave_state s,int ell,double w,int spin){
 return (wave_state){1-2/s.r,s.v,wr_cscale(s.u,mode_potential(s.r,ell,spin)-w*w)};
}
static wave_state scalar_add(wave_state s,wave_state k,double h){
 return (wave_state){s.r+h*k.r,wr_cadd(s.u,wr_cscale(k.u,h)),wr_cadd(s.v,wr_cscale(k.v,h))};
}
static double tortoise(double r){return r+2*log(r/2-1);}
static int mode_scatter(int ell,int spin,double w,double outer,double step,wr_grwave_scatter *out){
 if(!out||ell<spin||ell>16||!isfinite(w)||w<=0||w>10||!isfinite(outer)||outer<30||!isfinite(step)||step<=0)return 0;
 double start=2+1e-7, x0=tortoise(start),x1=tortoise(outer);
 /* Keep the oscillator and potential resolved even for coarse input steps. */
 double hmax=fmin(step,fmin(.1,.05/fmax(w,(ell+1)/5.0)));
 double count=ceil((x1-x0)/hmax);if(!isfinite(count)||count>2000000)return 0;
 int n=(int)count;double h=(x1-x0)/n;
 wr_cplx u=wr_cexp_i(-w*x0);
 wave_state s={start,u,wr_cmul(wr_c(0,-w),u)};
 for(int i=0;i<n;i++){
  wave_state a=scalar_rhs(s,ell,w,spin),b=scalar_rhs(scalar_add(s,a,h/2),ell,w,spin),c=scalar_rhs(scalar_add(s,b,h/2),ell,w,spin),d=scalar_rhs(scalar_add(s,c,h),ell,w,spin);
  s=scalar_add(s,a,h/6);s=scalar_add(s,b,h/3);s=scalar_add(s,c,h/3);s=scalar_add(s,d,h/6);
  if(!isfinite(s.u.re)||!isfinite(s.u.im)||!isfinite(s.v.re)||!isfinite(s.v.im))return 0;
 }
 /* Account for the integrated endpoint radius in phase matching. */
 double x=tortoise(s.r);wr_cplx iv=wr_cmul(wr_c(0,1/w),s.v);
 wr_cplx in=wr_cscale(wr_cmul(wr_cadd(s.u,iv),wr_cexp_i(w*x)),.5),ref=wr_cscale(wr_cmul(wr_csub(s.u,iv),wr_cexp_i(-w*x)),.5);
 double a=wr_cabs2(in),b=wr_cabs2(ref);if(!(a>0)||!isfinite(a)||!isfinite(b))return 0;
 double R=b/a,T=1/a;*out=(wr_grwave_scatter){in,ref,R,T,fabs(R+T-1),mode_potential(s.r,ell,spin)/(w*w),n};return 1;
}

int wr_grwave_scalar_scatter(int ell,double w,double outer,double step,wr_grwave_scatter *out){return mode_scatter(ell,0,w,outer,step,out);}
int wr_grwave_em_scatter(int ell,double w,double outer,double step,wr_grwave_scatter *out){return mode_scatter(ell,1,w,outer,step,out);}

int wr_grwave_band_intensity(const wr_grwave_path *p,int n,double center,double width,double *out){
 if(!out||!isfinite(width)||width<0||!isfinite(center)||center<width/2||n>4096)return 0;
 wr_cplx check;if(!wr_grwave_sum(p,n,center,&check))return 0;
 long double sum=0;
 for(int i=0;i<n;i++){
  long double ai=sqrtl(p[i].magnification)*expl(-.5L*p[i].tau);sum+=ai*ai;
  for(int j=0;j<i;j++){
   long double aj=sqrtl(p[j].magnification)*expl(-.5L*p[j].tau),dt=(long double)p[i].delay-p[j].delay;
   long double x=PI*(long double)width*dt,phase=2*PI*remainderl((long double)center*dt,1.L)-PI*.5L*((p[i].maslov%4)-(p[j].maslov%4));
   long double sinc=fabsl(x)<1e-8L?1-x*x/6:sinl(x)/x;
   sum+=2*ai*aj*cosl(phase)*sinc;
  }
 }
 *out=(double)fmaxl(0,sum);return isfinite(*out);
}
int wr_grwave_fold(double x,double *out){
 if(!out||!isfinite(x)||fabs(x)>5)return 0;
 /* Ai''=x Ai; Taylor recurrence about zero, extended precision. */
 long double c[96]={0};c[0]=1/(powl(3,2.L/3)*tgammal(2.L/3));c[1]=-1/(powl(3,1.L/3)*tgammal(1.L/3));
 for(int n=3;n<96;n++)c[n]=c[n-3]/(n*(n-1));
 long double v=0;for(int n=95;n>=0;n--)v=v*x+c[n];*out=(double)v;return isfinite(*out);
}
