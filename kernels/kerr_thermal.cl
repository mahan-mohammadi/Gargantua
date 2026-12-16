/* Shared thermal Kerr kernel: OpenCL and host reference harness. */
#ifdef __OPENCL_C_VERSION__
#ifndef WR_GPU_FP32
#pragma OPENCL EXTENSION cl_khr_fp64 : enable
#endif
#define GLOBAL __global
#define KERNEL __kernel
#define UINT64_C(x) x##UL
typedef ulong uint64_t;
typedef uint uint32_t;
#else
#include <math.h>
#include <stdint.h>
#include <stddef.h>
#define GLOBAL
#define KERNEL
#endif
#ifdef WR_GPU_FP32
typedef float real;
#define WR_KERR_TOL 2e-6
#else
typedef double real;
#define WR_KERR_TOL 2e-9
#endif
#define WR_PI 3.14159265358979323846
#define WR_C0 299792458.0
typedef struct { real x, y, z; } wr_vec3;

static inline wr_vec3 wr_v3(real x, real y, real z) { wr_vec3 v = {x, y, z}; return v; }
static inline wr_vec3 wr_v3_zero(void) { return wr_v3(0.0, 0.0, 0.0); }

static inline wr_vec3 wr_v3_add(wr_vec3 a, wr_vec3 b) { return wr_v3(a.x + b.x, a.y + b.y, a.z + b.z); }
static inline wr_vec3 wr_v3_sub(wr_vec3 a, wr_vec3 b) { return wr_v3(a.x - b.x, a.y - b.y, a.z - b.z); }
static inline wr_vec3 wr_v3_neg(wr_vec3 a) { return wr_v3(-a.x, -a.y, -a.z); }
static inline wr_vec3 wr_v3_scale(wr_vec3 a, real s) { return wr_v3(a.x * s, a.y * s, a.z * s); }
static inline wr_vec3 wr_v3_mul(wr_vec3 a, wr_vec3 b) { return wr_v3(a.x * b.x, a.y * b.y, a.z * b.z); }
/* a + b * s */
static inline wr_vec3 wr_v3_madd(wr_vec3 a, wr_vec3 b, real s)
{
    return wr_v3(a.x + b.x * s, a.y + b.y * s, a.z + b.z * s);
}
static inline wr_vec3 wr_v3_lerp(wr_vec3 a, wr_vec3 b, real t)
{
    return wr_v3(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t, a.z + (b.z - a.z) * t);
}

static inline real wr_v3_dot(wr_vec3 a, wr_vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline wr_vec3 wr_v3_cross(wr_vec3 a, wr_vec3 b)
{
    return wr_v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
}
static inline real wr_v3_len2(wr_vec3 a) { return wr_v3_dot(a, a); }
static inline real wr_v3_len(wr_vec3 a) { return sqrt(wr_v3_dot(a, a)); }
static inline real wr_v3_dist(wr_vec3 a, wr_vec3 b) { return wr_v3_len(wr_v3_sub(a, b)); }

/* Unit vector. The zero vector maps to the zero vector (no NaNs). */
static inline wr_vec3 wr_v3_normalize(wr_vec3 a)
{
    real l = wr_v3_len(a);
    return l > 0.0 ? wr_v3_scale(a, 1.0 / l) : wr_v3_zero();
}

static inline wr_vec3 wr_v3_min(wr_vec3 a, wr_vec3 b)
{
    return wr_v3(fmin(a.x, b.x), fmin(a.y, b.y), fmin(a.z, b.z));
}
static inline wr_vec3 wr_v3_max(wr_vec3 a, wr_vec3 b)
{
    return wr_v3(fmax(a.x, b.x), fmax(a.y, b.y), fmax(a.z, b.z));
}
/* Component by axis index 0,1,2. */
static inline real wr_v3_get(wr_vec3 a, int axis) { return axis == 0 ? a.x : (axis == 1 ? a.y : a.z); }

typedef struct {
real mass;
real spin;
real horizon;
real disk_inner;
real disk_outer;
real disk_temp;
real disk_intensity;
real doppler;
real max_dist;
real step_scale;
real max_steps;
real optical_depth;
real color_factor;
real nt_peak;
real time;
real turbulence;
real filaments;
real corona;
real ring_refine;
real cinematic_atmosphere;
real cinematic_grazing;
real cinematic_streams;
real cinematic_bands;
real thickness;
real hotspot;
GLOBAL const real *nt_table;
} wr_blackhole;
static real clampd(real x, real lo, real hi)
{
    return x < lo ? lo : (x > hi ? hi : x);
}

static real smoothstepd(real e0, real e1, real x)
{
    real t = clampd((x - e0) / (e1 - e0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

static uint64_t hash_u64(uint64_t x)
{
    x ^= x >> 30;
    x *= UINT64_C(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x *= UINT64_C(0x94d049bb133111eb);
    x ^= x >> 31;
    return x;
}

static real hash3(int ix, int iy, int iz)
{
    uint64_t h = (uint64_t)(uint32_t)ix * UINT64_C(0x9e3779b185ebca87)
               ^ (uint64_t)(uint32_t)iy * UINT64_C(0xc2b2ae3d27d4eb4f)
               ^ (uint64_t)(uint32_t)iz * UINT64_C(0x165667b19e3779f9);
    return (real)(hash_u64(h) >> 11) * (1.0 / 9007199254740992.0);
}

static real value_noise3(real x, real y, real z)
{
    int ix = (int)floor(x);
    int iy = (int)floor(y);
    int iz = (int)floor(z);
    real fx = x - ix;
    real fy = y - iy;
    real fz = z - iz;
    real ux = fx * fx * (3.0 - 2.0 * fx);
    real uy = fy * fy * (3.0 - 2.0 * fy);
    real uz = fz * fz * (3.0 - 2.0 * fz);
    real c000 = hash3(ix,     iy,     iz);
    real c100 = hash3(ix + 1, iy,     iz);
    real c010 = hash3(ix,     iy + 1, iz);
    real c110 = hash3(ix + 1, iy + 1, iz);
    real c001 = hash3(ix,     iy,     iz + 1);
    real c101 = hash3(ix + 1, iy,     iz + 1);
    real c011 = hash3(ix,     iy + 1, iz + 1);
    real c111 = hash3(ix + 1, iy + 1, iz + 1);
    real c00 = c000 + (c100 - c000) * ux;
    real c10 = c010 + (c110 - c010) * ux;
    real c01 = c001 + (c101 - c001) * ux;
    real c11 = c011 + (c111 - c011) * ux;
    real c0 = c00 + (c10 - c00) * uy;
    real c1 = c01 + (c11 - c01) * uy;
    return c0 + (c1 - c0) * uz;
}

static real fbm3(real x, real y, real z, int octaves)
{
    real sum = 0.0;
    real amp = 0.5;
    real freq = 1.0;
    for (int i = 0; i < octaves; i++) {
        sum += amp * value_noise3(x * freq, y * freq, z * freq);
        freq *= 2.03;
        amp *= 0.5;
    }
    return sum;
}

static real nt_temperature(const wr_blackhole *bh,real r) {
    real q=511*log(r/bh->disk_inner)/log(bh->disk_outer/bh->disk_inner);
    int i=(int)clampd(q,0,510); real f=clampd(q-i,0,1);
    return bh->disk_temp*pow(fmax(0,((1-f)*bh->nt_table[i]+f*bh->nt_table[i+1])/bh->nt_peak),.25);
}
real wr_blackhole_planck(real lambda, real temp)
{
    if (!(lambda > 0) || !(temp > 1.0)) return 0.0;
#ifdef WR_GPU_FP32
    /* Work in nanometers and normalized intensity to avoid lambda^5 underflow. */
    real nm=lambda*1e9;
    real x=1.438776877e7/(nm*temp);
    if(x>80)return 0;
    return pow(550/nm,5)*expm1(1.438776877e7/(550*5800.0))/expm1(x);
#else
    const real h_planck = 6.62607015e-34;
    const real k_boltz = 1.380649e-23;
    const real c1 = 2.0 * h_planck * WR_C0 * WR_C0;
    const real c2 = (h_planck * WR_C0) / k_boltz;
    real x = c2 / (lambda * temp);
    if (x > 700.0) return 0.0;
    real l2 = lambda * lambda;
    real l5 = l2 * l2 * lambda;
    return (c1 / l5) / expm1(x);
#endif
}

static real lobe(real l, real mu, real s1, real s2) { real t = (l - mu) / (l < mu ? s1 : s2); return exp(-0.5 * t * t); }
void wr_cie_xyz(real lambda, real *x, real *y, real *z)
{
    real l = lambda * 1e9;
    *x = 1.056 * lobe(l, 599.8, 37.9, 31.0) + 0.362 * lobe(l, 442.0, 16.0, 26.7) - 0.065 * lobe(l, 501.1, 20.4, 26.2);
    *y = 0.821 * lobe(l, 568.8, 46.9, 40.5) + 0.286 * lobe(l, 530.9, 16.3, 31.1);
    *z = 1.217 * lobe(l, 437.0, 11.8, 36.0) + 0.681 * lobe(l, 459.0, 26.0, 13.8);
}
wr_vec3 wr_xyz_to_srgb_linear(real x, real y, real z)
{
    return wr_v3(3.2404542 * x - 1.5371385 * y - 0.4985314 * z,
                -0.9692660 * x + 1.8760108 * y + 0.0415560 * z,
                 0.0556434 * x - 0.2040259 * y + 1.0572252 * z);
}

static wr_vec3 blackbody_shifted_rgb(real temp, real g, real scale)
{
    real ref = wr_blackhole_planck(550e-9, 5800.0);
    if (!(ref > 0.0)) return wr_v3_zero();
    real X = 0.0, Y = 0.0, Z = 0.0;
    const int nb = 16;
    real dlam = (700e-9 - 400e-9) / nb;
    real ynorm = 0.0;
    for (int i = 0; i < nb; i++) {
        real lam = 400e-9 + (i + 0.5) * dlam;
        real cx, cy, cz;
        wr_cie_xyz(lam, &cx, &cy, &cz);
        ynorm += cy;
        real rad = wr_blackhole_planck(lam, g * temp) / ref;
        X += rad * cx;
        Y += rad * cy;
        Z += rad * cz;
    }
    real norm = scale / (ynorm > 0.0 ? ynorm : 1.0);
    wr_vec3 rgb = wr_xyz_to_srgb_linear(X * norm, Y * norm, Z * norm);
    return wr_v3(fmax(0.0, rgb.x), fmax(0.0, rgb.y), fmax(0.0, rgb.z));
}

typedef struct { wr_vec3 x, p; } ks_state;
typedef struct { real r, H; wr_vec3 l, grad_r; } ks_metric;
static ks_metric ks_eval(const wr_blackhole *bh, wr_vec3 x)
{
    real a=bh->spin*bh->mass, a2=a*a;
    real q=wr_v3_len2(x)-a2;
    real r2=0.5*(q+sqrt(q*q+4*a2*x.y*x.y));
    real r=sqrt(fmax(r2,1e-20)), D=r2+a2;
    wr_vec3 gr=wr_v3_scale(wr_v3(x.x*r2,x.y*D,x.z*r2),1.0/(r*(2*r2-q)));
    return (ks_metric){r,bh->mass*r*r2/(r2*r2+a2*x.y*x.y),
        wr_v3((r*x.x+a*x.z)/D,x.y/r,(r*x.z-a*x.x)/D),gr};
}
static ks_state ks_rhs(const wr_blackhole *bh, ks_state s)
{
    ks_metric m=ks_eval(bh,s.x);
    real a=bh->spin*bh->mass, r=m.r, r2=r*r, D=r2+a*a;
    real den=r2*r2+a*a*s.x.y*s.x.y;
    real L=1+wr_v3_dot(m.l,s.p);
    real grad[3];
    for(int j=0;j<3;j++) {
        real dr=wr_v3_get(m.grad_r,j), dy=j==1;
        real dH=m.H*(3*dr/r-(4*r*r2*dr+2*a*a*s.x.y*dy)/den);
        wr_vec3 dl=wr_v3((dr*s.x.x+r*(j==0)+a*(j==2)-2*r*dr*m.l.x)/D,
                         (dy-m.l.y*dr)/r,
                         (dr*s.x.z+r*(j==2)-a*(j==0)-2*r*dr*m.l.z)/D);
        grad[j]=dH*L*L+2*m.H*L*wr_v3_dot(dl,s.p);
    }
    return (ks_state){wr_v3_madd(s.p,m.l,-2*m.H*L),wr_v3(grad[0],grad[1],grad[2])};
}
static ks_state ks_add(ks_state s,ks_state k,real h)
{ return (ks_state){wr_v3_madd(s.x,k.x,h),wr_v3_madd(s.p,k.p,h)}; }
static ks_state ks_step_seed(const wr_blackhole *bh,ks_state s,real h,ks_state a)
{
    ks_state b=ks_rhs(bh,ks_add(s,a,h/2));
    ks_state c=ks_rhs(bh,ks_add(s,b,h/2)),d=ks_rhs(bh,ks_add(s,c,h));
    s=ks_add(s,a,h/6); s=ks_add(s,b,h/3); s=ks_add(s,c,h/3); return ks_add(s,d,h/6);
}
static ks_state ks_step(const wr_blackhole *bh,ks_state s,real h)
{ return ks_step_seed(bh,s,h,ks_rhs(bh,s)); }
/* Embedded error estimate via RK4 step doubling; Richardson correction. */
static ks_state ks_adaptive(const wr_blackhole *bh,ks_state s,real *h)
{
    ks_state seed=ks_rhs(bh,s);
    for(int i=0;i<16;i++) {
        ks_state full=ks_step_seed(bh,s,*h,seed);
        ks_state half_step=ks_step(bh,ks_step_seed(bh,s,*h/2,seed),*h/2);
        wr_vec3 dx=wr_v3_sub(half_step.x,full.x), dp=wr_v3_sub(half_step.p,full.p);
        real err=fmax(wr_v3_len(dx)/(bh->mass+wr_v3_len(half_step.x)),wr_v3_len(dp)/(1+wr_v3_len(half_step.p)))/15;
        if(isfinite(err) && err<WR_KERR_TOL)
            return (ks_state){wr_v3_madd(half_step.x,dx,1.0/15),wr_v3_madd(half_step.p,dp,1.0/15)};
        *h*=0.5;
    }
    return ks_step(bh,s,*h);
}
/* Dormand-Prince 5(4), opt-in: preserve the historical integrator by default. */
static ks_state ks_dp_trial(const wr_blackhole *bh,ks_state s,real h,ks_state k1, real *err){
    ks_state k2=ks_rhs(bh,ks_add(s,k1,h/5));
    ks_state k3=ks_rhs(bh,ks_add(ks_add(s,k1,h*3/40),k2,h*9/40));
    ks_state k4=ks_rhs(bh,ks_add(ks_add(ks_add(s,k1,h*44/45),k2,-h*56/15),k3,h*32/9));
    ks_state k5=ks_rhs(bh,ks_add(ks_add(ks_add(ks_add(s,k1,h*19372/6561),k2,-h*25360/2187),k3,h*64448/6561),k4,-h*212/729));
    ks_state k6=ks_rhs(bh,ks_add(ks_add(ks_add(ks_add(ks_add(s,k1,h*9017/3168),k2,-h*355/33),k3,h*46732/5247),k4,h*49/176),k5,-h*5103/18656));
    ks_state high=ks_add(ks_add(ks_add(ks_add(ks_add(s,k1,h*35/384),k3,h*500/1113),k4,h*125/192),k5,-h*2187/6784),k6,h*11/84);
    ks_state k7=ks_rhs(bh,high);
    ks_state low=ks_add(ks_add(ks_add(ks_add(ks_add(ks_add(s,k1,h*5179/57600),k3,h*7571/16695),k4,h*393/640),k5,-h*92097/339200),k6,h*187/2100),k7,h/40);
    *err=fmax(wr_v3_len(wr_v3_sub(high.x,low.x))/(bh->mass+wr_v3_len(high.x)),wr_v3_len(wr_v3_sub(high.p,low.p))/(1+wr_v3_len(high.p)));
    return high;
}
static ks_state ks_dp_adaptive(const wr_blackhole *bh,ks_state s,real *h){
    ks_state seed=ks_rhs(bh,s);
    for(int i=0;i<16;i++){real err;ks_state next=ks_dp_trial(bh,s,*h,seed,&err);if(isfinite(err)&&err<WR_KERR_TOL)return next;*h*=.5;}
    return ks_adaptive(bh,s,h);
}
static ks_state ks_launch(const wr_blackhole *bh,wr_vec3 x,wr_vec3 d)
{
    ks_metric m=ks_eval(bh,x);
    /* Static observer tetrad: spatial rest metric is I+2H/A ll^T. */
    real A=1-2*m.H, ld=wr_v3_dot(m.l,d);
    wr_vec3 v=wr_v3_madd(d,m.l,(sqrt(A)-1)*ld);
    real t=(-1/sqrt(A))-2*m.H*wr_v3_dot(m.l,v)/A;
    real f=2*m.H*(-t+wr_v3_dot(m.l,v));
    return (ks_state){x,wr_v3_scale(wr_v3_madd(v,m.l,f),1/sqrt(A))};
}
static real ks_shift(const wr_blackhole *bh,ks_state s,real observer)
{
    ks_metric m=ks_eval(bh,s.x);
    real a=bh->spin*bh->mass,r=m.r;
    real omega=sqrt(bh->mass)/(pow(r,1.5)+a*sqrt(bh->mass));
    wr_vec3 v=wr_v3(s.x.z*omega,0,-s.x.x*omega);
    real lv=wr_v3_dot(m.l,v);
    real norm=1-wr_v3_len2(v)-2*m.H*(lv-1)*(lv-1);
    if(norm<=0) return 0;
    real g=observer*sqrt(norm)/(1+wr_v3_dot(s.p,v));
    return g>0 && isfinite(g) ? g : 0;
}

static wr_vec3 trace_thermal(const wr_blackhole *bh,wr_vec3 pos,wr_vec3 vel,wr_vec3 sky){
    ks_metric m=ks_eval(bh,pos); if(m.H>=.5)return wr_v3_zero();
    ks_state ks=ks_launch(bh,pos,vel); real observer=1/sqrt(1-2*m.H);
    wr_vec3 acc_rgb=wr_v3_zero(); real trans=1,time=bh->time*bh->mass;
    real r=m.r,escape_r=fmax(bh->max_dist,r*1.15); int escaped=0;
    for(int i=0;i<(int)bh->max_steps;i++){
        if(r<=bh->horizon*1.005)break;
        if(r>escape_r && wr_v3_dot(pos,vel)>0){escaped=1;break;}
        real dist_h=fmax(r-bh->horizon,.02*bh->mass);
        real ds=clampd(bh->step_scale*fmin(r,dist_h*1.6),.002*bh->mass,2.5*bh->mass);
        if(r<bh->disk_outer*1.15 && r>bh->disk_inner*.9){real H=bh->thickness*r;if(fabs(pos.y)<6*H+fabs(vel.y)*ds)ds=fmin(ds,.45*H/fmax(fabs(vel.y),.08));}
        if(bh->ring_refine>0 && r<8*bh->mass)ds/=1+bh->ring_refine;
        wr_vec3 prev_pos=pos; ks_state prev_ks=ks;
        ks=ks_dp_adaptive(bh,ks,&ds);pos=ks.x;
        ks_metric end_metric=ks_eval(bh,pos);
        vel=wr_v3_madd(ks.p,end_metric.l,-2*end_metric.H*(1+wr_v3_dot(end_metric.l,ks.p)));
        ks_metric tm=ks_eval(bh,wr_v3_lerp(prev_ks.x,ks.x,.5));
        time+=ds*(-1-2*tm.H*(1+wr_v3_dot(tm.l,wr_v3_lerp(prev_ks.p,ks.p,.5))));r=end_metric.r;
        if(!isfinite(r)||!isfinite(wr_v3_len2(vel)))break;
        wr_vec3 mid=wr_v3_lerp(prev_pos,pos,.5);ks_state hit={mid,wr_v3_lerp(prev_ks.p,ks.p,.5)};
        real rr=ks_eval(bh,mid).r,H=bh->thickness*rr;
        if(rr>bh->disk_inner && rr<bh->disk_outer && fabs(mid.y)<5*H){
                real z=mid.y/H;
                real phi=atan2(mid.z,mid.x);
                real R=rr/bh->mass, q=log(rr/bh->disk_inner);
                real omega=1/(bh->mass*(pow(R,1.5)+bh->spin));
                real twist=phi+5.0*q+bh->turbulence*omega*time;
                real ct=cos(twist),st=sin(twist);
                real warp=fbm3(R*0.45,ct*3,st*3,3);
                real lane=fbm3(R*3.5+3*warp,ct*2,st*2,4);
                real wisps=fbm3(R*11+5*warp,ct*5,st*5,3);
                real streak=clampd(0.15+1.35*lane+0.55*wisps,0.08,1.35);
                if(bh->filaments>0) {
                    real f=fbm3(R*16+8*warp,ct*9,st*9+z*.3,4);
                    streak*=exp(bh->filaments*(f-.5)*3);
                }
                if(bh->hotspot>0) {real da=phi+omega*time; real dr=(R-8)/1.2; streak+=bh->hotspot*exp(-.5*dr*dr+8*(cos(da)-1));}
                real density=0, temp=0;
                {
                    real taper=1-smoothstepd(0.82,1,(rr-bh->disk_inner)/(bh->disk_outer-bh->disk_inner));
                    real column=bh->optical_depth*pow(rr/bh->disk_inner,-0.75)*taper;
                    density=1.2*column*exp(-0.5*z*z)/sqrt(2*WR_PI)*(0.65+0.70*streak);
                    temp=nt_temperature(bh,rr);
                }
                /* Artistic, axis-aligned orbital bands in the emitting volume.
                 * Log-radius spacing and weak azimuthal warp keep the bands
                 * continuous through all gravitationally lensed images. */
                if(bh->cinematic_bands>0) {
                    real b=bh->cinematic_bands;
                    real phase=0.45*sin(3*phi+4*q)+0.25*sin(7*phi-9*q);
                    real lane1=0.5+0.5*cos(62*q+phase);
                    real lane2=0.5+0.5*cos(139*q+1.6*phase);
                    real lane3=0.5+0.5*cos(253*q-0.8*phase);
                    real ridges=0.52*lane1*lane1+0.32*lane2*lane2+0.16*lane3;
                    if (bh->cinematic_streams>0) {
                        /* Anisotropic noise in a co-rotating, periodic azimuthal embedding. */
                        real warp2=fbm3(7*q,2*ct,2*st,3);
                        real u=48*q+5*warp2;
                        real coarse=fbm3(u,1.8*ct,1.8*st,3);
                        real fine=value_noise3(2.7*u+11,4*ct,4*st);
                        real stream=smoothstepd(.18,.67,.78*coarse+.22*fine);
                        ridges+=(stream-ridges)*bh->cinematic_streams;
                    }
                    density*=1-b+b*(0.25+1.9*ridges);
                    real outer=bh->disk_temp*0.76*pow(rr/bh->disk_inner,-0.07);
                    real gate=smoothstepd(0.03,0.28,q);
                    temp+=b*gate*fmax(0,outer-temp);
                    temp*=1-b*0.22+b*0.36*ridges;
                    if (bh->cinematic_streams>0)
                        temp*=1+bh->cinematic_streams*0.09*gate*ridges;
                }
                if(bh->cinematic_atmosphere>0) {
                    real taper=1-smoothstepd(.82,1,(rr-bh->disk_inner)/(bh->disk_outer-bh->disk_inner));
                    real layer=bh->cinematic_atmosphere*.12*bh->optical_depth*pow(rr/bh->disk_inner,-.75)*taper*exp(-z*z/8);
                    density+=layer;
                    temp*=1-.10*layer/fmax(density,1e-30);
                }
                if(bh->corona>0) {
                    density+=bh->corona*exp(-z*z/12)*pow(rr/bh->disk_inner,-1.5);
                    temp*=1+bh->corona*(1-exp(-z*z/4));
                }

            real g=ks_shift(bh,hit,observer);
            real opacity=g>0?-expm1(-density*ds*observer/(g*H*1.2)):0;
            if(g>0 && opacity>0){g=pow(g,bh->doppler);real emission=bh->disk_intensity;
                if(bh->cinematic_grazing>0){real mu=fabs(vel.y)/fmax(wr_v3_len(vel),1e-30);emission*=1+bh->cinematic_grazing*exp(-mu*mu/.0225);}
                temp*=pow(.85+.30*streak,.25)*bh->color_factor;emission/=pow(bh->color_factor,4);
                acc_rgb=wr_v3_madd(acc_rgb,blackbody_shifted_rgb(temp,g,emission),trans*opacity);trans*=1-opacity;if(trans<1e-3)break;
            }
        }
    }
    if(escaped && trans>1e-3)acc_rgb=wr_v3_madd(acc_rgb,sky,trans);
    return acc_rgb;
}
static inline uint64_t splitmix(uint64_t *s)
{
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline real rnd(uint64_t *s) { return (real)(splitmix(s) >> 11) * (1.0 / 9007199254740992.0); }

static wr_vec3 thermal_pixel_range(GLOBAL const real *p,int w,int h,int spp,size_t idx,int start){
    wr_blackhole bh; bh.mass=p[0];
bh.spin=p[1];
bh.horizon=p[2];
bh.disk_inner=p[3];
bh.disk_outer=p[4];
bh.disk_temp=p[5];
bh.disk_intensity=p[6];
bh.doppler=p[7];
bh.max_dist=p[8];
bh.step_scale=p[9];
bh.max_steps=p[10];
bh.optical_depth=p[11];
bh.color_factor=p[12];
bh.nt_peak=p[13];
bh.time=p[14];
bh.turbulence=p[15];
bh.filaments=p[16];
bh.corona=p[17];
bh.ring_refine=p[18];
bh.cinematic_atmosphere=p[19];
bh.cinematic_grazing=p[20];
bh.cinematic_streams=p[21];
bh.cinematic_bands=p[22];
bh.thickness=p[23];
bh.hotspot=p[24];

    bh.nt_table=p+25;
    GLOBAL const real *c=p+25+512;
    wr_vec3 pos=wr_v3(c[0],c[1],c[2]), forward=wr_v3(c[3],c[4],c[5]), right=wr_v3(c[6],c[7],c[8]), up=wr_v3(c[9],c[10],c[11]),sky=wr_v3(c[14],c[15],c[16]);
    int x=(int)(idx%(size_t)w), y=(int)(idx/(size_t)w);
    uint64_t st=0x1234567ULL ^ ((uint64_t)idx+1)*0xD1B54A32D192ED03ULL;(void)splitmix(&st);st=splitmix(&st);
    real shiftx=rnd(&st),shifty=rnd(&st);wr_vec3 acc=wr_v3_zero();
    for(int k=start;k<start+spp;k++){real jx=fmod(shiftx+(k+.5)*.7548776662466927,1.),jy=fmod(shifty+(k+.5)*.5698402909980532,1.);
        real sx=2*((x+jx)/w)-1,sy=1-2*((y+jy)/h);
        wr_vec3 dir=wr_v3_normalize(wr_v3_madd(wr_v3_madd(forward,right,sx*c[12]),up,sy*c[13]));
        wr_vec3 v=trace_thermal(&bh,pos,dir,sky);if(isfinite(v.x)&&isfinite(v.y)&&isfinite(v.z))acc=wr_v3_add(acc,v);
    }return wr_v3_scale(acc,1./spp);
}
static wr_vec3 thermal_pixel(GLOBAL const real *p,int w,int h,int spp,size_t idx){return thermal_pixel_range(p,w,h,spp,idx,0);}
#ifdef __OPENCL_C_VERSION__
KERNEL void kerr_render(GLOBAL const real *p,GLOBAL real *out,int w,int h,int spp,ulong offset,int start){size_t local_idx=get_global_id(0),idx=local_idx+offset; if(idx>=(size_t)w*h)return;wr_vec3 v=thermal_pixel_range(p,w,h,spp,idx,start);out[3*local_idx]=v.x;out[3*local_idx+1]=v.y;out[3*local_idx+2]=v.z;}
#endif
