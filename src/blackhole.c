#include "wr_phase11.h"
#include "wr_grscience.h"
#include <math.h>
#include <stdint.h>
#include <string.h>
#include "wr_blackhole.h"
#include "wr_optics.h"
#include "wr_render.h"

static double clampd(double x, double lo, double hi)
{
    return x < lo ? lo : (x > hi ? hi : x);
}

static double smoothstepd(double e0, double e1, double x)
{
    double t = clampd((x - e0) / (e1 - e0), 0.0, 1.0);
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

static double hash3(int ix, int iy, int iz)
{
    uint64_t h = (uint64_t)(uint32_t)ix * UINT64_C(0x9e3779b185ebca87)
               ^ (uint64_t)(uint32_t)iy * UINT64_C(0xc2b2ae3d27d4eb4f)
               ^ (uint64_t)(uint32_t)iz * UINT64_C(0x165667b19e3779f9);
    return (double)(hash_u64(h) >> 11) * (1.0 / 9007199254740992.0);
}

static double value_noise3(double x, double y, double z)
{
    int ix = (int)floor(x);
    int iy = (int)floor(y);
    int iz = (int)floor(z);
    double fx = x - ix;
    double fy = y - iy;
    double fz = z - iz;
    double ux = fx * fx * (3.0 - 2.0 * fx);
    double uy = fy * fy * (3.0 - 2.0 * fy);
    double uz = fz * fz * (3.0 - 2.0 * fz);
    double c000 = hash3(ix,     iy,     iz);
    double c100 = hash3(ix + 1, iy,     iz);
    double c010 = hash3(ix,     iy + 1, iz);
    double c110 = hash3(ix + 1, iy + 1, iz);
    double c001 = hash3(ix,     iy,     iz + 1);
    double c101 = hash3(ix + 1, iy,     iz + 1);
    double c011 = hash3(ix,     iy + 1, iz + 1);
    double c111 = hash3(ix + 1, iy + 1, iz + 1);
    double c00 = c000 + (c100 - c000) * ux;
    double c10 = c010 + (c110 - c010) * ux;
    double c01 = c001 + (c101 - c001) * ux;
    double c11 = c011 + (c111 - c011) * ux;
    double c0 = c00 + (c10 - c00) * uy;
    double c1 = c01 + (c11 - c01) * uy;
    return c0 + (c1 - c0) * uz;
}

static double fbm3(double x, double y, double z, int octaves)
{
    double sum = 0.0;
    double amp = 0.5;
    double freq = 1.0;
    for (int i = 0; i < octaves; i++) {
        sum += amp * value_noise3(x * freq, y * freq, z * freq);
        freq *= 2.03;
        amp *= 0.5;
    }
    return sum;
}

double wr_blackhole_horizon(double mass, double spin)
{
    double a = clampd(fabs(spin), 0.0, 0.999);
    return mass * (1.0 + sqrt(1.0 - a * a));
}

double wr_blackhole_isco(double mass, double spin)
{
    double a = clampd(fabs(spin), 0.0, 0.999);
    double one_minus = cbrt(1.0 - a * a);
    double z1 = 1.0 + one_minus * (cbrt(1.0 + a) + cbrt(1.0 - a));
    double z2 = sqrt(3.0 * a * a + z1 * z1);
    double s = spin >= 0.0 ? -1.0 : 1.0;
    return mass * (3.0 + z2 + s * sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2)));
}

/* Page-Thorne flux in G=M=c=1, with Mdot/(4 pi) factored out.
 * E-Omega L = sqrt(D)/(1+a/r^1.5). Analytic L derivative. */
static double nt_integrand(double r,double a) {
    double x=sqrt(r), D=1-3/r+2*a/(r*x);
    double N=x-2*a/r+a*a/(r*x);
    double Np=.5/x+2*a/(r*r)-1.5*a*a/(r*r*x);
    double Dp=3/(r*r)-3*a/(r*r*x);
    return (Np-.5*N*Dp/D)/(1+a/(r*x));
}
static double nt_factor(double r,double a) {
    double x=sqrt(r),D=1-3/r+2*a/(r*x);
    return 1.5/(r*r*r*x*D);
}
double wr_nt_flux(double r,double a,double inner) {
    if(!isfinite(r)||!isfinite(a)||fabs(a)>=1||inner<wr_blackhole_isco(1,a)*(1-1e-10)||r<=inner) return 0;
    double h=log(r/inner)/256, sum=0;
    for(int j=0;j<=256;j++) { double x=inner*exp(j*h); sum+=(j==0||j==256?1:j%2?4:2)*x*nt_integrand(x,a); }
    return fmax(0,nt_factor(r,a)*sum*h/3);
}
static double nt_temperature(const wr_blackhole *bh,double r) {
    double q=511*log(r/bh->disk_inner)/log(bh->disk_outer/bh->disk_inner);
    int i=(int)clampd(q,0,510); double f=clampd(q-i,0,1);
    return bh->disk_temp*pow(fmax(0,((1-f)*bh->nt_table[i]+f*bh->nt_table[i+1])/bh->nt_peak),.25);
}
void wr_blackhole_default(wr_blackhole *bh)
{
    memset(bh, 0, sizeof *bh);
    bh->center = wr_v3_zero();
    bh->axis = wr_v3(0.0, 1.0, 0.0);
    bh->mass = 1.0;
    bh->spin = 0.9;
    bh->disk_inner = -1.0;
    bh->disk_outer = 18.0;
    bh->disk_temp = 6200.0;
    bh->disk_intensity = 3.2;
    bh->doppler = 0.55;
    bh->max_dist = 140.0;
    bh->step_scale = 0.045;
    bh->max_steps = 4000;
    bh->starfield = 1;
    bh->optical_depth = 3;
    bh->color_factor = 1;
    bh->plasma_index=3;
    wr_blackhole_prepare(bh);
}

int wr_blackhole_prepare(wr_blackhole *bh)
{
    if (!bh || !(bh->mass > 0.0) || !isfinite(bh->mass)) return 0;
    if (!isfinite(bh->spin) || fabs(bh->spin) >= 0.9995) return 0;
    double al = wr_v3_len(bh->axis);
    if (!(al > 1e-12) || !isfinite(al)) return 0;
    bh->axis = wr_v3_scale(bh->axis, 1.0 / al);
    wr_vec3 ref = fabs(bh->axis.y) < 0.99 ? wr_v3(0.0, 1.0, 0.0) : wr_v3(0.0, 0.0, 1.0);
    bh->basis_u = wr_v3_normalize(wr_v3_cross(bh->axis, ref));
    bh->basis_v = wr_v3_cross(bh->basis_u, bh->axis);
    bh->horizon = wr_blackhole_horizon(bh->mass, bh->spin);
    bh->isco = wr_blackhole_isco(bh->mass, bh->spin);
    if (bh->disk_inner <= 0.0) bh->disk_inner = bh->isco;
    if (bh->disk_outer <= 0.0) bh->disk_outer = 18.0 * bh->mass;
    if (bh->disk_inner < bh->horizon * 1.02) bh->disk_inner = bh->horizon * 1.02;
    if (bh->disk_outer <= bh->disk_inner) return 0;
    if (bh->physical_disk && (!bh->relativistic || !(bh->thickness > 0) || bh->disk_inner < bh->isco*(1-1e-10) || !(bh->optical_depth > 0) || !isfinite(bh->optical_depth) || !(bh->color_factor >= 1 && bh->color_factor <= 3))) return 0;
    if (!(bh->disk_temp > 0.0) || !isfinite(bh->disk_temp)) return 0;
    if (bh->disk_intensity < 0.0 || !isfinite(bh->disk_intensity)) return 0;
    if (bh->doppler < 0.0 || bh->doppler > 1.0 || !isfinite(bh->doppler)) return 0;
    if (!(bh->max_dist > bh->disk_outer) || !isfinite(bh->max_dist)) bh->max_dist = fmax(120.0 * bh->mass, bh->disk_outer * 4.0);
    if (!(bh->step_scale > 0.0) || !isfinite(bh->step_scale)) bh->step_scale = 0.045;
    if (bh->max_steps < 64) bh->max_steps = 4000;
    if (!isfinite(bh->time)||!isfinite(bh->turbulence)||bh->turbulence<0||bh->turbulence>1||!isfinite(bh->synchrotron)||bh->synchrotron<0||!isfinite(bh->plasma_tau)||bh->plasma_tau<0||!isfinite(bh->plasma_index)||bh->plasma_index<2||bh->plasma_index>5||!isfinite(bh->faraday)) return 0;
    if((bh->nt_disk||bh->turbulence||bh->synchrotron||bh->plasma_tau||bh->faraday)&&!bh->physical_disk) return 0;
    if(!isfinite(bh->cinematic_atmosphere)||bh->cinematic_atmosphere<0||bh->cinematic_atmosphere>1||!isfinite(bh->cinematic_grazing)||bh->cinematic_grazing<0||bh->cinematic_grazing>4) return 0;
    if(!isfinite(bh->cinematic_streams)||bh->cinematic_streams<0||bh->cinematic_streams>1) return 0;
    if(!isfinite(bh->cinematic_bands)||bh->cinematic_bands<0||bh->cinematic_bands>1) return 0;
    if(!isfinite(bh->filaments)||bh->filaments<0||bh->filaments>3||!isfinite(bh->corona)||bh->corona<0||bh->corona>2||!isfinite(bh->ring_refine)||bh->ring_refine<0||bh->ring_refine>8||!isfinite(bh->galaxy)||bh->galaxy<0||bh->galaxy>1) return 0;
    if(bh->nt_disk) {
        double lo=bh->disk_inner/bh->mass, hi=bh->disk_outer/bh->mass;
        bh->nt_peak=0; double integral=0, prev=lo;
        for(int i=0;i<512;i++) {
            double r=lo*exp(log(hi/lo)*i/511.0);
            integral+=(r-prev)/6*(nt_integrand(prev,bh->spin)+4*nt_integrand((prev+r)/2,bh->spin)+nt_integrand(r,bh->spin));
            bh->nt_table[i]=fmax(0,nt_factor(r,bh->spin)*integral);
            bh->nt_peak=fmax(bh->nt_peak,bh->nt_table[i]); prev=r;
        }
        if(!(bh->nt_peak>0)) return 0;
    }
    return 1;
}

/* Newtonian zero-torque thermal profile, normalized at peak flux. */
double wr_blackhole_disk_temperature(double radius, double inner, double peak)
{
    if (!(radius > inner && inner > 0 && peak > 0)) return 0;
    double q=inner/radius, p=36.0/49.0;
    return peak*pow(q*q*q*(1-sqrt(q))/(p*p*p*(1-sqrt(p))),0.25);
}

double wr_blackhole_planck(double lambda, double temp)
{
    if (!(lambda > 0) || !(temp > 1.0)) return 0.0;
    const double h_planck = 6.62607015e-34;
    const double k_boltz = 1.380649e-23;
    const double c1 = 2.0 * h_planck * WR_C0 * WR_C0;
    const double c2 = (h_planck * WR_C0) / k_boltz;
    double x = c2 / (lambda * temp);
    if (x > 700.0) return 0.0;
    double l2 = lambda * lambda;
    double l5 = l2 * l2 * lambda;
    return (c1 / l5) / expm1(x);
}

static wr_vec3 to_local(const wr_blackhole *bh, wr_vec3 v)
{
    return wr_v3(wr_v3_dot(v, bh->basis_u), wr_v3_dot(v, bh->axis), wr_v3_dot(v, bh->basis_v));
}

static wr_vec3 to_world_dir(const wr_blackhole *bh, wr_vec3 v)
{
    return wr_v3_add(
        wr_v3_add(wr_v3_scale(bh->basis_u, v.x), wr_v3_scale(bh->axis, v.y)),
        wr_v3_scale(bh->basis_v, v.z)
    );
}

static wr_vec3 geodesic_accel(const wr_blackhole *bh, wr_vec3 pos, wr_vec3 vel, double h2)
{
    double r2 = wr_v3_len2(pos);
    double r = sqrt(r2);
    double r5 = r2 * r2 * r;
    wr_vec3 a = wr_v3_scale(pos, -3.0 * bh->mass * h2 / r5);
    if (bh->spin != 0.0) {
        double r3 = r2 * r;
        double coeff = -2.0 * bh->spin * bh->mass * bh->mass / r3;
        wr_vec3 dipole = wr_v3(
            3.0 * pos.y * pos.x / r2,
            3.0 * pos.y * pos.y / r2 - 1.0,
            3.0 * pos.y * pos.z / r2
        );
        wr_vec3 lt = wr_v3_scale(wr_v3_cross(vel, dipole), coeff);
        a = wr_v3_add(a, lt);
    }
    return a;
}

static void rk4_step(const wr_blackhole *bh, wr_vec3 *pos, wr_vec3 *vel, double h2, double ds)
{
    wr_vec3 p1 = *pos;
    wr_vec3 v1 = *vel;
    wr_vec3 a1 = geodesic_accel(bh, p1, v1, h2);

    wr_vec3 p2 = wr_v3_madd(p1, v1, 0.5 * ds);
    wr_vec3 v2 = wr_v3_madd(v1, a1, 0.5 * ds);
    wr_vec3 a2 = geodesic_accel(bh, p2, v2, h2);

    wr_vec3 p3 = wr_v3_madd(p1, v2, 0.5 * ds);
    wr_vec3 v3 = wr_v3_madd(v1, a2, 0.5 * ds);
    wr_vec3 a3 = geodesic_accel(bh, p3, v3, h2);

    wr_vec3 p4 = wr_v3_madd(p1, v3, ds);
    wr_vec3 v4 = wr_v3_madd(v1, a3, ds);
    wr_vec3 a4 = geodesic_accel(bh, p4, v4, h2);

    wr_vec3 dp = wr_v3_scale(wr_v3_add(wr_v3_add(v1, v4), wr_v3_scale(wr_v3_add(v2, v3), 2.0)), ds / 6.0);
    wr_vec3 dv = wr_v3_scale(wr_v3_add(wr_v3_add(a1, a4), wr_v3_scale(wr_v3_add(a2, a3), 2.0)), ds / 6.0);
    *pos = wr_v3_add(*pos, dp);
    *vel = wr_v3_add(*vel, dv);
}

static void disk_properties(const wr_blackhole *bh, wr_vec3 p, wr_vec3 dir, double *temp_out, double *alpha_out, double *g_out)
{
    double r = sqrt(p.x * p.x + p.z * p.z);
    if (r < bh->disk_inner || r > bh->disk_outer) {
        *temp_out = 0.0;
        *alpha_out = 0.0;
        *g_out = 1.0;
        return;
    }

    double u_r = (r - bh->disk_inner) / (bh->disk_outer - bh->disk_inner);
    double inner_fade = smoothstepd(0.0, 0.06, u_r);
    double outer_fade = 1.0 - smoothstepd(0.55, 1.0, u_r);

    double phi = atan2(p.z, p.x);
    double spiral = phi + 2.8 * log(r / bh->disk_inner + 0.15);
    double rings = 0.5 + 0.5 * sin(r * (2.2 / bh->mass) + 1.4 * fbm3(cos(spiral) * 2.5, sin(spiral) * 2.5, r * 0.4, 3));
    double turb = fbm3(cos(spiral) * 3.0 + r * 0.25, sin(spiral) * 3.0 - r * 0.25, r * 0.35, 4);
    double fine = fbm3(cos(spiral * 2.0) * 6.0, sin(spiral * 2.0) * 6.0, r * 0.9, 3);
    double structure = clampd(0.35 + 0.65 * (0.55 * turb + 0.25 * rings + 0.20 * fine), 0.08, 1.4);

    double ratio = bh->disk_inner / r;
    double nt = pow(ratio, 0.75) * pow(fmax(1.0 - sqrt(ratio) * 0.92, 0.02), 0.25) / 0.488;
    double temp = bh->disk_temp * clampd(nt, 0.12, 1.35) * (0.78 + 0.42 * structure);

    double density = inner_fade * outer_fade * clampd(0.28 + 0.85 * structure, 0.0, 1.0);
    double alpha = clampd(density * 0.82, 0.0, 0.96);

    double mr = bh->mass / r;
    double v_orb = sqrt(mr) / (1.0 + bh->spin * mr * sqrt(mr));
    v_orb = clampd(v_orb, 0.0, 0.88);
    double v_eff = v_orb * bh->doppler;

    wr_vec3 tan_dir = wr_v3_normalize(wr_v3(p.z, 0.0, -p.x));
    wr_vec3 to_obs = wr_v3_neg(wr_v3_normalize(dir));
    double cos_psi = wr_v3_dot(tan_dir, to_obs);
    double g_doppler = sqrt(fmax(1.0 - v_eff * v_eff, 1e-4)) / fmax(1.0 - v_eff * cos_psi, 0.12);
    double g_grav = sqrt(fmax(1.0 - bh->horizon / r, 0.02));
    double g = clampd(g_grav * g_doppler, 0.18, 2.8);

    *temp_out = temp;
    *alpha_out = alpha;
    *g_out = g;
}

static wr_vec3 blackbody_shifted_rgb(double temp, double g, double scale)
{
    double ref = wr_blackhole_planck(550e-9, 5800.0);
    if (!(ref > 0.0)) return wr_v3_zero();
    double X = 0.0, Y = 0.0, Z = 0.0;
    const int nb = 16;
    double dlam = (700e-9 - 400e-9) / nb;
    double ynorm = 0.0;
    for (int i = 0; i < nb; i++) {
        double lam = 400e-9 + (i + 0.5) * dlam;
        double cx, cy, cz;
        wr_cie_xyz(lam, &cx, &cy, &cz);
        ynorm += cy;
        double rad = wr_blackhole_planck(lam, g * temp) / ref;
        X += rad * cx;
        Y += rad * cy;
        Z += rad * cz;
    }
    double norm = scale / (ynorm > 0.0 ? ynorm : 1.0);
    wr_vec3 rgb = wr_xyz_to_srgb_linear(X * norm, Y * norm, Z * norm);
    return wr_v3(fmax(0.0, rgb.x), fmax(0.0, rgb.y), fmax(0.0, rgb.z));
}

static wr_vec3 procedural_starfield(wr_vec3 dir)
{
    wr_vec3 d = wr_v3_normalize(dir);
    double gal_lat = d.y * 0.85 + d.x * 0.42 - d.z * 0.31;
    double band = exp(-gal_lat * gal_lat * 14.0);
    double neb = fbm3(d.x * 5.0 + 3.1, d.y * 5.0 - 1.7, d.z * 5.0 + 2.4, 4);
    double dust = fbm3(d.x * 11.0 - 4.2, d.y * 11.0 + 2.3, d.z * 11.0 - 1.1, 3);
    double mw = band * fmax(0.0, neb - 0.32) * (0.4 + 0.6 * dust) * 0.14;
    wr_vec3 col = wr_v3(mw * 0.85, mw * 0.90, mw * 1.15);

    double u = atan2(d.z, d.x) / WR_TWO_PI + 0.5;
    double v = asin(clampd(d.y, -1.0, 1.0)) / WR_PI + 0.5;
    double grids[2] = { 180.0, 360.0 };
    double probs[2] = { 0.988, 0.992 };
    double gains[2] = { 3.5, 1.6 };
    for (int layer = 0; layer < 2; layer++) {
        double g = grids[layer];
        double cos_lat = fmax(0.15, sqrt(fmax(0.0, 1.0 - d.y * d.y)));
        double gx = u * g * 2.0 * cos_lat;
        double gy = v * g;
        int ix = (int)floor(gx);
        int iy = (int)floor(gy);
        double h = hash3(ix, iy, layer * 97 + 13);
        if (h > probs[layer]) {
            double sx = ix + 0.15 + 0.7 * hash3(ix, iy, layer * 97 + 29);
            double sy = iy + 0.15 + 0.7 * hash3(ix, iy, layer * 97 + 53);
            double dx = gx - sx;
            double dy = gy - sy;
            double dist2 = dx * dx + dy * dy;
            double core = exp(-dist2 * 45.0);
            double mag = (h - probs[layer]) / (1.0 - probs[layer]);
            double bright = gains[layer] * (0.25 + 0.75 * mag * mag) * core;
            double tint = hash3(ix, iy, layer * 97 + 71);
            wr_vec3 scol = tint < 0.33
                ? wr_v3(0.75, 0.86, 1.0)
                : (tint < 0.68 ? wr_v3(1.0, 0.97, 0.92) : wr_v3(1.0, 0.80, 0.60));
            col = wr_v3_madd(col, scol, bright);
        }
    }
    return col;
}

/* Outgoing Cartesian Kerr-Schild coordinates, signature (-+++).
 * Past-directed photons have p_t=+1.  No polar-axis coordinate singularity. */
typedef struct { wr_vec3 x, p; } ks_state;
typedef struct { double r, H; wr_vec3 l, grad_r; } ks_metric;
static ks_metric ks_eval(const wr_blackhole *bh, wr_vec3 x)
{
    double a=bh->spin*bh->mass, a2=a*a;
    double q=wr_v3_len2(x)-a2;
    double r2=0.5*(q+sqrt(q*q+4*a2*x.y*x.y));
    double r=sqrt(fmax(r2,1e-20)), D=r2+a2;
    wr_vec3 gr=wr_v3_scale(wr_v3(x.x*r2,x.y*D,x.z*r2),1.0/(r*(2*r2-q)));
    return (ks_metric){r,bh->mass*r*r2/(r2*r2+a2*x.y*x.y),
        wr_v3((r*x.x+a*x.z)/D,x.y/r,(r*x.z-a*x.x)/D),gr};
}
static ks_state ks_rhs(const wr_blackhole *bh, ks_state s)
{
    ks_metric m=ks_eval(bh,s.x);
    double a=bh->spin*bh->mass, r=m.r, r2=r*r, D=r2+a*a;
    double den=r2*r2+a*a*s.x.y*s.x.y;
    double L=1+wr_v3_dot(m.l,s.p);
    double grad[3];
    for(int j=0;j<3;j++) {
        double dr=wr_v3_get(m.grad_r,j), dy=j==1;
        double dH=m.H*(3*dr/r-(4*r*r2*dr+2*a*a*s.x.y*dy)/den);
        wr_vec3 dl=wr_v3((dr*s.x.x+r*(j==0)+a*(j==2)-2*r*dr*m.l.x)/D,
                         (dy-m.l.y*dr)/r,
                         (dr*s.x.z+r*(j==2)-a*(j==0)-2*r*dr*m.l.z)/D);
        grad[j]=dH*L*L+2*m.H*L*wr_v3_dot(dl,s.p);
    }
    return (ks_state){wr_v3_madd(s.p,m.l,-2*m.H*L),wr_v3(grad[0],grad[1],grad[2])};
}
static ks_state ks_add(ks_state s,ks_state k,double h)
{ return (ks_state){wr_v3_madd(s.x,k.x,h),wr_v3_madd(s.p,k.p,h)}; }
static ks_state ks_step_seed(const wr_blackhole *bh,ks_state s,double h,ks_state a)
{
    ks_state b=ks_rhs(bh,ks_add(s,a,h/2));
    ks_state c=ks_rhs(bh,ks_add(s,b,h/2)),d=ks_rhs(bh,ks_add(s,c,h));
    s=ks_add(s,a,h/6); s=ks_add(s,b,h/3); s=ks_add(s,c,h/3); return ks_add(s,d,h/6);
}
static ks_state ks_step(const wr_blackhole *bh,ks_state s,double h)
{ return ks_step_seed(bh,s,h,ks_rhs(bh,s)); }
/* Embedded error estimate via RK4 step doubling; Richardson correction. */
static ks_state ks_adaptive(const wr_blackhole *bh,ks_state s,double *h)
{
    ks_state seed=ks_rhs(bh,s);
    for(int i=0;i<16;i++) {
        ks_state full=ks_step_seed(bh,s,*h,seed);
        ks_state half=ks_step(bh,ks_step_seed(bh,s,*h/2,seed),*h/2);
        wr_vec3 dx=wr_v3_sub(half.x,full.x), dp=wr_v3_sub(half.p,full.p);
        double err=fmax(wr_v3_len(dx)/(bh->mass+wr_v3_len(half.x)),wr_v3_len(dp)/(1+wr_v3_len(half.p)))/15;
        if(isfinite(err) && err<2e-9)
            return (ks_state){wr_v3_madd(half.x,dx,1.0/15),wr_v3_madd(half.p,dp,1.0/15)};
        *h*=0.5;
    }
    return ks_step(bh,s,*h);
}
/* Dormand-Prince 5(4), opt-in: preserve the historical integrator by default. */
static ks_state ks_dp_trial(const wr_blackhole *bh,ks_state s,double h,ks_state k1, double *err){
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
static ks_state ks_dp_adaptive(const wr_blackhole *bh,ks_state s,double *h){
    ks_state seed=ks_rhs(bh,s);
    for(int i=0;i<16;i++){double err;ks_state next=ks_dp_trial(bh,s,*h,seed,&err);if(isfinite(err)&&err<2e-9)return next;*h*=.5;}
    return ks_adaptive(bh,s,h);
}
static ks_state ks_launch(const wr_blackhole *bh,wr_vec3 x,wr_vec3 d)
{
    ks_metric m=ks_eval(bh,x);
    /* Static observer tetrad: spatial rest metric is I+2H/A ll^T. */
    double A=1-2*m.H, ld=wr_v3_dot(m.l,d);
    wr_vec3 v=wr_v3_madd(d,m.l,(sqrt(A)-1)*ld);
    double t=(-1/sqrt(A))-2*m.H*wr_v3_dot(m.l,v)/A;
    double f=2*m.H*(-t+wr_v3_dot(m.l,v));
    return (ks_state){x,wr_v3_scale(wr_v3_madd(v,m.l,f),1/sqrt(A))};
}
static double ks_shift(const wr_blackhole *bh,ks_state s,double observer)
{
    ks_metric m=ks_eval(bh,s.x);
    double a=bh->spin*bh->mass,r=m.r;
    double omega=sqrt(bh->mass)/(pow(r,1.5)+a*sqrt(bh->mass));
    wr_vec3 v=wr_v3(s.x.z*omega,0,-s.x.x*omega);
    double lv=wr_v3_dot(m.l,v);
    double norm=1-wr_v3_len2(v)-2*m.H*(lv-1)*(lv-1);
    if(norm<=0) return 0;
    double g=observer*sqrt(norm)/(1+wr_v3_dot(s.p,v));
    return g>0 && isfinite(g) ? g : 0;
}

static void trace_core(const wr_blackhole *bh, wr_ray ray, wr_vec3 sky, double lambda, wr_vec3 *out_rgb, double *out_spec, wr_geodesic_info *info, wr_stokes *pol, const double *wavelengths, int count, double *spectra)
{
    double spectral_trans[128];
    if(count) for(int k=0;k<count;k++){spectra[k]=0; spectral_trans[k]=1;}
    wr_vec3 pos = to_local(bh, wr_v3_sub(ray.o, bh->center));
    wr_vec3 vel = wr_v3_normalize(to_local(bh, ray.d));
    wr_vec3 h_vec = wr_v3_cross(pos, vel);
    double h2 = wr_v3_len2(h_vec);
    ks_state ks = {pos,vel};
    double observer=1, observer_ratio=1;
    if(bh->relativistic && wr_v3_len2(bh->observer_beta)>0) { wr_vec3 d; if(!wr_observer_aberration(vel,to_local(bh,bh->observer_beta),&d,&observer_ratio)) return; vel=d; }
    if(bh->relativistic) { ks_metric m=ks_eval(bh,pos); if(m.H>=0.5) { if(info) memset(info,0,sizeof *info); return; } ks=ks_launch(bh,pos,vel); observer=observer_ratio/sqrt(1-2*m.H); }

    wr_vec3 acc_rgb = wr_v3_zero();
    double acc_spec = 0.0;
    double band_X=0,band_Y=0,band_Z=0;
    double bands[16], cx[16], cy[16], cz[16];
    for(int k=0;k<16;k++) { bands[k]=1; if(lambda<=0) wr_cie_xyz(400e-9+(k+.5)*300e-9/16,&cx[k],&cy[k],&cz[k]); }
    int band_mode=lambda<=0 && bh->relativistic && bh->thickness>0 && (bh->synchrotron>0 || bh->plasma_tau>0);
    double trans = 1.0, time=bh->time*bh->mass, rotation=0;
    double screen[2][4]={{0}}, screen_ok=0;
    if(pol && bh->relativistic){wr_vec3 u,v;wr_v3_basis(ray.d,&u,&v);wr_vec3 dirs[2]={to_local(bh,u),to_local(bh,v)};ks_metric m=ks_eval(bh,pos);double A=1-2*m.H;for(int j=0;j<2;j++){wr_vec3 d=wr_v3_madd(dirs[j],m.l,(sqrt(A)-1)*wr_v3_dot(m.l,dirs[j]));screen[j][0]=-2*m.H*wr_v3_dot(m.l,d)/A;screen[j][1]=d.x;screen[j][2]=d.y;screen[j][3]=d.z;}screen_ok=1;}

    int captured = 0;
    int escaped = 0;
    int disk_hits = 0;
    int steps = 0;
    double r = bh->relativistic ? ks_eval(bh,pos).r : wr_v3_len(pos);
    double min_r = r;
    double ref_planck = wr_blackhole_planck(550e-9, 5800.0);
    double escape_r = fmax(bh->max_dist, r * 1.15);

    for (int i = 0; i < bh->max_steps; i++) {
        steps = i + 1;
        if (r <= bh->horizon * 1.005) {
            captured = 1;
            break;
        }
        if (r > escape_r && wr_v3_dot(pos, vel) > 0.0) {
            escaped = 1;
            break;
        }
        double dist_h = fmax(r - bh->horizon, 0.02 * bh->mass);
        double ds = clampd(bh->step_scale * fmin(r, dist_h * 1.6), 0.002 * bh->mass, 2.5 * bh->mass);
        /* Resolve thin emitting layers independently of radial curvature steps. */
        if (bh->relativistic && bh->thickness>0 && r<bh->disk_outer*1.15 && r>bh->disk_inner*0.9) {
            double H=bh->thickness*r;
            if(fabs(pos.y)<6*H+fabs(vel.y)*ds)
                ds=fmin(ds,0.45*H/fmax(fabs(vel.y),0.08));
        }
        if(bh->ring_refine>0 && r<8*bh->mass) ds/=1+bh->ring_refine;
        wr_vec3 prev_pos = pos;
        wr_vec3 prev_vel = vel;
        ks_state prev_ks=ks;
        if(bh->relativistic) {
            ks=bh->rk45?ks_dp_adaptive(bh,ks,&ds):ks_adaptive(bh,ks,&ds); pos=ks.x;
            ks_metric end_metric=ks_eval(bh,pos);
            vel=wr_v3_madd(ks.p,end_metric.l,-2*end_metric.H*(1+wr_v3_dot(end_metric.l,ks.p)));
            ks_metric tm=ks_eval(bh,wr_v3_lerp(prev_ks.x,ks.x,.5));
            time+=ds*(-1-2*tm.H*(1+wr_v3_dot(tm.l,wr_v3_lerp(prev_ks.p,ks.p,.5))));
            if(screen_ok){wr_vec3 mid=wr_v3_lerp(prev_ks.x,ks.x,.5);ks_state ms={mid,wr_v3_lerp(prev_ks.p,ks.p,.5)};wr_vec3 k=ks_rhs(bh,ms).x;double kv[4]={-1-2*tm.H*(1+wr_v3_dot(tm.l,ms.p)),k.x,k.y,k.z};for(int j=0;j<2;j++)if(!wr_gr_transport_step(bh->mass,bh->spin,mid,kv,ds*.5,screen[j]))screen_ok=0;}
            r=end_metric.r;
            if(!isfinite(r) || !isfinite(wr_v3_len2(vel))) break;
        } else { rk4_step(bh, &pos, &vel, h2, ds); r=wr_v3_len(pos); }
        if (r < min_r) min_r = r;

        if (bh->thickness > 0 && bh->relativistic) {
            wr_vec3 mid=wr_v3_lerp(prev_pos,pos,0.5);
            ks_state hit={mid,wr_v3_lerp(prev_ks.p,ks.p,0.5)};
            double rr=ks_eval(bh,mid).r, H=bh->thickness*rr;
            if(rr>bh->disk_inner && rr<bh->disk_outer && fabs(mid.y)<5*H) {
                double temp=0,alpha=0,g;
                if(!bh->physical_disk) {
                    wr_vec3 planar=wr_v3_normalize(wr_v3(mid.x,0,mid.z));
                    disk_properties(bh,wr_v3_scale(planar,rr),vel,&temp,&alpha,&g);
                }
                double z=mid.y/H;
                double phi=atan2(mid.z,mid.x);
                double R=rr/bh->mass, q=log(rr/bh->disk_inner);
                double omega=1/(bh->mass*(pow(R,1.5)+bh->spin));
                double twist=phi+5.0*q+bh->turbulence*omega*time;
                double ct=cos(twist),st=sin(twist);
                double warp=fbm3(R*0.45,ct*3,st*3,3);
                double lane=fbm3(R*3.5+3*warp,ct*2,st*2,4);
                double wisps=fbm3(R*11+5*warp,ct*5,st*5,3);
                double streak=clampd(0.15+1.35*lane+0.55*wisps,0.08,1.35);
                if(bh->filaments>0) {
                    double f=fbm3(R*16+8*warp,ct*9,st*9+z*.3,4);
                    streak*=exp(bh->filaments*(f-.5)*3);
                }
                if(bh->hotspot>0) {double da=phi+omega*time; double dr=(R-8)/1.2; streak+=bh->hotspot*exp(-.5*dr*dr+8*(cos(da)-1));}
                double density=alpha*(0.84*exp(-0.5*z*z)+0.035*exp(-0.125*z*z))*(0.18+1.4*streak);
                if (bh->physical_disk) {
                    double taper=1-smoothstepd(0.82,1,(rr-bh->disk_inner)/(bh->disk_outer-bh->disk_inner));
                    double column=bh->optical_depth*pow(rr/bh->disk_inner,-0.75)*taper;
                    density=1.2*column*exp(-0.5*z*z)/sqrt(2*WR_PI)*(0.65+0.70*streak);
                    temp=bh->nt_disk?nt_temperature(bh,rr):wr_blackhole_disk_temperature(rr,bh->disk_inner,bh->disk_temp);
                }
                /* Artistic, axis-aligned orbital bands in the emitting volume.
                 * Log-radius spacing and weak azimuthal warp keep the bands
                 * continuous through all gravitationally lensed images. */
                if(bh->physical_disk && bh->cinematic_bands>0) {
                    double b=bh->cinematic_bands;
                    double phase=0.45*sin(3*phi+4*q)+0.25*sin(7*phi-9*q);
                    double lane1=0.5+0.5*cos(62*q+phase);
                    double lane2=0.5+0.5*cos(139*q+1.6*phase);
                    double lane3=0.5+0.5*cos(253*q-0.8*phase);
                    double ridges=0.52*lane1*lane1+0.32*lane2*lane2+0.16*lane3;
                    if (bh->cinematic_streams>0) {
                        /* Anisotropic noise in a co-rotating, periodic azimuthal embedding. */
                        double warp2=fbm3(7*q,2*ct,2*st,3);
                        double u=48*q+5*warp2;
                        double coarse=fbm3(u,1.8*ct,1.8*st,3);
                        double fine=value_noise3(2.7*u+11,4*ct,4*st);
                        double stream=smoothstepd(.18,.67,.78*coarse+.22*fine);
                        ridges+=(stream-ridges)*bh->cinematic_streams;
                    }
                    density*=1-b+b*(0.25+1.9*ridges);
                    double outer=bh->disk_temp*0.76*pow(rr/bh->disk_inner,-0.07);
                    double gate=smoothstepd(0.03,0.28,q);
                    temp+=b*gate*fmax(0,outer-temp);
                    temp*=1-b*0.22+b*0.36*ridges;
                    if (bh->cinematic_streams>0)
                        temp*=1+bh->cinematic_streams*0.09*gate*ridges;
                }
                if(bh->physical_disk && bh->cinematic_atmosphere>0) {
                    double taper=1-smoothstepd(.82,1,(rr-bh->disk_inner)/(bh->disk_outer-bh->disk_inner));
                    double layer=bh->cinematic_atmosphere*.12*bh->optical_depth*pow(rr/bh->disk_inner,-.75)*taper*exp(-z*z/8);
                    density+=layer;
                    temp*=1-.10*layer/fmax(density,1e-30);
                }
                if(bh->corona>0) {
                    density+=bh->corona*exp(-z*z/12)*pow(rr/bh->disk_inner,-1.5);
                    temp*=1+bh->corona*(1-exp(-z*z/4));
                }
                wr_vec3 field=wr_v3(-sin(phi),0,cos(phi)); double field_strength=1;
                wr_plasma_cell cell,c2; int fluid_sample=0, sampled=0, paired=0;
                if(bh->snapshot){
                    wr_vec3 sample_pos=wr_v3_scale(mid,1/bh->mass);
                    if(bh->snapshot_next && bh->snapshot_time1>bh->snapshot_time0)
                        paired=wr_plasma_sample_pair(bh->snapshot,bh->snapshot_next,sample_pos,&cell,&c2);
                    sampled=paired||wr_plasma_sample(bh->snapshot,sample_pos,&cell);
                    if(sampled&&!paired&&bh->snapshot_next&&bh->snapshot_time1>bh->snapshot_time0)
                        paired=wr_plasma_sample(bh->snapshot_next,sample_pos,&c2);
                }
                if(sampled) {
                    if(paired){double f=clampd((time/bh->mass-bh->snapshot_time0)/(bh->snapshot_time1-bh->snapshot_time0),0,1);
#define MIX(k) cell.k=(1-f)*cell.k+f*c2.k
                    MIX(density);MIX(temperature);MIX(bx);MIX(by);MIX(bz);MIX(vx);MIX(vy);MIX(vz);
#undef MIX
                    }
                    fluid_sample=bh->snapshot->has_velocity; density*=cell.density; temp*=cell.temperature;
                    wr_vec3 B=wr_v3(cell.bx,cell.by,cell.bz); field_strength=wr_v3_len(B);
                    if(field_strength>1e-12) field=wr_v3_scale(B,1/field_strength);
                }
                g=ks_shift(bh,hit,observer);
                if(fluid_sample){double u[4],b[4];if(wr_gr_fluid(bh->mass,bh->spin,mid,wr_v3(cell.vx,cell.vy,cell.vz),wr_v3(cell.bx,cell.by,cell.bz),u,b)){double energy=u[0]+hit.p.x*u[1]+hit.p.y*u[2]+hit.p.z*u[3];g=energy>0?observer/energy:0;}else g=0;}
                double opacity=g>0 ? -expm1(-density*ds*(observer/observer_ratio)/(g/observer_ratio*H*1.2)) : 0;
                if(g>0 && opacity>0) {
                    /* Cinematic setting blends physical shift toward neutral; 1 is unmodified. */
                    g=pow(g,bh->doppler);
                    double emission=bh->disk_intensity;
                    if(bh->physical_disk && bh->cinematic_grazing>0) {
                        /* Artistic limb brightening using the local ray inclination, not screen coordinates. */
                        double mu=fabs(vel.y)/fmax(wr_v3_len(vel),1e-30);
                        emission*=1+bh->cinematic_grazing*exp(-mu*mu/.0225);
                    }
                    if (bh->physical_disk) {
                        temp*=pow(0.85+0.30*streak,0.25)*bh->color_factor;
                        emission/=pow(bh->color_factor,4);
                    } else temp*=0.80+0.38*streak;
                    if(bh->synchrotron>0 || bh->plasma_tau>0 || pol) {
                        /* Power-law nonthermal plasma proxy. Coefficients normalized at 550 nm.
                         * Observer-frame wavelength intensity transforms with g^5. */
                        int nb=count?count:lambda>0?1:16; double X=0,Y=0,Z=0,yn=0;
                        double dt=-log1p(-fmin(opacity,1-1e-15));
                        double pitch=fmax(.01,1-pow(wr_v3_dot(wr_v3_normalize(vel),field),2));
                        double p=bh->plasma_index;
                        double abs_pref=bh->plasma_tau*pow(pitch,(p+2)/4)*pow(field_strength,(p+2)/2);
                        double syn_pref=bh->synchrotron*pow(g,5)*pow(pitch,(p+1)/4)*pow(R,-1)*pow(field_strength,(p+1)/2);
                        for(int k=0;k<nb;k++) {
                            if(count && spectral_trans[k]<1e-3) continue;
                            double l=count?wavelengths[k]:lambda>0?lambda:400e-9+(k+.5)*300e-9/nb;
                            double ratio=clampd(g*l/550e-9,1e-5,1e5);
                            double extra=abs_pref*pow(ratio,(p+4)/2);
                            double tau=dt*(1+extra);
                            double therm=emission*wr_blackhole_planck(l,g*temp)/ref_planck;
                            double syn=syn_pref*pow(ratio,(p-5)/2);
                            double w=(count?spectral_trans[k]:band_mode?bands[k]:trans)*(-expm1(-tau))/(1+extra);
                            if(band_mode) bands[k]*=exp(-tau);
                            double val=w*(therm+syn);
                            if(count) {
                                spectra[k]+=val;
                                /* Preserve the scalar reference's multiplication order. */
                                double extinction=bh->plasma_tau*pow(ratio,(p+4)/2)*pow(pitch,(p+2)/4)*pow(field_strength,(p+2)/2);
                                double opacity_k=-expm1(-dt*(1+extinction));
                                spectral_trans[k]*=1-opacity_k;
                            } else if(lambda>0) {
                                acc_spec+=val;
                                if(pol) {
                                    /* Projected toroidal field, fixed observer screen proxy;
                                     * Faraday rotation integrated foreground-to-background. */
                                    wr_vec3 B=to_world_dir(bh,field),u,v;
                                    wr_v3_basis(ray.d,&u,&v);
                                    double chi=atan2(wr_v3_dot(B,v),wr_v3_dot(B,u))+WR_PI/2;
                                    if(screen_ok){double gm[4][4],iv[4][4],uf[4],bf[4];double om=sqrt(bh->mass)/(pow(rr,1.5)+bh->spin*bh->mass*sqrt(bh->mass));wr_vec3 vf=fluid_sample?wr_v3(cell.vx,cell.vy,cell.vz):wr_v3(mid.z*om,0,-mid.x*om);if(wr_gr_metric(bh->mass,bh->spin,mid,gm,iv)&&wr_gr_fluid(bh->mass,bh->spin,mid,vf,field,uf,bf)){double proj[2]={0};double cov[4]={1,hit.p.x,hit.p.y,hit.p.z},ku=0;for(int i=0;i<4;i++)ku+=cov[i]*uf[i];if(fabs(ku)>1e-12){double kk[4]={0};for(int i=0;i<4;i++)for(int j=0;j<4;j++)kk[i]+=iv[i][j]*cov[j];for(int j=0;j<2;j++){double fu=0;for(int i=0;i<4;i++)for(int k=0;k<4;k++)fu+=gm[i][k]*screen[j][i]*uf[k];for(int i=0;i<4;i++)for(int k=0;k<4;k++)proj[j]+=gm[i][k]*(screen[j][i]-fu/ku*kk[i])*bf[k];}chi=atan2(proj[1],proj[0])+WR_PI/2;}}}
                                    double rot=bh->faraday*dt*ratio*ratio*wr_v3_dot(wr_v3_normalize(vel),wr_v3(-sin(phi),0,cos(phi)));
                                    double fac=fabs(rot)<1e-8?1:sin(rot)/rot;
                                    double amp=w*syn*(p+1)/(p+7.0/3)*fac;
                                    pol->Q+=amp*cos(2*(chi+rotation)+rot); pol->U+=amp*sin(2*(chi+rotation)+rot); rotation+=rot;
                                }
                            } else { X+=val*cx[k];Y+=val*cy[k];Z+=val*cz[k];yn+=cy[k]; }
                        }
                        if(lambda<=0) {band_X+=X/yn;band_Y+=Y/yn;band_Z+=Z/yn;}
                        /* Scalar transmission for monochromatic rays; RGB uses the band array. */
                        double ratio=clampd(g*(lambda>0?lambda:550e-9)/550e-9,1e-5,1e5);
                        opacity=-expm1(-dt*(1+bh->plasma_tau*pow(ratio,(bh->plasma_index+4)/2)*pow(pitch,(bh->plasma_index+2)/4)*pow(field_strength,(bh->plasma_index+2)/2)));
                    } else if(count) {for(int k=0;k<count;k++) if(spectral_trans[k]>=1e-3){spectra[k]+=spectral_trans[k]*opacity*emission*wr_blackhole_planck(wavelengths[k],g*temp)/ref_planck; spectral_trans[k]*=1-opacity;}}
                    else if(lambda>0) acc_spec+=trans*opacity*emission*wr_blackhole_planck(lambda,g*temp)/ref_planck;
                    else acc_rgb=wr_v3_madd(acc_rgb,blackbody_shifted_rgb(temp,g,emission),trans*opacity);
                    disk_hits++; trans*=1-opacity;
                    if(count){trans=0;for(int k=0;k<count;k++)trans=fmax(trans,spectral_trans[k]);}
                    if(band_mode) {trans=0; for(int k=0;k<16;k++) trans=fmax(trans,bands[k]);}
                    if(trans<1e-3) break;
                }
            }
            if(bh->jet>0 && rr>3*bh->mass && rr<bh->disk_outer*2 && fabs(mid.y)>5*H){
                double z=fabs(mid.y)/bh->mass, cylindrical=hypot(mid.x,mid.z)/bh->mass;
                double width=.8+.23*z, edge=(cylindrical-width)/(.24*width);
                double j=bh->jet*exp(-.5*edge*edge)*pow(1+z/4,-2)*ds/bh->mass;
                double u[4],b[4]; wr_vec3 vf=wr_v3(0,copysign(.65,mid.y),0);
                if(j>1e-10 && wr_gr_fluid(bh->mass,bh->spin,mid,vf,wr_v3(0,1,0),u,b)){
                    double en=u[0]+hit.p.x*u[1]+hit.p.y*u[2]+hit.p.z*u[3];
                    if(en>0){double gg=observer/en; int nb=count?count:lambda>0?1:16; double norm=0,X=0,Y=0,Z=0;
                    for(int k=0;k<nb;k++){double l=count?wavelengths[k]:lambda>0?lambda:400e-9+(k+.5)*300e-9/16;double ratio=clampd(gg*l/550e-9,1e-8,1e8);double v=j*pow(gg,5)*pow(ratio,(bh->plasma_index-5)/2)*(count?spectral_trans[k]:band_mode?bands[k]:trans);
                    if(count){if(spectral_trans[k]>=1e-3)spectra[k]+=v;}else if(lambda>0)acc_spec+=v;else{X+=v*cx[k];Y+=v*cy[k];Z+=v*cz[k];norm+=cy[k];}}
                    if(lambda<=0&&norm>0){if(band_mode){band_X+=X/norm;band_Y+=Y/norm;band_Z+=Z/norm;}else acc_rgb=wr_v3_add(acc_rgb,wr_v3_max(wr_v3_zero(),wr_xyz_to_srgb_linear(X/norm,Y/norm,Z/norm)));}
                    }
                }
            }
            if(screen_ok){wr_vec3 mid=wr_v3_lerp(prev_ks.x,ks.x,.5);ks_state ms={mid,wr_v3_lerp(prev_ks.p,ks.p,.5)};ks_metric tm=ks_eval(bh,mid);wr_vec3 k=ks_rhs(bh,ms).x;double kv[4]={-1-2*tm.H*(1+wr_v3_dot(tm.l,ms.p)),k.x,k.y,k.z};for(int j=0;j<2;j++)if(!wr_gr_transport_step(bh->mass,bh->spin,mid,kv,ds*.5,screen[j]))screen_ok=0;}
        } else if ((prev_pos.y > 0.0 && pos.y <= 0.0) || (prev_pos.y < 0.0 && pos.y >= 0.0)) {
            double denom = prev_pos.y - pos.y;
            double f = fabs(denom) > 1e-15 ? clampd(prev_pos.y / denom, 0.0, 1.0) : 0.5;
            wr_vec3 hit_p = wr_v3_lerp(prev_pos, pos, f);
            wr_vec3 hit_v = wr_v3_lerp(prev_vel, vel, f);
            double temp = 0.0, alpha = 0.0, g = 1.0;
            if(bh->relativistic) {
                ks_state hit={hit_p,wr_v3_lerp(prev_ks.p,ks.p,f)};
                double rr=ks_eval(bh,hit_p).r;
                hit_p=wr_v3_scale(hit_p,rr/wr_v3_len(hit_p));
                disk_properties(bh,hit_p,hit_v,&temp,&alpha,&g);
                g=ks_shift(bh,hit,observer);
            } else disk_properties(bh, hit_p, hit_v, &temp, &alpha, &g);
            if (alpha > 0.0 && temp > 1.0 && g>0.0) {
                disk_hits++;
                if(count){double g5=g*g*g*g*g;for(int k=0;k<count;k++)if(spectral_trans[k]>=1e-3){double rad=bh->disk_intensity*g5*wr_blackhole_planck(g*wavelengths[k],temp)/ref_planck;spectra[k]+=spectral_trans[k]*alpha*rad;spectral_trans[k]*=1-alpha;}}
                else if (lambda > 0.0) {
                    double g5 = g * g * g * g * g;
                    double rad = bh->disk_intensity * g5 * wr_blackhole_planck(g * lambda, temp) / ref_planck;
                    acc_spec += trans * alpha * rad;
                } else {
                    wr_vec3 emit = blackbody_shifted_rgb(temp, g, bh->disk_intensity);
                    acc_rgb = wr_v3_madd(acc_rgb, emit, trans * alpha);
                }
                trans *= (1.0 - alpha);
                if(count){trans=0;for(int k=0;k<count;k++)trans=fmax(trans,spectral_trans[k]);}
                if (trans < 1e-3) break;
            }
        }
    }

    if (escaped && trans > 1e-3) {
        wr_vec3 wdir = wr_v3_normalize(to_world_dir(bh, vel));
        wr_vec3 bg = bh->starfield ? wr_v3_add(sky, procedural_starfield(wdir)) : sky;
        if(bh->galaxy>0) {
            double lat=wr_v3_dot(wdir,wr_v3_normalize(wr_v3(.3,1,.4)));
            double dust=fbm3(wdir.x*18,wdir.y*18,wdir.z*18,5);
            bg=wr_v3_madd(bg,wr_v3(.8,.65,.48),bh->galaxy*exp(-lat*lat*65)*dust*dust);
        }
        if(count){for(int k=0;k<count;k++)if(spectral_trans[k]>1e-3&&wavelengths[k]>=380e-9&&wavelengths[k]<=780e-9)spectra[k]+=spectral_trans[k]*wr_rgb_spectrum(bg,wavelengths[k]);}
        else if (lambda > 0.0) {
            if(lambda>=380e-9 && lambda<=780e-9) acc_spec += trans * wr_rgb_spectrum(bg, lambda);
        } else {
            if(band_mode) {
                /* Preserve RGB background at unit transmission; approximate its
                 * wavelength-dependent extinction with a CIE-weighted mean. */
                double t=0,n=0; for(int k=0;k<16;k++){t+=cy[k]*bands[k];n+=cy[k];}
                acc_rgb=wr_v3_madd(acc_rgb,bg,t/n);
            } else acc_rgb = wr_v3_madd(acc_rgb, bg, trans);
        }
    }

    if(band_mode) acc_rgb=wr_v3_add(acc_rgb,wr_v3_max(wr_v3_zero(),wr_xyz_to_srgb_linear(band_X,band_Y,band_Z)));
    if (out_rgb) *out_rgb = acc_rgb;
    if (out_spec) *out_spec = acc_spec;
    if (info) {
        info->captured = captured;
        info->escaped = escaped;
        info->disk_hits = disk_hits;
        info->steps = steps;
        info->min_r = min_r;
        info->final_pos = wr_v3_add(bh->center, to_world_dir(bh, pos));
        info->final_dir = wr_v3_normalize(to_world_dir(bh, vel));
    }
}

wr_vec3 wr_blackhole_trace_rgb(const wr_blackhole *bh, wr_ray ray, wr_vec3 sky, wr_geodesic_info *info)
{
    wr_vec3 rgb = wr_v3_zero();
    trace_core(bh, ray, sky, 0.0, &rgb, NULL, info, NULL, NULL, 0, NULL);
    return rgb;
}

double wr_blackhole_trace_spectral(const wr_blackhole *bh, wr_ray ray, wr_vec3 sky, double lambda, wr_geodesic_info *info)
{
    double val = 0.0;
    trace_core(bh, ray, sky, lambda, NULL, &val, info, NULL, NULL, 0, NULL);
    return val;
}

wr_stokes wr_blackhole_trace_stokes(const wr_blackhole *bh,wr_ray ray,wr_vec3 sky,double lambda) {
    wr_stokes s={0}; if(lambda>0) trace_core(bh,ray,sky,lambda,NULL,&s.I,NULL,&s,NULL,0,NULL); return s;
}
wr_gr_bundle wr_blackhole_bundle(const wr_blackhole *bh,wr_ray ray,double e) {
    wr_gr_bundle b={0}; if(!(e>0 && e<.1)) return b;
    wr_vec3 u,v; wr_v3_basis(ray.d,&u,&v); wr_geodesic_info g[4];
    wr_blackhole copy=*bh; copy.thickness=0; copy.disk_intensity=0; copy.disk_inner=copy.disk_outer; copy.starfield=0;
    for(int i=0;i<4;i++) wr_blackhole_trace_rgb(&copy,wr_ray_make(ray.o,wr_v3_madd(ray.d,i<2?u:v,i%2?e:-e)),wr_v3_zero(),&g[i]);
    for(int i=0;i<4;i++) if(!g[i].escaped) return b;
    b.dx_du=wr_v3_scale(wr_v3_sub(g[1].final_pos,g[0].final_pos),.5/e);
    b.dx_dv=wr_v3_scale(wr_v3_sub(g[3].final_pos,g[2].final_pos),.5/e);
    b.dd_du=wr_v3_scale(wr_v3_sub(g[1].final_dir,g[0].final_dir),.5/e);
    b.dd_dv=wr_v3_scale(wr_v3_sub(g[3].final_dir,g[2].final_dir),.5/e); b.valid=1; return b;
}

/* Integrate the tangent equations dJ/dlambda = Df J on the same Hamiltonian
 * trajectory. Numerical spatial derivatives; fixed affine endpoint. */
static void tangent_rhs(const wr_blackhole *bh,const double y[42],double d[42]) {
    ks_state s={wr_v3(y[0],y[1],y[2]),wr_v3(y[3],y[4],y[5])};
    ks_state f=ks_rhs(bh,s);for(int i=0;i<3;i++){d[i]=wr_v3_get(f.x,i);d[i+3]=wr_v3_get(f.p,i);}
    double A[6][6];
    for(int j=0;j<6;j++) {
        double h=1e-5*fmax(j<3?bh->mass:1,fabs(y[j]));
        wr_vec3 e=wr_v3(j%3==0?h:0,j%3==1?h:0,j%3==2?h:0);
        ks_state p=s,m=s;if(j<3){p.x=wr_v3_add(s.x,e);m.x=wr_v3_sub(s.x,e);}else{p.p=wr_v3_add(s.p,e);m.p=wr_v3_sub(s.p,e);}
        p=ks_rhs(bh,p);m=ks_rhs(bh,m);
        for(int i=0;i<3;i++){A[i][j]=(wr_v3_get(p.x,i)-wr_v3_get(m.x,i))/(2*h);A[i+3][j]=(wr_v3_get(p.p,i)-wr_v3_get(m.p,i))/(2*h);}
    }
    for(int i=0;i<6;i++)for(int j=0;j<6;j++){double q=0;for(int k=0;k<6;k++)q+=A[i][k]*y[6+6*k+j];d[6+6*i+j]=q;}
}
int wr_gr_tangent(const wr_blackhole *bh,wr_vec3 x,wr_vec3 p,double length,int steps,double J[6][6]) {
    if(!bh||!J||!(length>=0)||!isfinite(length)||steps<1||steps>100000||!(bh->mass>0))return 0;
    double y[42]={x.x,x.y,x.z,p.x,p.y,p.z},a[42],b[42],c[42],d[42],z[42],h=length/steps;
    for(int i=0;i<6;i++)y[6+7*i]=1;
    for(int n=0;n<steps;n++){
        if(ks_eval(bh,wr_v3(y[0],y[1],y[2])).r<=bh->horizon*1.005)return 0;
        tangent_rhs(bh,y,a);for(int i=0;i<42;i++)z[i]=y[i]+h*a[i]/2;
        tangent_rhs(bh,z,b);for(int i=0;i<42;i++)z[i]=y[i]+h*b[i]/2;
        tangent_rhs(bh,z,c);for(int i=0;i<42;i++)z[i]=y[i]+h*c[i];
        tangent_rhs(bh,z,d);for(int i=0;i<42;i++){y[i]+=h*(a[i]+2*b[i]+2*c[i]+d[i])/6;if(!isfinite(y[i]))return 0;}
    }
    for(int i=0;i<6;i++)for(int j=0;j<6;j++)J[i][j]=y[6+6*i+j];return 1;
}

int wr_blackhole_trace_multi(const wr_blackhole *bh,wr_ray ray,wr_vec3 sky,const double *lambda,int n,double *out){
 if(!bh||!lambda||!out||n<1||n>128)return 0;
 for(int k=0;k<n;k++)if(!(lambda[k]>0)||!isfinite(lambda[k]))return 0;
 trace_core(bh,ray,sky,lambda[0],NULL,NULL,NULL,NULL,lambda,n,out);return 1;
}

#include "wr_grwave.h"
/* Vacuum-only endpoint integration. Plane crossing is refined by bisection
 * of the accepted RK4 segment. Coordinate time uses Simpson quadrature. */
static double wave_dt(const wr_blackhole *bh,ks_state s){
 ks_metric m=ks_eval(bh,s.x);return -1-2*m.H*(1+wr_v3_dot(m.l,s.p));
}
static double wave_hamiltonian(const wr_blackhole *bh,ks_state s){
 ks_metric m=ks_eval(bh,s.x);double L=1+wr_v3_dot(m.l,s.p);
 return .5*(-1+wr_v3_len2(s.p))-m.H*L*L;
}
int wr_grwave_plane(const wr_blackhole *bh,wr_ray ray,wr_vec3 point,wr_vec3 normal,wr_grwave_hit *out){
 if(!bh||!out||!bh->relativistic||!(wr_v3_len2(normal)>0)||!(wr_v3_len2(ray.d)>0))return 0;
 wr_vec3 x=to_local(bh,wr_v3_sub(ray.o,bh->center)),d=wr_v3_normalize(to_local(bh,ray.d));
 wr_vec3 q=to_local(bh,wr_v3_sub(point,bh->center)),n=wr_v3_normalize(to_local(bh,normal));
 ks_metric m=ks_eval(bh,x);if(!(m.H<.5))return 0;
 if(wr_v3_len2(bh->observer_beta)>0){wr_vec3 u;double ratio;if(!wr_observer_aberration(d,to_local(bh,bh->observer_beta),&u,&ratio))return 0;d=u;}
 ks_state s=ks_launch(bh,x,d);double t=0,err=fabs(wave_hamiltonian(bh,s)),side=wr_v3_dot(wr_v3_sub(x,q),n);
 if(!isfinite(side)||side==0)return 0;
 for(int i=0;i<bh->max_steps;i++){
  double r=ks_eval(bh,s.x).r;if(!(r>bh->horizon*1.005)||!isfinite(r))return 0;
  if(r>fmax(bh->max_dist,wr_v3_len(x)*1.15)&&wr_v3_dot(s.x,ks_rhs(bh,s).x)>0)return 0;
  double ds=clampd(bh->step_scale*fmin(r,fmax(r-bh->horizon,.02*bh->mass)*1.6),.002*bh->mass,2.5*bh->mass);
  if(bh->ring_refine>0&&r<8*bh->mass)ds/=1+bh->ring_refine;
  ks_state next=ks_adaptive(bh,s,&ds);double v=wr_v3_dot(wr_v3_sub(next.x,q),n);
  if(!isfinite(v))return 0;
  int hit=(side>0&&v<=0)||(side<0&&v>=0);
  if(hit){double lo=0,hi=ds;for(int k=0;k<44;k++){double h=.5*(lo+hi);ks_state a=ks_step(bh,s,h);double f=wr_v3_dot(wr_v3_sub(a.x,q),n);if((f>0)==(side>0))lo=h;else hi=h;}ds=.5*(lo+hi);next=ks_step(bh,s,ds);}
  ks_state mid=ks_step(bh,s,ds/2);t-=ds*(wave_dt(bh,s)+4*wave_dt(bh,mid)+wave_dt(bh,next))/6;
  err=fmax(err,fabs(wave_hamiltonian(bh,next)));
  if(hit){out->position=wr_v3_add(bh->center,to_world_dir(bh,next.x));out->direction=wr_v3_normalize(to_world_dir(bh,ks_rhs(bh,next).x));out->delay=t;out->null_error=err;out->steps=i+1;return isfinite(t)&&isfinite(err);}
  s=next;side=v;
 }
 return 0;
}
