#ifndef WR_GRWAVE_H
#define WR_GRWAVE_H
#include "wr_blackhole.h"
#include "wr_complex.h"
/* Coordinates and times in the same geometrized length units as bh.mass.
 * Trace a vacuum past-directed Kerr ray to a fixed source plane. No disk opacity.
 * Returns 1 on crossing, 0 on invalid input/capture/escape/step exhaustion. */
typedef struct { wr_vec3 position, direction; double delay, null_error; int steps; } wr_grwave_hit;
int wr_grwave_plane(const wr_blackhole *bh, wr_ray ray, wr_vec3 plane_point,
                   wr_vec3 plane_normal, wr_grwave_hit *out);
/* Solve one image given initial camera slopes. The plane normal is the
 * central camera direction; u,v form an orthonormal screen. Magnification
 * is relative to flat-space solid angle per source area; parity is not Maslov. */
typedef struct { wr_grwave_hit hit; double slope_u,slope_v, magnification; int parity; } wr_grwave_image;
int wr_grwave_shoot(const wr_blackhole *bh,wr_vec3 observer,wr_vec3 forward,
                    wr_vec3 u,wr_vec3 target,double a,double b,wr_grwave_image *out);
/* Input delay in seconds, nonnegative absolute magnification and intensity optical depth.
 * maslov counts focal crossings; the convention is exp(-i omega t). */
typedef struct { double delay, magnification, tau; int maslov; } wr_grwave_path;
int wr_grwave_sum(const wr_grwave_path *paths,int n,double hz,wr_cplx *out);
/* Dimensionless point lens: w=8*pi*G*M*f/c^3, y=source offset / Einstein angle.
 * Stationary phase valid away from y=0 and at sufficiently high frequency. */
int wr_grwave_point_geo(double w,double y,wr_cplx *out);
/* Scalar thin-lens diffraction integral in its analytic hypergeometric form.
 * Validated numerical domain: 0<=w<=10, 0<=y<=2. Earliest image phase removed. */
int wr_grwave_point_exact(double w,double y,wr_cplx *out);
/* Scalar (spin-0) Schwarzschild mode scattering, units M=1.
 * Uses ingoing horizon data and finite-radius asymptotic plane-wave matching.
 * Flux coefficients converge as boundaries and integration step are refined. */
typedef struct { wr_cplx incoming, reflected; double reflection, transmission, flux_error, outer_potential_ratio; int steps; } wr_grwave_scatter;
int wr_grwave_scalar_scatter(int ell,double omega_m,double outer_radius,double step,wr_grwave_scatter *out);
/* Spin-1 Schwarzschild electromagnetic master equation, ell>=1. */
int wr_grwave_em_scatter(int ell,double omega_m,double outer_radius,double step,wr_grwave_scatter *out);
/* Uniform frequency band average of coherent path intensity. Paths and delays
 * have the same units as wr_grwave_sum; width=0 is monochromatic. */
int wr_grwave_band_intensity(const wr_grwave_path *paths,int n,double center,double width,double *out);
/* Canonical fold integral Ai(x), restricted to |x|<=5; not a Kerr caustic map. */
int wr_grwave_fold(double x,double *out);
#endif
