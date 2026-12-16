#ifndef WR_PHASE11_H
#define WR_PHASE11_H
#include "wr_blackhole.h"
#include "wr_camera.h"
/* Band limits in Hz; output is mean normalized spectral radiance per Hz. */
int wr_observation_band(const char *name,double *lo,double *hi);
int wr_orbit_camera(wr_camera *out,const wr_camera *base,wr_vec3 center,wr_vec3 axis,double radius,double elevation,double azimuth);
/* Past-directed look vector in moving observer frame -> static frame. */
int wr_observer_aberration(wr_vec3 look,wr_vec3 beta,wr_vec3 *static_look,double *frequency_ratio);
int wr_plasma_blend(wr_plasma_grid *out,const wr_plasma_grid *a,const wr_plasma_grid *b,double fraction);
/* Flux-preserving finite sampled Airy PSF, first zero in pixels. */
int wr_airy_psf(double *rgb,int w,int h,double radius);
/* Midpoint log-frequency integration; radiance normalized to B_lambda(550nm,5800K)*lambda^2/c. */
double wr_observe_ray(const wr_blackhole *bh,wr_ray ray,wr_vec3 sky,double lo,double hi,int samples);
#endif
