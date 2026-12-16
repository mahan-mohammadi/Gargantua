#ifndef WR_BLACKHOLE_H
#define WR_BLACKHOLE_H

#include "wr_vec3.h"
#include "wr_ray.h"

#define WR_PLASMA_N 16
/* Regular local Cartesian snapshot, normalized density, temperature and field. */
typedef struct { double density, temperature, bx, by, bz, vx, vy, vz; } wr_plasma_cell;
typedef struct { int n; double extent; int has_velocity; wr_plasma_cell cell[WR_PLASMA_N*WR_PLASMA_N*WR_PLASMA_N]; } wr_plasma_grid;
int wr_plasma_load(wr_plasma_grid *grid, const char *path);
int wr_plasma_sample(const wr_plasma_grid *grid, wr_vec3 p, wr_plasma_cell *out);
int wr_plasma_sample_scalar(const wr_plasma_grid *grid, wr_vec3 p, wr_plasma_cell *out);
/* Compatible grids: reuse one spatial interpolation stencil. */
int wr_plasma_sample_pair(const wr_plasma_grid *a,const wr_plasma_grid *b,wr_vec3 p,wr_plasma_cell *out_a,wr_plasma_cell *out_b);
typedef struct {
    wr_vec3 center;
    wr_vec3 axis;
    wr_vec3 basis_u;
    wr_vec3 basis_v;
    double  mass;
    double  spin;
    double  horizon;
    double  isco;
    double  disk_inner;
    double  disk_outer;
    double  disk_temp;
    double  disk_intensity;
    double  doppler;
    double  max_dist;
    double  step_scale;
    int     max_steps;
    int     starfield;
    int     relativistic;
    int     rk45; /* opt-in Dormand-Prince */
    int physical_disk;
    double optical_depth;
    double color_factor;
    int nt_disk;
    double nt_table[512], nt_peak;
    double time, turbulence, synchrotron, plasma_tau, plasma_index, faraday;
    double filaments, corona, ring_refine, galaxy;
    double cinematic_atmosphere, cinematic_grazing; /* opt-in artistic layer and directional emission */
    double cinematic_streams; /* opt-in irregular stream blend, 0..1 */
    double cinematic_bands; /* opt-in artistic disk emissivity structure, 0..1 */
    const wr_plasma_grid *snapshot; /* borrowed, immutable */
    wr_vec3 observer_beta; /* local static tetrad velocity, world orientation */
    const wr_plasma_grid *snapshot_next;
    double snapshot_time0, snapshot_time1;
    double jet, hotspot;
    double thickness; /* disk aspect ratio; zero retains surface model */
} wr_blackhole;

typedef struct {
    int     captured;
    int     escaped;
    int     disk_hits;
    int     steps;
    double  min_r;
    wr_vec3 final_pos;
    wr_vec3 final_dir;
} wr_geodesic_info;

typedef struct { double I,Q,U,V; } wr_stokes;
typedef struct { wr_vec3 dx_du, dx_dv, dd_du, dd_dv; int valid; } wr_gr_bundle;
double wr_nt_flux(double r, double a, double inner);
wr_stokes wr_blackhole_trace_stokes(const wr_blackhole *bh, wr_ray ray, wr_vec3 sky, double lambda);
wr_gr_bundle wr_blackhole_bundle(const wr_blackhole *bh, wr_ray ray, double epsilon);
void    wr_blackhole_default(wr_blackhole *bh);
int     wr_blackhole_prepare(wr_blackhole *bh);
double  wr_blackhole_horizon(double mass, double spin);
double  wr_blackhole_isco(double mass, double spin);
double wr_blackhole_disk_temperature(double radius, double inner, double peak);
double  wr_blackhole_planck(double lambda, double temp);
wr_vec3 wr_blackhole_trace_rgb(const wr_blackhole *bh, wr_ray ray, wr_vec3 sky, wr_geodesic_info *info);
/* Trace 1..128 positive finite wavelengths on one geodesic. Nonoverlapping arrays. */
int wr_blackhole_trace_multi(const wr_blackhole *bh,wr_ray ray,wr_vec3 sky,const double *lambda,int n,double *out);
double  wr_blackhole_trace_spectral(const wr_blackhole *bh, wr_ray ray, wr_vec3 sky, double lambda, wr_geodesic_info *info);

#endif
