#ifndef WR_GRSCIENCE_H
#define WR_GRSCIENCE_H
#include "wr_blackhole.h"
/* Coordinates (t,x,y,z), signature -+++, outgoing Cartesian Kerr-Schild, spin along y. */
int wr_gr_metric(double mass,double spin,wr_vec3 x,double g[4][4],double inv[4][4]);
int wr_gr_fluid(double mass,double spin,wr_vec3 x,wr_vec3 velocity,wr_vec3 magnetic,double u[4],double b[4]);
int wr_gr_connection(double mass,double spin,wr_vec3 x,double gamma[4][4][4]);
int wr_gr_transport_step(double mass,double spin,wr_vec3 x,const double k[4],double h,double f[4]);
/* Constant-coefficient coupled Stokes transfer, affine segment length h. */
int wr_stokes_step(wr_stokes *s,const wr_stokes *j,const double absorption[4],const double rho[3],double h);
int wr_plasma_load_hdf5(wr_plasma_grid *grid,const char *path);
/* Fixed-affine-length tangent map, integrating the linearized Hamiltonian flow. */
int wr_gr_tangent(const wr_blackhole *bh,wr_vec3 x,wr_vec3 p,double length,int steps,double J[6][6]);
#endif
