/* Separate translation unit avoids collisions with host types/functions. */
#define wr_cie_xyz wr_kernel_cie_xyz
#define wr_xyz_to_srgb_linear wr_kernel_xyz_to_srgb_linear
#define wr_blackhole_planck wr_kernel_planck
#include "../kernels/kerr_thermal.cl"
void wr_kernel_host_pixel(const double *p,int w,int h,int spp,size_t i,double *out){wr_vec3 v=thermal_pixel(p,w,h,spp,i);out[0]=v.x;out[1]=v.y;out[2]=v.z;}
void wr_kernel_host_range(const double *p,int w,int h,int spp,size_t i,int start,double *out){wr_vec3 v=thermal_pixel_range(p,w,h,spp,i,start);out[0]=v.x;out[1]=v.y;out[2]=v.z;}
