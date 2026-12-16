#ifndef WR_GPU_H
#define WR_GPU_H
#include <stddef.h>
#include "wr_blackhole.h"
#include "wr_camera.h"
/* Optional OpenCL image-plane PSF. Returns zero without modifying rgb on failure.
 * Device arithmetic is float32, unlike the reference CPU double-precision PSF.
 * The geodesic and radiative-transfer solvers remain on the CPU. */
int wr_airy_psf_gpu(double *rgb,int w,int h,double radius,char *error,size_t error_size);
/* Strict GPU thermal RGB backend; no CPU fallback. On failure discard rgb. */
int wr_kerr_gpu(const wr_blackhole *b,const wr_camera *cam,wr_vec3 sky,int spp,int device,int fp32,const char *path,double *rgb,char *error,size_t error_size);
typedef int (*wr_gpu_progress)(const double *rgb,int w,int h,int completed,void *user);
/* Callback sees the linear running mean; return zero to cancel. */
int wr_kerr_gpu_progress(const wr_blackhole *b,const wr_camera *cam,wr_vec3 sky,int spp,int device,int fp32,const char *path,double *rgb,char *error,size_t error_size,int batch,wr_gpu_progress callback,void *user);
#endif
