#define _XOPEN_SOURCE 700
#include "wr_gpu.h"
#include "kerr_gpu_params.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <stdint.h>
#include <float.h>
static void message(char *out,size_t n,const char *s){if(out&&n)snprintf(out,n,"%s",s);}
#if defined(__linux__)
#include <dlfcn.h>
/* Minimal OpenCL 1.2 Linux ABI declarations for the loader entry points used
 * here. No OpenCL development headers or link-time GPU dependency required. */
typedef int32_t cl_int;
typedef uint32_t cl_uint,cl_bool;
typedef uint64_t cl_bits;
typedef intptr_t cl_prop;
typedef struct _cl_platform_id *cl_platform;
typedef struct _cl_device_id *cl_device;
typedef struct _cl_context *cl_context;
typedef struct _cl_command_queue *cl_queue;
typedef struct _cl_program *cl_program;
typedef struct _cl_kernel *cl_kernel;
typedef struct _cl_mem *cl_mem;
typedef struct _cl_event *cl_event;
struct api {
    cl_int (*device_info)(cl_device,cl_uint,size_t,void*,size_t*);
    cl_int (*platforms)(cl_uint,cl_platform*,cl_uint*);
    cl_int (*devices)(cl_platform,cl_bits,cl_uint,cl_device*,cl_uint*);
    cl_context (*context)(const cl_prop*,cl_uint,const cl_device*,void(*)(const char*,const void*,size_t,void*),void*,cl_int*);
    cl_queue (*queue)(cl_context,cl_device,cl_bits,cl_int*);
    cl_program (*program)(cl_context,cl_uint,const char**,const size_t*,cl_int*);
    cl_int (*build)(cl_program,cl_uint,const cl_device*,const char*,void(*)(cl_program,void*),void*);
    cl_int (*build_info)(cl_program,cl_device,cl_uint,size_t,void*,size_t*);
    cl_kernel (*kernel)(cl_program,const char*,cl_int*);
    cl_mem (*buffer)(cl_context,cl_bits,size_t,void*,cl_int*);
    cl_int (*arg)(cl_kernel,cl_uint,size_t,const void*);
    cl_int (*launch)(cl_queue,cl_kernel,cl_uint,const size_t*,const size_t*,const size_t*,cl_uint,const cl_event*,cl_event*);
    cl_int (*read)(cl_queue,cl_mem,cl_bool,size_t,size_t,void*,cl_uint,const cl_event*,cl_event*);
    cl_int (*finish)(cl_queue);
    cl_int (*release_mem)(cl_mem);
    cl_int (*release_kernel)(cl_kernel);
    cl_int (*release_program)(cl_program);
    cl_int (*release_queue)(cl_queue);
    cl_int (*release_context)(cl_context);
};
static const char source[]=
"__kernel void airy(__global const float *src, __global const float *weights, "
"__global float *dst, int w, int h, int n, float total) {\n"
"  size_t idx=get_global_id(0); if(idx>=(size_t)w*h)return;\n"
"  int x=(int)(idx%(size_t)w), y=(int)(idx/(size_t)w), side=2*n+1;\n"
"  float3 sum=(float3)(0.0f); float used=0.0f;\n"
"  for(int j=-n;j<=n;j++) for(int i=-n;i<=n;i++){\n"
"    int xx=x+i, yy=y+j; if(xx<0||xx>=w||yy<0||yy>=h)continue;\n"
"    float a=weights[(j+n)*side+i+n]; used+=a;\n"
"    sum+=a*vload3((size_t)yy*w+xx,src);\n"
"  }\n"
"  vstore3((sum+(total-used)*vload3(idx,src))/total,idx,dst);\n"
"}\n";
int wr_airy_psf_gpu(double *rgb,int w,int h,double radius,char *error,size_t error_size){
    if(!rgb||w<1||h<1||w>INT32_MAX-48||h>INT32_MAX-48||!isfinite(radius)||radius<=0||radius>8||
       (size_t)w>SIZE_MAX/((size_t)h*3*sizeof(double))){message(error,error_size,"invalid PSF dimensions or radius");return 0;}
    void *lib=dlopen("libOpenCL.so.1",RTLD_NOW|RTLD_LOCAL);
    if(!lib){message(error,error_size,"OpenCL loader unavailable");return 0;}
    struct api a={0}; cl_context ctx=NULL; cl_queue q=NULL; cl_program prog=NULL; cl_kernel kernel=NULL;
    cl_mem in=NULL,out=NULL,weights=NULL; float *pixels=NULL,*k=NULL;
    cl_platform *platforms=NULL; cl_device dev=NULL; cl_int e=0; int ok=0;
    const char *why="OpenCL 1.2 entry point unavailable";
#define LOAD(member,name) do {void *p=dlsym(lib,name);_Static_assert(sizeof a.member==sizeof p,"POSIX function pointer size");if(!p)goto done;memcpy(&a.member,&p,sizeof p);}while(0)
    LOAD(platforms,"clGetPlatformIDs"); LOAD(devices,"clGetDeviceIDs"); LOAD(context,"clCreateContext");
    LOAD(queue,"clCreateCommandQueue"); LOAD(program,"clCreateProgramWithSource"); LOAD(build,"clBuildProgram");
    LOAD(build_info,"clGetProgramBuildInfo"); LOAD(kernel,"clCreateKernel"); LOAD(buffer,"clCreateBuffer");
    LOAD(arg,"clSetKernelArg"); LOAD(launch,"clEnqueueNDRangeKernel"); LOAD(read,"clEnqueueReadBuffer");
    LOAD(finish,"clFinish");LOAD(release_mem,"clReleaseMemObject"); LOAD(release_kernel,"clReleaseKernel"); LOAD(release_program,"clReleaseProgram");
    LOAD(release_queue,"clReleaseCommandQueue"); LOAD(release_context,"clReleaseContext");
#undef LOAD
    cl_uint np=0; why="no OpenCL GPU device available";
    if(a.platforms(0,NULL,&np)||!np)goto done;
    platforms=calloc(np,sizeof *platforms);if(!platforms){why="platform allocation failed";goto done;}
    if(a.platforms(np,platforms,NULL))goto done;
    for(cl_uint i=0;i<np;i++){if(a.devices(platforms[i],UINT64_C(1)<<2,1,&dev,NULL)==0&&dev)break;dev=NULL;}
    if(!dev)goto done;
    why="OpenCL context or queue creation failed";
    ctx=a.context(NULL,1,&dev,NULL,NULL,&e);if(!ctx||e)goto done;
    q=a.queue(ctx,dev,0,&e);if(!q||e)goto done;
    why="OpenCL program creation failed";
    const char *code=source;prog=a.program(ctx,1,&code,NULL,&e);if(!prog||e)goto done;
    why="OpenCL PSF kernel compilation failed";
    if(a.build(prog,1,&dev,"-cl-std=CL1.2",NULL,NULL)){
        char log[4096]={0};if(!a.build_info(prog,dev,0x1183,sizeof log-1,log,NULL))fprintf(stderr,"OpenCL build: %s\n",log);goto done;
    }
    kernel=a.kernel(prog,"airy",&e);if(!kernel||e)goto done;
    int n=(int)ceil(3*radius),side=2*n+1;size_t count=(size_t)w*h,bytes=count*3*sizeof(float),kbytes=(size_t)side*side*sizeof(float);
    why="PSF staging allocation failed";pixels=malloc(bytes);k=malloc(kbytes);if(!pixels||!k)goto done;
    why="HDR value outside float32 range";
    for(size_t i=0;i<count*3;i++){if(!isfinite(rgb[i])||fabs(rgb[i])>FLT_MAX)goto done;pixels[i]=(float)rgb[i];}
    double total_d=0;for(int y=-n;y<=n;y++)for(int x=-n;x<=n;x++){double z=3.831705970*hypot(x,y)/radius,v=z>1e-10?2*j1(z)/z:1;float value=(float)(v*v);k[(y+n)*side+x+n]=value;total_d+=value;}
    float total=(float)total_d;
    why="OpenCL buffer allocation failed";
    /* CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, CL_MEM_WRITE_ONLY. */
    in=a.buffer(ctx,(UINT64_C(1)<<2)|(UINT64_C(1)<<5),bytes,pixels,&e);if(!in||e)goto done;
    weights=a.buffer(ctx,(UINT64_C(1)<<2)|(UINT64_C(1)<<5),kbytes,k,&e);if(!weights||e)goto done;
    out=a.buffer(ctx,UINT64_C(1)<<1,bytes,NULL,&e);if(!out||e)goto done;
    why="OpenCL kernel argument setup failed";
    if(a.arg(kernel,0,sizeof in,&in)||a.arg(kernel,1,sizeof weights,&weights)||a.arg(kernel,2,sizeof out,&out)||
       a.arg(kernel,3,sizeof w,&w)||a.arg(kernel,4,sizeof h,&h)||a.arg(kernel,5,sizeof n,&n)||a.arg(kernel,6,sizeof total,&total))goto done;
    why="OpenCL PSF execution failed";
    if(a.launch(q,kernel,1,NULL,&count,NULL,0,NULL,NULL)||a.read(q,out,1,0,bytes,pixels,0,NULL,NULL))goto done;
    why="OpenCL PSF produced non-finite output";for(size_t i=0;i<count*3;i++)if(!isfinite(pixels[i]))goto done;
    for(size_t i=0;i<count*3;i++)rgb[i]=pixels[i];
    ok=1;why="OpenCL GPU PSF (float32)";
done:
    if(q)a.finish(q);
    if(out)a.release_mem(out);
    if(weights)a.release_mem(weights);
    if(in)a.release_mem(in);
    if(kernel)a.release_kernel(kernel);
    if(prog)a.release_program(prog);
    if(q)a.release_queue(q);
    if(ctx)a.release_context(ctx);
    free(platforms);free(k);free(pixels);dlclose(lib);message(error,error_size,why);return ok;
}
int wr_kerr_gpu_progress(const wr_blackhole *b,const wr_camera *cam,wr_vec3 sky,int spp,int device,int fp32,const char *path,double *rgb,char *error,size_t error_size,int batch,wr_gpu_progress callback,void *user){
    if(batch<1||!b||!cam||!rgb||!path||cam->width<1||cam->height<1||spp<1||device<0||cam->type!=WR_CAM_PINHOLE||!b->relativistic||!b->physical_disk||!b->nt_disk||b->thickness<=0||b->snapshot||b->snapshot_next||b->starfield||b->galaxy||b->jet||b->synchrotron||b->plasma_tau||wr_v3_len2(b->observer_beta)>0){message(error,error_size,"GPU supports static-observer thermal NT disk, pinhole RGB, no snapshot/stars/jets/nonthermal plasma");return 0;}
    int w=cam->width,h=cam->height;
    if((size_t)w>SIZE_MAX/((size_t)h*3*sizeof(double))){message(error,error_size,"image too large");return 0;}
    void *lib=dlopen("libOpenCL.so.1",RTLD_NOW|RTLD_LOCAL);
    if(!lib){message(error,error_size,"OpenCL loader unavailable");return 0;}
    struct api a={0}; cl_context ctx=NULL; cl_queue q=NULL; cl_program prog=NULL; cl_kernel kernel=NULL;
    cl_mem in=NULL,out=NULL; void *pixels=NULL; char *code=NULL; FILE *f=NULL; cl_device *devs=NULL;
    cl_platform *platforms=NULL; cl_device dev=NULL; cl_int e=0; int ok=0;
    const char *why="OpenCL 1.2 entry point unavailable";
#define LOAD(member,name) do {void *p=dlsym(lib,name);_Static_assert(sizeof a.member==sizeof p,"POSIX function pointer size");if(!p)goto done;memcpy(&a.member,&p,sizeof p);}while(0)
    LOAD(device_info,"clGetDeviceInfo"); LOAD(platforms,"clGetPlatformIDs"); LOAD(devices,"clGetDeviceIDs"); LOAD(context,"clCreateContext");
    LOAD(queue,"clCreateCommandQueue"); LOAD(program,"clCreateProgramWithSource"); LOAD(build,"clBuildProgram");
    LOAD(build_info,"clGetProgramBuildInfo"); LOAD(kernel,"clCreateKernel"); LOAD(buffer,"clCreateBuffer");
    LOAD(arg,"clSetKernelArg"); LOAD(launch,"clEnqueueNDRangeKernel"); LOAD(read,"clEnqueueReadBuffer");
    LOAD(finish,"clFinish");LOAD(release_mem,"clReleaseMemObject"); LOAD(release_kernel,"clReleaseKernel"); LOAD(release_program,"clReleaseProgram");
    LOAD(release_queue,"clReleaseCommandQueue"); LOAD(release_context,"clReleaseContext");
#undef LOAD
    cl_uint np=0;why="no OpenCL GPU device available";
    if(a.platforms(0,NULL,&np)||!np)goto done;
    platforms=calloc(np,sizeof *platforms);if(!platforms)goto done;
    if(a.platforms(np,platforms,NULL))goto done;
    int remaining=device;
    for(cl_uint i=0;i<np;i++){cl_uint nd=0;if(a.devices(platforms[i],UINT64_C(1)<<2,0,NULL,&nd)||!nd)continue;
        if((unsigned)remaining>=nd){remaining-=(int)nd;continue;}
        devs=calloc(nd,sizeof *devs);if(!devs||a.devices(platforms[i],UINT64_C(1)<<2,nd,devs,NULL))goto done;dev=devs[remaining];break;}
    if(!dev)goto done;
    char name[256]={0};a.device_info(dev,0x102B,sizeof name-1,name,NULL);
    cl_bits fp=0;why="selected GPU lacks OpenCL FP64 support";
    if(!fp32&&(a.device_info(dev,0x1032,sizeof fp,&fp,NULL)||!fp))goto done;
    fprintf(stderr,"OpenCL ray tracing device %d: %s (%s)\n",device,name,fp32?"experimental FP32":"FP64");
    why="cannot open kernels/kerr_thermal.cl (run from project root or use --gpu-kernel)";
    f=fopen(path,"rb");if(!f)goto done;
    if(fseek(f,0,SEEK_END))goto done;
    long n=ftell(f);if(n<1||n>1000000||fseek(f,0,SEEK_SET))goto done;
    code=malloc((size_t)n+1);if(!code||fread(code,1,(size_t)n,f)!=(size_t)n)goto done;code[n]=0;fclose(f);f=NULL;
    why="OpenCL context/queue creation failed";
    ctx=a.context(NULL,1,&dev,NULL,NULL,&e);if(!ctx||e)goto done;
    q=a.queue(ctx,dev,0,&e);if(!q||e)goto done;
    why="OpenCL kernel compilation failed";const char *src=code;prog=a.program(ctx,1,&src,NULL,&e);if(!prog||e)goto done;
    if(a.build(prog,1,&dev,fp32?"-cl-std=CL1.2 -DWR_GPU_FP32 -cl-single-precision-constant":"-cl-std=CL1.2",NULL,NULL)){size_t len=0;a.build_info(prog,dev,0x1183,0,NULL,&len);char *log=calloc(len+1,1);if(log){a.build_info(prog,dev,0x1183,len,log,NULL);fprintf(stderr,"OpenCL build: %s\n",log);free(log);}goto done;}
    kernel=a.kernel(prog,"kerr_render",&e);if(!kernel||e)goto done;
    double params[WR_KERR_PARAM_COUNT];float params32[WR_KERR_PARAM_COUNT];pack_kerr(params,b,cam,sky);
    if(fp32)for(size_t i=0;i<WR_KERR_PARAM_COUNT;i++){params32[i]=(float)params[i];if(!isfinite(params32[i])){why="parameter out of FP32 range";goto done;}}
    size_t scalar=fp32?sizeof(float):sizeof(double);
    size_t count=(size_t)w*h,chunk=count<4096?count:4096,bytes=chunk*3*scalar;
    why="OpenCL buffer allocation failed";pixels=malloc(bytes);if(!pixels)goto done;
    in=a.buffer(ctx,(UINT64_C(1)<<2)|(UINT64_C(1)<<5),WR_KERR_PARAM_COUNT*scalar,fp32?(void*)params32:(void*)params,&e);if(!in||e)goto done;
    out=a.buffer(ctx,UINT64_C(1)<<1,bytes,NULL,&e);if(!out||e)goto done;
    why="OpenCL argument setup failed";
    if(a.arg(kernel,0,sizeof in,&in)||a.arg(kernel,1,sizeof out,&out)||a.arg(kernel,2,sizeof w,&w)||a.arg(kernel,3,sizeof h,&h))goto done;
    why="OpenCL ray tracing execution failed";
    for(int start=0;start<spp;){int take=spp-start<batch?spp-start:batch;
        if(a.arg(kernel,4,sizeof take,&take)||a.arg(kernel,6,sizeof start,&start))goto done;
        for(size_t offset=0;offset<count;offset+=chunk){size_t work=count-offset<chunk?count-offset:chunk;uint64_t off=offset;
        if(a.arg(kernel,5,sizeof off,&off)||a.launch(q,kernel,1,NULL,&work,NULL,0,NULL,NULL)||a.read(q,out,1,0,work*3*scalar,pixels,0,NULL,NULL))goto done;
        for(size_t j=0;j<work*3;j++){double v=fp32?((float*)pixels)[j]:((double*)pixels)[j];if(!isfinite(v)){why="nonfinite GPU pixel";goto done;}size_t idx=offset*3+j;rgb[idx]=start?rgb[idx]+(v-rgb[idx])*((double)take/(start+take)):v;}
        }
        start+=take;if(callback&&!callback(rgb,w,h,start,user)){why="progress callback cancelled or failed";goto done;}
    }
    ok=1;why="OpenCL GPU Kerr geodesics and thermal radiative transfer completed";
done:
    if(q)a.finish(q);
    if(out)a.release_mem(out);
    if(in)a.release_mem(in);
    if(kernel)a.release_kernel(kernel);
    if(prog)a.release_program(prog);
    if(q)a.release_queue(q);
    if(ctx)a.release_context(ctx);
    if(f)fclose(f);
    free(code);free(platforms);free(devs);free(pixels);dlclose(lib);message(error,error_size,why);return ok;
}

#else
int wr_airy_psf_gpu(double *rgb,int w,int h,double radius,char *error,size_t error_size){
    (void)rgb;(void)w;(void)h;(void)radius;message(error,error_size,"OpenCL runtime loader supported on Linux only");return 0;
}
int wr_kerr_gpu_progress(const wr_blackhole *b,const wr_camera *cam,wr_vec3 sky,int spp,int device,int fp32,const char *path,double *rgb,char *error,size_t error_size,int batch,wr_gpu_progress callback,void *user){(void)batch;(void)callback;(void)user;(void)b;(void)cam;(void)sky;(void)spp;(void)device;(void)fp32;(void)path;(void)rgb;message(error,error_size,"OpenCL loader supported on Linux only");return 0;}
#endif

int wr_kerr_gpu(const wr_blackhole *b,const wr_camera *cam,wr_vec3 sky,int spp,int device,int fp32,const char *path,double *rgb,char *error,size_t error_size){return wr_kerr_gpu_progress(b,cam,sky,spp,device,fp32,path,rgb,error,error_size,spp,NULL,NULL);}
