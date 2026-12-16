/* Unified renderer CLI; see usage below. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include "wr_render.h"
#include "wr_phase10.h"
#include "wr_phase11.h"
#include "wr_gpu.h"
#include "wr_optics.h"

/* Linear RGB floating-point master, PFM, explicitly little endian. */
static int write_pfm(const char *path,const double *rgb,int w,int h) {
    FILE *f=fopen(path,"wb"); if(!f)return 0;
    fprintf(f,"PF\n%d %d\n-1.0\n",w,h);
    for(int y=h-1;y>=0;y--) for(int x=0;x<w*3;x++) {
        float v=(float)rgb[(size_t)y*w*3+x]; unsigned char b[4];
        unsigned int u; memcpy(&u,&v,4);
        for(int k=0;k<4;k++)b[k]=(unsigned char)(u>>(8*k));
        if(fwrite(b,1,4,f)!=4){fclose(f);return 0;}
    }
    return fclose(f)==0;
}
/* Publish completed passes atomically; never filter the accumulation buffer. */
struct preview_state { const char *path; double exposure,bloom,glare; int filmic; };
static int publish_preview(const double *rgb,int w,int h,int completed,void *user){
    struct preview_state *s=user; size_t n=(size_t)w*h*3; double *copy=malloc(n*sizeof *copy);
    size_t len=strlen(s->path)+5;char *tmp=malloc(len);if(!copy||!tmp){free(copy);free(tmp);return 0;}
    memcpy(copy,rgb,n*sizeof *copy);snprintf(tmp,len,"%s.tmp",s->path);
    int ok=(!s->bloom||wr_render_bloom(copy,w,h,s->bloom))&&(!s->glare||wr_anamorphic_glare(copy,w,h,s->glare));
    if(ok)ok=s->filmic?wr_render_write_ppm_filmic(copy,w,h,s->exposure,tmp):wr_render_write_ppm(copy,w,h,s->exposure,tmp);
    if(ok)ok=rename(tmp,s->path)==0;
    if(!ok)remove(tmp);else {printf("progress %d\n",completed);fflush(stdout);}
    free(copy);free(tmp);return ok;
}
int main(int argc, char **argv)
{
    if (argc < 3) { fprintf(stderr, "usage: %s scene out.ppm [--gr-filter DEPTH TOL] [--spp N] [--size W H] [--exposure X] [--filmic] [--depth N] [--cache FILE] [--integrator rgb|spectral] [--wave cached|direct|adaptive] [--cache-step METRES] [--wave-tol FRACTION] [--view PX PY PZ TX TY TZ VFOV_DEG] [--backend cpu|opencl] [--device N] [--gpu-fp32] [--gpu-kernel PATH] [--rk45] [--psf R|--gpu-psf R]\n", argv[0]); return 2; }
    if (!getenv("OMP_SCHEDULE")) omp_set_schedule(omp_sched_dynamic,2);
    char err[256]; wr_scene s; wr_render r;
    if (!wr_render_load(argv[1], &s, &r, err, sizeof err)) { fprintf(stderr, "scene error: %s\n", err); return 1; }
    int gpu_render=0, device=0, gpu_fp32=0, progressive=0; const char *preview=NULL; const char *gpu_kernel="kernels/kerr_thermal.cl";
    int W = 0, H = 0, adaptive=0, filmic=0, gpu_psf=0; double tol=.005; const char *cachef = NULL, *hdr=NULL, *stokes_path=NULL; double stokes_lambda=550e-9;
    double glare=0, psf=0, lo=0,hi=0, orbit[3]={0}, shutter=0; int orbit_on=0, spectral_samples=4, temporal=1; const char *band=NULL,*next_snapshot=NULL; double snap_t0=0,snap_t1=0; wr_plasma_grid *next=NULL;
    double view[7]={0}; int have_view=0;
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "--threads") && i+1<argc) { char *end; long n=strtol(argv[++i],&end,10); if(*end||n<1||n>1024)return 2; omp_set_num_threads((int)n); }
        else if (!strcmp(argv[i], "--backend") && i+1<argc) {const char *v=argv[++i];if(!strcmp(v,"opencl"))gpu_render=1;else if(!strcmp(v,"cpu"))gpu_render=0;else return 2;}
        else if (!strcmp(argv[i], "--device") && i+1<argc) {char *end;long d=strtol(argv[++i],&end,10);if(*end||d<0||d>10000)return 2;device=(int)d;}
        else if (!strcmp(argv[i], "--progressive") && i+2<argc) {char *end;long v=strtol(argv[++i],&end,10);if(*end||v<1||v>1024)return 2;progressive=(int)v;preview=argv[++i];}
        else if (!strcmp(argv[i], "--gpu-fp32")) gpu_fp32=1;
        else if (!strcmp(argv[i], "--gpu-kernel") && i+1<argc) gpu_kernel=argv[++i];
        else if (!strcmp(argv[i], "--rk45")) r.bh.rk45=1;
        else if (!strcmp(argv[i], "--band") && i+1<argc) {band=argv[++i];if(!wr_observation_band(band,&lo,&hi))return 2;}
        else if (!strcmp(argv[i], "--frequency") && i+2<argc) {lo=atof(argv[++i]);hi=atof(argv[++i]);if(!(lo>0&&hi>lo&&isfinite(hi)))return 2;band="custom";}
        else if (!strcmp(argv[i], "--band-samples") && i+1<argc) {spectral_samples=atoi(argv[++i]);if(spectral_samples<1||spectral_samples>128)return 2;}
        else if (!strcmp(argv[i], "--orbit") && i+3<argc) {for(int j=0;j<3;j++)orbit[j]=atof(argv[++i]);orbit_on=1;}
        else if (!strcmp(argv[i], "--observer-beta") && i+3<argc) {double b[3];for(int j=0;j<3;j++)b[j]=atof(argv[++i]);r.bh.observer_beta=wr_v3(b[0],b[1],b[2]);if(!(wr_v3_len2(r.bh.observer_beta)<1))return 2;}
        else if (!strcmp(argv[i], "--shutter") && i+2<argc) {shutter=atof(argv[++i]);temporal=atoi(argv[++i]);if(!isfinite(shutter)||shutter<0||temporal<1||temporal>64)return 2;}
        else if ((!strcmp(argv[i], "--psf")||!strcmp(argv[i], "--gpu-psf")) && i+1<argc) {gpu_psf=!strcmp(argv[i],"--gpu-psf");psf=atof(argv[++i]);if(!(psf>0&&psf<=8))return 2;}
        else if (!strcmp(argv[i], "--snapshot-next") && i+3<argc) {next_snapshot=argv[++i];snap_t0=atof(argv[++i]);snap_t1=atof(argv[++i]);if(!(isfinite(snap_t0)&&isfinite(snap_t1)&&snap_t1>snap_t0))return 2;}
        else if (!strcmp(argv[i], "--jet") && i+1<argc) {r.bh.jet=atof(argv[++i]);if(!(r.bh.jet>=0&&r.bh.jet<=10))return 2;}
        else if (!strcmp(argv[i], "--hotspot") && i+1<argc) {r.bh.hotspot=atof(argv[++i]);if(!(r.bh.hotspot>=0&&r.bh.hotspot<=10))return 2;}
        else if (!strcmp(argv[i], "--glare") && i+1<argc) {glare=atof(argv[++i]);if(!isfinite(glare)||glare<0||glare>1)return 2;}
        else if (!strcmp(argv[i], "--snapshot") && i+1<argc) {
            if(!r.have_blackhole) return 2;
            if(!r.snapshot) r.snapshot=malloc(sizeof *r.snapshot);
            if(!r.snapshot || !wr_plasma_load(r.snapshot,argv[++i])) {fprintf(stderr,"invalid plasma snapshot\n");free(r.snapshot);return 2;}
            r.bh.snapshot=r.snapshot;
        }
        else if (!strcmp(argv[i], "--time") && i+1<argc) { r.bh.time=atof(argv[++i]); if(!isfinite(r.bh.time)) return 2; }
        else if (!strcmp(argv[i], "--stokes") && i+2<argc) { stokes_path=argv[++i]; stokes_lambda=atof(argv[++i])*1e-9; if(!(stokes_lambda>0 && isfinite(stokes_lambda))) return 2; }
        else if (!strcmp(argv[i], "--filmic")) filmic=1;
        else if (!strcmp(argv[i], "--hdr") && i+1<argc) hdr=argv[++i];
        else if (!strcmp(argv[i], "--gr-filter") && i+2<argc) { r.gr_filter_depth=atoi(argv[++i]); r.gr_filter_tol=atof(argv[++i]); if(r.gr_filter_depth<1 || r.gr_filter_depth>5 || !isfinite(r.gr_filter_tol) || r.gr_filter_tol<=0 || r.gr_filter_tol>1) {fprintf(stderr,"invalid GR filter settings\n");return 2;} }
        else if (!strcmp(argv[i], "--spp") && i + 1 < argc) r.spp = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--size") && i + 2 < argc) { W = atoi(argv[++i]); H = atoi(argv[++i]); }
        else if (!strcmp(argv[i], "--exposure") && i + 1 < argc) r.exposure = atof(argv[++i]);
        else if (!strcmp(argv[i], "--integrator") && i+1<argc) { const char *m=argv[++i]; if(!strcmp(m,"spectral")) r.spectral_mode=1; else if(!strcmp(m,"rgb")) r.spectral_mode=0; else { fprintf(stderr,"integrator must be rgb or spectral\n"); return 2; } }
        else if (!strcmp(argv[i], "--wave") && i+1<argc) { const char *m=argv[++i]; if(!strcmp(m,"direct")) {r.direct_wave=1;adaptive=0;} else if(!strcmp(m,"cached")) {r.direct_wave=0;adaptive=0;} else if(!strcmp(m,"adaptive")) {r.direct_wave=0;adaptive=1;} else { fprintf(stderr,"wave mode must be cached, direct or adaptive\n"); return 2; } }
        else if (!strcmp(argv[i], "--wave-tol") && i+1<argc) tol=atof(argv[++i]);
        else if (!strcmp(argv[i], "--cache-step") && i+1<argc) { double step=atof(argv[++i]); double nu=ceil(2*r.wave.hu/step),nv=ceil(2*r.wave.hv/step); if(!r.have_wave || !(step>0) || !isfinite(step) || !(nu>=2 && nv>=1 && nu*nv<=4e6)) { fprintf(stderr,"invalid cache step\n"); return 2; } r.wave.step=step; r.wave.nu=(int)nu; r.wave.nv=(int)nv; }
        else if (!strcmp(argv[i], "--cache") && i + 1 < argc) cachef = argv[++i];
        else if (!strcmp(argv[i], "--view") && i+7<argc) {
            for(int j=0;j<7;j++){char *end;view[j]=strtod(argv[++i],&end);if(*end||!isfinite(view[j])){fprintf(stderr,"invalid view parameter\n");return 2;}} have_view=1;
        }
        else if (!strcmp(argv[i], "--depth") && i + 1 < argc) r.depth = atoi(argv[++i]);
        else { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    if(!isfinite(tol) || tol<=0 || tol>1) {fprintf(stderr,"invalid wave tolerance\n");return 2;}
    r.adaptive_tol=adaptive?tol:0;
    if(r.gr_filter_depth && (!r.have_blackhole || r.spectral_mode || s.camera.type!=WR_CAM_PINHOLE)) {fprintf(stderr,"GR filter requires RGB pinhole black-hole rendering\n");return 2;}
    if (!s.has_camera || r.spp<1 || r.depth<1 || W<0 || H<0 || ((W==0)!=(H==0)) || !isfinite(r.exposure) || r.exposure<=0) { fprintf(stderr,"invalid camera or render settings\n"); return 2; }
    if (W > 0 && s.has_camera) { double ar = (double)W / H; s.camera.width = W; s.camera.height = H; (void)ar; s.camera.tan_half_h = s.camera.tan_half_v * ar; }
    if(have_view && !wr_camera_pinhole(&s.camera,wr_v3(view[0],view[1],view[2]),wr_v3(view[3],view[4],view[5]),wr_v3(0,1,0),view[6]*WR_PI/180,s.camera.width,s.camera.height)) {fprintf(stderr,"invalid view camera\n");return 2;}
    if((band||orbit_on||next_snapshot||r.bh.jet||r.bh.hotspot||wr_v3_len2(r.bh.observer_beta)>0||temporal>1)&&!r.have_blackhole)return 2;
    if(stokes_path&&(wr_v3_len2(r.bh.observer_beta)>0||temporal>1||r.bh.jet>0)){fprintf(stderr,"Stokes export does not support moving observers, shutter integration or jets yet\n");return 2;}
    if(band&&r.gr_filter_depth){fprintf(stderr,"band mode uses uniform pixel sampling, not GR filter\n");return 2;}
    if(orbit_on&&!wr_orbit_camera(&s.camera,&s.camera,r.bh.center,r.bh.axis,orbit[0]*r.bh.mass,orbit[1]*WR_PI/180,orbit[2]*WR_PI/180))return 2;
    if(next_snapshot){next=malloc(sizeof *next);if(!next||!r.snapshot||!wr_plasma_load(next,next_snapshot)||next->n!=r.snapshot->n||next->extent!=r.snapshot->extent||next->has_velocity!=r.snapshot->has_velocity){fprintf(stderr,"incompatible snapshot pair\n");free(next);return 2;}r.bh.snapshot_next=next;r.bh.snapshot_time0=snap_t0;r.bh.snapshot_time1=snap_t1;}
    if(gpu_render && (!r.have_blackhole||r.have_wave||r.spectral_mode||band||stokes_path||temporal>1||r.gr_filter_depth)){fprintf(stderr,"OpenCL backend supports uniform-spp thermal RGB black-hole scenes only; no silent CPU fallback\n");return 2;}
    if(progressive&&(!gpu_render||psf>0||!strcmp(preview,argv[2])||(hdr&&!strcmp(preview,hdr)))){fprintf(stderr,"progressive mode requires GPU, distinct preview path and no PSF\n");return 2;}
    double t0 = omp_get_wtime();
    if (r.direct_wave) cachef=NULL;
    if (r.have_wave && cachef && wr_wave_cache_load(&r, cachef)) printf("wave cache loaded from %s (peak luminance %.3g W/m^2)\n", cachef, r.wave.peak_Y);
    else if (r.have_wave) {
        if (!wr_render_build_wave(&s, &r, err, sizeof err)) { fprintf(stderr, "wave error: %s\n", err); return 1; }
        if (cachef && !wr_wave_cache_save(&r, cachef)) fprintf(stderr,"warning: cannot save wave cache %s\n",cachef);
        if(adaptive) printf("adaptive exact evaluations %zu / %zu\n",r.wave_evaluations,(size_t)r.wave.nu*r.wave.nv);
        if(r.direct_wave) printf("direct wave evaluation enabled\n");
        else printf("wave cache %dx%d, peak luminance %.3g W/m^2, %.1f s\n", r.wave.nu, r.wave.nv, r.wave.peak_Y, omp_get_wtime()-t0);
    }
    int w = s.camera.width, h = s.camera.height;
    if(stokes_path) {
        if(!r.have_blackhole) return 2;
        wr_stokes *data=calloc((size_t)w*h,sizeof *data); if(!data) return 1;
        #pragma omp parallel for schedule(runtime)
        for(int y=0;y<h;y++) for(int x=0;x<w;x++) data[(size_t)y*w+x]=wr_blackhole_trace_stokes(&r.bh,wr_camera_ray(&s.camera,x,y,.5,.5,.5,.5),r.sky,stokes_lambda);
        FILE *f=fopen(stokes_path,"w"); if(!f){free(data);return 1;}
        fprintf(f,"x,y,I,Q,U,V\n");
        for(int y=0;y<h;y++) for(int x=0;x<w;x++) {wr_stokes a=data[(size_t)y*w+x];fprintf(f,"%d,%d,%.12g,%.12g,%.12g,%.12g\n",x,y,a.I,a.Q,a.U,a.V);}
        int ok=fclose(f)==0; free(data); if(!ok)return 1;
    }
    double *rgb = malloc((size_t)w * h * 3 * sizeof *rgb);
    if (!rgb) { fprintf(stderr,"out of memory\n"); return 1; }
    t0 = omp_get_wtime();
    if(gpu_render){
        struct preview_state state={preview,r.exposure,r.bloom,glare,filmic};
        if(!wr_kerr_gpu_progress(&r.bh,&s.camera,r.sky,r.spp,device,gpu_fp32,gpu_kernel,rgb,err,sizeof err,progressive?progressive:r.spp,progressive?publish_preview:NULL,&state)){fprintf(stderr,"GPU render failed: %s\n",err);free(rgb);return 1;}
        fprintf(stderr,"%s; CPU post-processing only\n",err);
    }else if(band){
        double peak=0;
        #pragma omp parallel for schedule(runtime) reduction(max:peak)
        for(int y=0;y<h;y++)for(int x=0;x<w;x++){double v=0;for(int t=0;t<temporal;t++){wr_blackhole bh=r.bh;bh.time+=shutter*((t+.5)/temporal-.5);for(int k=0;k<r.spp;k++){double jx=(k+.5)/r.spp,jy=r.spp==1?.5:fmod((k+.5)*.618033988749895,1);v+=wr_observe_ray(&bh,wr_camera_ray(&s.camera,x,y,jx,jy,.5,.5),r.sky,lo,hi,spectral_samples);}}v/=((double)temporal*r.spp);size_t i=((size_t)y*w+x)*3;rgb[i]=rgb[i+1]=rgb[i+2]=v;peak=fmax(peak,v);}
        printf("band %s %.9g..%.9g Hz, normalized mean I_nu peak %.9g\n",band,lo,hi,peak);
        if(hdr&&!write_pfm(hdr,rgb,w,h))return 1;
        hdr=NULL;
        /* Explicit display normalization; raw band radiance remains in PFM. */
        if(peak>0)for(size_t i=0;i<(size_t)w*h*3;i++)rgb[i]/=peak;
    }else if(temporal>1){double *tmp=malloc((size_t)w*h*3*sizeof *tmp);if(!tmp)return 1;memset(rgb,0,(size_t)w*h*3*sizeof *rgb);double time=r.bh.time;for(int t=0;t<temporal;t++){r.bh.time=time+shutter*((t+.5)/temporal-.5);if(!wr_render_image(&s,&r,tmp,err,sizeof err)){free(tmp);return 1;}for(size_t i=0;i<(size_t)w*h*3;i++)rgb[i]+=tmp[i]/temporal;}r.bh.time=time;free(tmp);
    }else if (!wr_render_image(&s, &r, rgb, err, sizeof err)) { fprintf(stderr, "render error: %s\n", err); return 1; }
    if(r.gr_filter_depth) printf("rendered %dx%d with adaptive GR filter depth %d in %.1f s\n",w,h,r.gr_filter_depth,omp_get_wtime()-t0);
    else printf("rendered %dx%d at %d spp in %.1f s\n", w, h, r.spp, omp_get_wtime()-t0);
    if(psf>0){
        int done=0; if(gpu_psf){char reason[160];done=wr_airy_psf_gpu(rgb,w,h,psf,reason,sizeof reason);fprintf(stderr,"%s%s\n",reason,done?"":"; using CPU PSF");}
        if(!done&&!wr_airy_psf(rgb,w,h,psf))return 1;
    }
    if (r.bloom > 0.0 && !wr_render_bloom(rgb, w, h, r.bloom)) { fprintf(stderr, "bloom failed\n"); free(rgb); wr_render_free(&r); wr_scene_free(&s); return 1; }
    if(glare>0 && !wr_anamorphic_glare(rgb,w,h,glare))return 1;
    if(hdr && !write_pfm(hdr,rgb,w,h)) { fprintf(stderr,"HDR write failed\n"); return 1; }
    if (!(filmic ? wr_render_write_ppm_filmic(rgb, w, h, r.exposure, argv[2]) : wr_render_write_ppm(rgb, w, h, r.exposure, argv[2]))) { fprintf(stderr, "cannot write %s\n", argv[2]); return 1; }
    free(next);free(rgb); wr_render_free(&r); wr_scene_free(&s);
    return 0;
}
