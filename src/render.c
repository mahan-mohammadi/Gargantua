/* render.c - see wr_render.h. */
#include <math.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "wr_render.h"
#include "wr_transport.h"
#include "wr_sceneio.h"
#include "wr_optics.h"
#include "wr_sum.h"
#include "wr_film.h"

#define CAUSTIC_CLAMP 0.6    /* max radiance (per colour channel) a caustic path may add */
#define EPS_T 1e-7           /* secondary-ray start offset along the ray, m */

/* ------------------------------------------------------------------ colour */
static double lobe(double l, double mu, double s1, double s2) { double t = (l - mu) / (l < mu ? s1 : s2); return exp(-0.5 * t * t); }
void wr_cie_xyz(double lambda, double *x, double *y, double *z)
{
    double l = lambda * 1e9;
    *x = 1.056 * lobe(l, 599.8, 37.9, 31.0) + 0.362 * lobe(l, 442.0, 16.0, 26.7) - 0.065 * lobe(l, 501.1, 20.4, 26.2);
    *y = 0.821 * lobe(l, 568.8, 46.9, 40.5) + 0.286 * lobe(l, 530.9, 16.3, 31.1);
    *z = 1.217 * lobe(l, 437.0, 11.8, 36.0) + 0.681 * lobe(l, 459.0, 26.0, 13.8);
}
wr_vec3 wr_xyz_to_srgb_linear(double x, double y, double z)
{
    return wr_v3(3.2404542 * x - 1.5371385 * y - 0.4985314 * z,
                -0.9692660 * x + 1.8760108 * y + 0.0415560 * z,
                 0.0556434 * x - 0.2040259 * y + 1.0572252 * z);
}

/* ------------------------------------------------------------------ rng */
static inline unsigned long long splitmix(unsigned long long *s)
{
    unsigned long long z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static inline double rnd(unsigned long long *s) { return (double)(splitmix(s) >> 11) * (1.0 / 9007199254740992.0); }

/* ------------------------------------------------------------------ parsing */
static int fail(char *err, size_t n, int line, const char *msg, const char *tok)
{ if (err && n) snprintf(err, n, "line %d: %s%s%s", line, msg, tok ? ": " : "", tok ? tok : ""); return 0; }

static int is_render_kw(const char *t)
{ return !strcmp(t, "pbr") || !strcmp(t, "wave") || !strcmp(t, "exposure") || !strcmp(t, "bloom") || !strcmp(t, "spp") || !strcmp(t, "depth") || !strcmp(t, "sky") || !strcmp(t, "blackhole"); }

static int getd(char **tok, int n, int *i, double *out, int cnt)
{ if (*i + cnt > n) return 0; for (int k = 0; k < cnt; k++) { char *e; out[k] = strtod(tok[*i + k], &e); if (*e || !isfinite(out[k])) return 0; } *i += cnt; return 1; }

void wr_render_free(wr_render *r)
{ if (!r) return; for (int i=0;i<r->nlines;i++) wr_transport_free(&r->lines[i]); free(r->lines); free(r->line_xyz); free(r->mat); free(r->lamps); free(r->wave.rgb); free(r->wave.spectral); free(r->snapshot); memset(r, 0, sizeof *r); }

int wr_render_parse(const char *text, const char *base_dir, wr_scene *s, wr_render *r, char *err, size_t errlen)
{
    memset(r, 0, sizeof *r);
    size_t len = strlen(text);
    char *plain = malloc(len + 1), *rl = malloc(len + 1);
    if (!plain || !rl) { free(plain); free(rl); return fail(err, errlen, 0, "out of memory", NULL); }
    memcpy(plain, text, len + 1); memcpy(rl, text, len + 1);
    /* split: render lines are blanked in `plain` (kept as empty lines so numbers stay right) and kept alone in `rl` */
    for (char *p = plain, *q = rl; *p; ) {
        char *e = strchr(p, '\n'); size_t L = e ? (size_t)(e - p) : strlen(p);
        char *c = memchr(p, '#', L); size_t Lc = c ? (size_t)(c - p) : L;
        size_t a = 0; while (a < Lc && (p[a] == ' ' || p[a] == '\t' || p[a] == '\r')) a++;
        size_t b = a; while (b < Lc && p[b] != ' ' && p[b] != '\t' && p[b] != '\r') b++;
        char kw[16] = {0}; if (b - a < sizeof kw) memcpy(kw, p + a, b - a);
        int rend = is_render_kw(kw);
        if (rend) memset(p, ' ', Lc); else memset(q, ' ', L);
        p += L + (e ? 1 : 0); q += L + (e ? 1 : 0);
    }
    int ok = wr_scene_parse(plain, base_dir, s, err, errlen);
    free(plain);
    if (!ok) { free(rl); return 0; }

    int no = s->nobj;
    r->mat = calloc((size_t)(no ? no : 1), sizeof *r->mat); r->nmat = no;
    r->exposure = 1.0; r->bloom = 0.0; r->spp = 16; r->depth = 6; r->sky = wr_v3_zero();
    for (int i = 0; i < no; i++) { r->mat[i].kind = WR_PBR_DIFFUSE; r->mat[i].albedo = wr_v3(0.5, 0.5, 0.5); r->mat[i].rough = 0.5; }

    int lineno = 0;
    memcpy(rl, text, len + 1);
    for (char *p = rl; ; ) {
        char *e = strchr(p, '\n'); if (e) *e = 0;
        lineno++;
        char *c = strchr(p, '#'); if (c) *c = 0;
        char *tok[256]; int n = 0, sv = 0; char *sp = NULL;
        for (char *t = strtok_r(p, " \t\r", &sp); t && n < 256; t = strtok_r(NULL, " \t\r", &sp)) tok[n++] = t;
        (void)sv;
        if (n > 0 && is_render_kw(tok[0])) {
            double d[8]; int i = 1;
            if (!strcmp(tok[0], "exposure")) { if (!getd(tok, n, &i, d, 1) || d[0] <= 0) { wr_render_free(r); wr_scene_free(s); free(rl); return fail(err, errlen, lineno, "bad exposure", NULL); } r->exposure = d[0]; }
            else if (!strcmp(tok[0], "bloom")) { if (!getd(tok, n, &i, d, 1) || d[0] < 0) { wr_render_free(r); wr_scene_free(s); free(rl); return fail(err, errlen, lineno, "bad bloom", NULL); } r->bloom = d[0]; }
            else if (!strcmp(tok[0], "blackhole")) {
                wr_blackhole bh;
                wr_blackhole_default(&bh);
                const char *why = NULL;
                i = 1;
                while (i < n && !why) {
                    const char *k = tok[i++];
                    if (!strcmp(k, "center")) { if (!getd(tok, n, &i, d, 3)) why = "bad center"; else bh.center = wr_v3(d[0], d[1], d[2]); }
                    else if (!strcmp(k, "axis")) { if (!getd(tok, n, &i, d, 3)) why = "bad axis"; else bh.axis = wr_v3(d[0], d[1], d[2]); }
                    else if (!strcmp(k, "mass")) { if (!getd(tok, n, &i, d, 1)) why = "bad mass"; else bh.mass = d[0]; }
                    else if (!strcmp(k, "spin")) { if (!getd(tok, n, &i, d, 1)) why = "bad spin"; else bh.spin = d[0]; }
                    else if (!strcmp(k, "disk_inner")) { if (!getd(tok, n, &i, d, 1)) why = "bad disk_inner"; else bh.disk_inner = d[0]; }
                    else if (!strcmp(k, "disk_outer")) { if (!getd(tok, n, &i, d, 1)) why = "bad disk_outer"; else bh.disk_outer = d[0]; }
                    else if (!strcmp(k, "temp")) { if (!getd(tok, n, &i, d, 1)) why = "bad temp"; else bh.disk_temp = d[0]; }
                    else if (!strcmp(k, "intensity")) { if (!getd(tok, n, &i, d, 1)) why = "bad intensity"; else bh.disk_intensity = d[0]; }
                    else if (!strcmp(k, "doppler")) { if (!getd(tok, n, &i, d, 1)) why = "bad doppler"; else bh.doppler = d[0]; }
                    else if (!strcmp(k, "max_dist")) { if (!getd(tok, n, &i, d, 1)) why = "bad max_dist"; else bh.max_dist = d[0]; }
                    else if (!strcmp(k, "step_scale")) { if (!getd(tok, n, &i, d, 1)) why = "bad step_scale"; else bh.step_scale = d[0]; }
                    else if (!strcmp(k, "steps")) { if (!getd(tok, n, &i, d, 1) || d[0] < 64) why = "bad steps"; else bh.max_steps = (int)d[0]; }
                    else if (!strcmp(k, "physical_disk")) { if (!getd(tok,n,&i,d,1) || (d[0]!=0 && d[0]!=1)) why="bad physical_disk"; else bh.physical_disk=(int)d[0]; }
                    else if (!strcmp(k, "optical_depth")) { if (!getd(tok,n,&i,d,1)) why="bad optical_depth"; else bh.optical_depth=d[0]; }
                    else if (!strcmp(k, "color_factor")) { if (!getd(tok,n,&i,d,1)) why="bad color_factor"; else bh.color_factor=d[0]; }
                    else if (!strcmp(k, "nt_disk")) { if (!getd(tok,n,&i,d,1) || (d[0]!=0 && d[0]!=1)) why="bad nt_disk"; else bh.nt_disk=(int)d[0]; }
                    else if (!strcmp(k, "time")) { if (!getd(tok,n,&i,d,1)) why="bad time"; else bh.time=d[0]; }
                    else if (!strcmp(k, "turbulence")) { if (!getd(tok,n,&i,d,1)) why="bad turbulence"; else bh.turbulence=d[0]; }
                    else if (!strcmp(k, "synchrotron")) { if (!getd(tok,n,&i,d,1)) why="bad synchrotron"; else bh.synchrotron=d[0]; }
                    else if (!strcmp(k, "plasma_tau")) { if (!getd(tok,n,&i,d,1)) why="bad plasma_tau"; else bh.plasma_tau=d[0]; }
                    else if (!strcmp(k, "plasma_index")) { if (!getd(tok,n,&i,d,1)) why="bad plasma_index"; else bh.plasma_index=d[0]; }
                    else if (!strcmp(k, "cinematic_atmosphere")) { if (!getd(tok,n,&i,d,1)) why="bad cinematic_atmosphere"; else bh.cinematic_atmosphere=d[0]; }
                    else if (!strcmp(k, "cinematic_grazing")) { if (!getd(tok,n,&i,d,1)) why="bad cinematic_grazing"; else bh.cinematic_grazing=d[0]; }
                    else if (!strcmp(k, "cinematic_streams")) { if (!getd(tok,n,&i,d,1)) why="bad cinematic_streams"; else bh.cinematic_streams=d[0]; }
                    else if (!strcmp(k, "cinematic_bands")) { if (!getd(tok,n,&i,d,1)) why="bad cinematic_bands"; else bh.cinematic_bands=d[0]; }
                    else if (!strcmp(k, "filaments")) { if (!getd(tok,n,&i,d,1)) why="bad filaments"; else bh.filaments=d[0]; }
                    else if (!strcmp(k, "corona")) { if (!getd(tok,n,&i,d,1)) why="bad corona"; else bh.corona=d[0]; }
                    else if (!strcmp(k, "ring_refine")) { if (!getd(tok,n,&i,d,1)) why="bad ring_refine"; else bh.ring_refine=d[0]; }
                    else if (!strcmp(k, "galaxy")) { if (!getd(tok,n,&i,d,1)) why="bad galaxy"; else bh.galaxy=d[0]; }
                    else if (!strcmp(k, "faraday")) { if (!getd(tok,n,&i,d,1)) why="bad faraday"; else bh.faraday=d[0]; }
                    else if (!strcmp(k, "thickness")) { if (!getd(tok,n,&i,d,1) || d[0]<0 || d[0]>0.2) why="bad thickness"; else bh.thickness=d[0]; }
                    else if (!strcmp(k, "relativistic")) { if (!getd(tok,n,&i,d,1)) why="bad relativistic"; else bh.relativistic=d[0]!=0; }
                    else if (!strcmp(k, "starfield")) { if (!getd(tok, n, &i, d, 1)) why = "bad starfield"; else bh.starfield = d[0] != 0.0; }
                    else why = "unknown blackhole keyword";
                }
                if (!why && !wr_blackhole_prepare(&bh)) why = "invalid blackhole parameters";
                if (why) { wr_render_free(r); wr_scene_free(s); free(rl); return fail(err, errlen, lineno, why, NULL); }
                r->bh = bh;
                r->have_blackhole = 1;
            }
            else if (!strcmp(tok[0], "spp")) { if (!getd(tok, n, &i, d, 1) || d[0] < 1) { wr_render_free(r); wr_scene_free(s); free(rl); return fail(err, errlen, lineno, "bad spp", NULL); } r->spp = (int)d[0]; }
            else if (!strcmp(tok[0], "depth")) { if (!getd(tok, n, &i, d, 1) || d[0] < 1) { wr_render_free(r); wr_scene_free(s); free(rl); return fail(err, errlen, lineno, "bad depth", NULL); } r->depth = (int)d[0]; }
            else if (!strcmp(tok[0], "sky")) { if (!getd(tok, n, &i, d, 3)) { wr_render_free(r); wr_scene_free(s); free(rl); return fail(err, errlen, lineno, "bad sky", NULL); } r->sky = wr_v3(d[0], d[1], d[2]); }
            else if (!strcmp(tok[0], "pbr")) {
                int bad = 0; const char *why = "bad pbr line";
                if (n < 3) bad = 1;
                int o = bad ? -1 : wr_scene_find_object(s, tok[1]);
                if (!bad && o < 0) { bad = 1; why = "unknown object"; }
                if (!bad) {
                    wr_pbr_mat *m = &r->mat[o]; const char *k = tok[2]; i = 3;
                    if (!strcmp(k, "virtual")) m->kind = WR_PBR_VIRTUAL;
                    else if (!strcmp(k, "diffuse")) { m->kind = WR_PBR_DIFFUSE; if (!getd(tok, n, &i, d, 3)) bad = 1; else m->albedo = wr_v3(d[0], d[1], d[2]); }
                    else if (!strcmp(k, "checker")) { m->kind = WR_PBR_DIFFUSE; if (!getd(tok, n, &i, d, 7)) bad = 1; else { m->albedo = wr_v3(d[0], d[1], d[2]); m->albedo2 = wr_v3(d[3], d[4], d[5]); m->checker = d[6]; if (d[6] <= 0) bad = 1; } }
                    else if ((!strcmp(k, "plastic") || !strcmp(k, "metal")) ) {
                        m->kind = k[0] == 'p' ? WR_PBR_PLASTIC : WR_PBR_METAL;
                        if (!getd(tok, n, &i, d, 3)) bad = 1; else { m->albedo = wr_v3(d[0], d[1], d[2]);
                            if (i + 1 < n && !strcmp(tok[i], "rough")) { i++; if (!getd(tok, n, &i, d, 1)) bad = 1; else m->rough = d[0]; } }
                    }
                    else if (!strcmp(k,"splitter")) { m->kind=WR_PBR_SPLITTER; if(!getd(tok,n,&i,d,1)||d[0]<0||d[0]>1) bad=1; else m->splitter_R=d[0]; }
                    else if (!strcmp(k,"thinfilm")) { m->kind=WR_PBR_THINFILM; if(!getd(tok,n,&i,d,3)||d[0]<1||d[1]<1||d[2]<0) bad=1; else {m->film_n=d[0];m->substrate_n=d[1];m->film_d=d[2];} }
                    else if (!strcmp(k, "mirror")) { m->kind = WR_PBR_MIRROR; m->albedo = wr_v3(1, 1, 1); }
                    else if (!strcmp(k, "glass")) { m->kind = WR_PBR_GLASS; if (!getd(tok, n, &i, d, 1) || d[0] < 1) bad = 1; else m->ior = d[0]; }
                    else if (!strcmp(k, "emissive")) { m->kind = WR_PBR_EMISSIVE; if (!getd(tok, n, &i, d, 3)) bad = 1; else m->emit = wr_v3(d[0], d[1], d[2]); }
                    else if (!strcmp(k, "wave_screen")) { m->kind = WR_PBR_DIFFUSE; m->wave = 1; if (!getd(tok, n, &i, d, 3)) bad = 1; else m->albedo = wr_v3(d[0], d[1], d[2]); }
                    else { bad = 1; why = "unknown pbr kind"; }
                }
                if (bad) { wr_render_free(r); wr_scene_free(s); free(rl); return fail(err, errlen, lineno, why, NULL); }
            }
            else { /* wave */
                wr_wavecache *w = &r->wave; memset(w, 0, sizeof *w); w->light = -1; w->screen_obj = -1; w->step = 0; w->E0 = -1; w->pitch = 0;
                wr_vec3 u = wr_v3_zero(); int have_u = 0, have_n = 0, have_c = 0; i = 1; const char *why = NULL;
                while (i < n && !why) {
                    const char *k = tok[i++];
                    if (!strcmp(k, "light")) { if (i >= n || (w->light = wr_scene_find_light(s, tok[i++])) < 0) why = "unknown light"; }
                    else if (!strcmp(k, "screen")) { if (i >= n || (w->screen_obj = wr_scene_find_object(s, tok[i++])) < 0) why = "unknown screen object"; }
                    else if (!strcmp(k, "center")) { if (!getd(tok, n, &i, d, 3)) why = "bad center"; else { w->center = wr_v3(d[0], d[1], d[2]); have_c = 1; } }
                    else if (!strcmp(k, "normal")) { if (!getd(tok, n, &i, d, 3)) why = "bad normal"; else { w->n = wr_v3_normalize(wr_v3(d[0], d[1], d[2])); have_n = 1; } }
                    else if (!strcmp(k, "u")) { if (!getd(tok, n, &i, d, 3)) why = "bad u"; else { u = wr_v3(d[0], d[1], d[2]); have_u = 1; } }
                    else if (!strcmp(k, "half")) { if (!getd(tok, n, &i, d, 2) || d[0] <= 0 || d[1] <= 0) why = "bad half"; else { w->hu = d[0]; w->hv = d[1]; } }
                    else if (!strcmp(k, "step")) { if (!getd(tok, n, &i, d, 1) || d[0] <= 0) why = "bad step"; else w->step = d[0]; }
                    else if (!strcmp(k, "irradiance")) { if (!getd(tok, n, &i, d, 1) || d[0] < 0) why = "bad irradiance"; else w->E0 = d[0]; }
                    else if (!strcmp(k, "pitch")) { if (!getd(tok, n, &i, d, 1) || d[0] <= 0) why = "bad pitch"; else w->pitch = d[0]; }
                    else if (!strcmp(k,"transport_depth")) { if(!getd(tok,n,&i,d,1)||d[0]<1||d[0]>16||floor(d[0])!=d[0]) why="bad transport depth"; else w->transport_depth=(int)d[0]; }
                    else if (!strcmp(k, "surfaces")) {
                        while (i < n) { int o = wr_scene_find_object(s, tok[i]); if (o < 0 || w->nsurf >= 8) { why = "unknown surface object (or more than 8)"; break; } w->surf[w->nsurf++] = o; i++; }
                    }
                    else why = "unknown wave keyword";
                }
                if (!why && (w->light < 0 || w->screen_obj < 0 || !have_c || !have_n || !have_u || w->hu <= 0 || w->step <= 0 || w->E0 < 0 || w->pitch <= 0 || w->nsurf < 1)) why = "wave line needs light screen center normal u half step irradiance pitch surfaces";
                if (!why) {
                    u = wr_v3_sub(u, wr_v3_scale(w->n, wr_v3_dot(u, w->n)));
                    if (wr_v3_len(u) < 1e-9) why = "u parallel to normal"; else { w->u = wr_v3_normalize(u); w->v = wr_v3_cross(w->n, w->u); }
                }
                if (why) { wr_render_free(r); wr_scene_free(s); free(rl); return fail(err, errlen, lineno, why, NULL); }
                w->nu = (int)ceil(2 * w->hu / w->step); w->nv = (int)ceil(2 * w->hv / w->step);
                if (w->nu < 2 || w->nv < 1 || (double)w->nu * w->nv > 4e6) { wr_render_free(r); wr_scene_free(s); free(rl); return fail(err, errlen, lineno, "cache size out of range", NULL); }
                w->spectral_lines=s->lights[w->light].spectrum.n;
                r->have_wave = 1;
            }
        }
        if (!e) break;
        p = e + 1;
    }
    free(rl);
    /* lamps: finite emissive geometry */
    r->lamps = calloc((size_t)(no ? no : 1), sizeof(int));
    for (int i = 0; i < no; i++) if (r->mat[i].kind == WR_PBR_EMISSIVE && (s->objects[i].kind == WR_OBJ_SPHERE || (s->objects[i].kind == WR_OBJ_MESH && s->objects[i].mesh->nt > 0))) r->lamps[r->nlamps++] = i;
    /* Conservative cache key: scene text plus loaded mesh contents. */
    uint64_t key=UINT64_C(14695981039346656037);
    for(size_t j=0;j<len;j++) { key^=(unsigned char)text[j]; key*=UINT64_C(1099511628211); }
    for(int i=0;i<no;i++) if(s->objects[i].kind==WR_OBJ_MESH) {
        const wr_mesh *m=s->objects[i].mesh;
        const unsigned char *v=(const unsigned char *)m->v, *idx=(const unsigned char *)m->idx;
        for(size_t j=0;j<m->nv*sizeof(*m->v);j++){key^=v[j];key*=UINT64_C(1099511628211);}
        for(size_t j=0;j<3*m->nt*sizeof(*m->idx);j++){key^=idx[j];key*=UINT64_C(1099511628211);}
    }
    r->cache_key=key;
    (void)lineno;
    return 1;
}

int wr_render_load(const char *path, wr_scene *s, wr_render *r, char *err, size_t errlen)
{
    FILE *f = fopen(path, "rb");
    if (!f) { if (err && errlen) snprintf(err, errlen, "cannot open %s", path); return 0; }
    fseek(f, 0, SEEK_END); long L = ftell(f); fseek(f, 0, SEEK_SET);
    char *buf = malloc((size_t)L + 1); if (!buf || fread(buf, 1, (size_t)L, f) != (size_t)L) { fclose(f); free(buf); if (err && errlen) snprintf(err, errlen, "read error"); return 0; }
    buf[L] = 0; fclose(f);
    char dir[512] = "."; const char *sl = strrchr(path, '/');
    if (sl) { size_t n = (size_t)(sl - path); if (n >= sizeof dir) n = sizeof dir - 1; memcpy(dir, path, n); dir[n] = 0; }
    int ok = wr_render_parse(buf, dir, s, r, err, errlen);
    free(buf); return ok;
}

/* ------------------------------------------------------------------ wave cache */
static wr_vec3 wave_xyz(const wr_scene *s,const wr_render *r,wr_vec3 p,float *spectral);
static int shared_positions(const wr_render *r)
{
    const wr_transport *a=&r->lines[0];
    for(int l=1;l<r->nlines;l++) {
        const wr_transport *b=&r->lines[l]; if(a->n!=b->n) return 0;
        for(size_t i=0;i<a->n;i++) {
            const wr_tgroup *g=&a->g[i],*h=&b->g[i];
            if(g->n!=h->n || g->medium!=h->medium || g->final!=h->final) return 0;
            for(size_t j=0;j<g->n;j++) {
                wr_vec3 x=g->src[j].pos,y=h->src[j].pos;
                if(x.x!=y.x || x.y!=y.y || x.z!=y.z) return 0;
            }
        }
    }
    return 1;
}
/* Adaptive quadrature of the existing irradiance grid. Independent 8x8 tiles
 * avoid races; exact probes are memoized. This is a sampled error estimator,
 * not a rigorous bound on unresolved frequencies or visibility discontinuities. */
typedef struct {
    const wr_scene *s; wr_render *r; unsigned char *seen;
    double scale[3+WR_MAX_LINES]; size_t evaluations;
} adaptive_ctx;
static void grid_exact(adaptive_ctx *c,int i,int j)
{
    wr_wavecache *w=&c->r->wave; size_t q=(size_t)j*w->nu+i;
    if(c->seen[q]) return;
    wr_vec3 p=wr_v3_add(w->center,wr_v3_add(wr_v3_scale(w->u,-w->hu+(i+.5)*2*w->hu/w->nu),wr_v3_scale(w->v,-w->hv+(j+.5)*2*w->hv/w->nv)));
    wr_vec3 xyz=wave_xyz(c->s,c->r,p,w->spectral?w->spectral+q*w->spectral_lines:NULL);
    wr_vec3 rgb=wr_xyz_to_srgb_linear(xyz.x,xyz.y,xyz.z);
    w->rgb[3*q]=(float)fmax(0,rgb.x); w->rgb[3*q+1]=(float)fmax(0,rgb.y); w->rgb[3*q+2]=(float)fmax(0,rgb.z);
    c->seen[q]=1; c->evaluations++;
}
static float *grid_channel(wr_wavecache *w,int i,int j,int k)
{
    size_t q=(size_t)j*w->nu+i;
    return k<3?w->rgb+3*q+k:w->spectral+q*w->spectral_lines+k-3;
}
static double grid_interp(wr_wavecache *w,int x0,int y0,int x1,int y1,int i,int j,int k)
{
    double u=x1==x0?0:(double)(i-x0)/(x1-x0),v=y1==y0?0:(double)(j-y0)/(y1-y0);
    return (1-v)*((1-u)* *grid_channel(w,x0,y0,k)+u* *grid_channel(w,x1,y0,k))+v*((1-u)* *grid_channel(w,x0,y1,k)+u* *grid_channel(w,x1,y1,k));
}
static void adaptive_tile(adaptive_ctx *c,int x0,int y0,int x1,int y1)
{
    wr_wavecache *w=&c->r->wave; int channels=3+(w->spectral?w->spectral_lines:0);
    int xm=(x0+x1)/2,ym=(y0+y1)/2;
    int xs[3]={x0,xm,x1},ys[3]={y0,ym,y1};
    for(int y=0;y<3;y++) for(int x=0;x<3;x++) grid_exact(c,xs[x],ys[y]);
    int accept=1;
    for(int y=0;y<3;y++) for(int x=0;x<3;x++) for(int k=0;k<channels;k++) {
        double actual=*grid_channel(w,xs[x],ys[y],k);
        if(fabs(actual-grid_interp(w,x0,y0,x1,y1,xs[x],ys[y],k))>c->r->adaptive_tol*c->scale[k]) accept=0;
    }
    if(accept || (x1-x0<=2 && y1-y0<=2)) {
        for(int j=y0;j<=y1;j++) for(int i=x0;i<=x1;i++) {
            size_t q=(size_t)j*w->nu+i; if(c->seen[q]) continue;
            if(!accept) {grid_exact(c,i,j);continue;}
            for(int k=0;k<channels;k++) *grid_channel(w,i,j,k)=(float)grid_interp(w,x0,y0,x1,y1,i,j,k);
        }
        return;
    }
    /* Disjoint children; exact probe values remain available. */
    if(x1-x0>=y1-y0 && x1>x0) {adaptive_tile(c,x0,y0,xm,y1);adaptive_tile(c,xm+1,y0,x1,y1);}
    else {adaptive_tile(c,x0,y0,x1,ym);adaptive_tile(c,x0,ym+1,x1,y1);}
}
static int build_adaptive(const wr_scene *s,wr_render *r)
{
    wr_wavecache *w=&r->wave; size_t np=(size_t)w->nu*w->nv;
    unsigned char *seen=calloc(np,1); if(!seen) return 0;
    adaptive_ctx base={.s=s,.r=r,.seen=seen}; int channels=3+(w->spectral?w->spectral_lines:0);
    /* Estimate peak scales using a deterministic set of grid probes. */
    for(int j=0;j<9;j++) for(int i=0;i<33;i++) {
        int x=i*(w->nu-1)/32,y=j*(w->nv-1)/8; grid_exact(&base,x,y);
        for(int k=0;k<channels;k++) base.scale[k]=fmax(base.scale[k],*grid_channel(w,x,y,k));
    }
    for(int k=0;k<channels;k++) base.scale[k]=fmax(base.scale[k],1e-12);
    size_t evaluations=base.evaluations;
    int nx=(w->nu+7)/8,ny=(w->nv+7)/8;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:evaluations)
    for(int t=0;t<nx*ny;t++) {
        adaptive_ctx c=base; c.evaluations=0; int x=8*(t%nx),y=8*(t/nx);
        adaptive_tile(&c,x,y,x+7<w->nu?x+7:w->nu-1,y+7<w->nv?y+7:w->nv-1);
        evaluations+=c.evaluations;
    }
    r->wave_evaluations=evaluations; free(seen);
    /* Peak luminance reconstructed from the stored channels (RGB-only mode
     * is approximate because negative RGB values are clipped). */
    w->peak_Y=0;
    for(size_t q=0;q<np;q++) {
        double Y=0;
        if(w->spectral) for(int l=0;l<w->spectral_lines;l++) Y+=w->spectral[q*w->spectral_lines+l]*r->line_xyz[l].y;
        else Y=.2126*w->rgb[3*q]+.7152*w->rgb[3*q+1]+.0722*w->rgb[3*q+2];
        w->peak_Y=fmax(w->peak_Y,Y);
    }
    return 1;
}
int wr_render_build_wave(const wr_scene *s, wr_render *r, char *err, size_t errlen)
{
    if (!r->have_wave) return 1;
    wr_wavecache *w = &r->wave;
    const wr_light *L = &s->lights[w->light];
    wr_tsurface ts[8];
    for (int k = 0; k < w->nsurf; k++) {
        const wr_object *o = &s->objects[w->surf[k]];
        if (o->kind != WR_OBJ_MESH) { snprintf(err, errlen, "wave surfaces must be meshes"); return 0; }
        wr_aabb b = wr_mesh_bounds(o->mesh); wr_vec3 c = wr_aabb_centroid(&b);
        ts[k] = wr_tsurface_make(w->surf[k], c, 0.5 * wr_v3_dist(b.lo, b.hi) * 1.001 + w->pitch);
    }
    for(int i=0;i<r->nlines;i++) wr_transport_free(&r->lines[i]);
    free(r->lines); free(r->line_xyz); r->lines=NULL; r->line_xyz=NULL; r->nlines=0;
    free(w->rgb); w->rgb=NULL; free(w->spectral); w->spectral=NULL;
    w->spectral_lines=L->spectrum.n;
    r->lines=calloc((size_t)L->spectrum.n,sizeof(*r->lines));
    r->line_xyz=calloc((size_t)L->spectrum.n,sizeof(*r->line_xyz));
    if(!r->lines || !r->line_xyz) { snprintf(err,errlen,"out of memory"); return 0; }
    double ybar=0,wsum=0;
    for(int l=0;l<L->spectrum.n;l++) {
        wr_vec3 *c=&r->line_xyz[l]; wr_cie_xyz(L->spectrum.lambda[l],&c->x,&c->y,&c->z);
        ybar+=L->spectrum.weight[l]*c->y; wsum+=L->spectrum.weight[l];
    }
    ybar/=wsum;
    if(!(ybar>0)) { snprintf(err,errlen,"light spectrum outside visible range"); return 0; }
    r->wave_scale=w->E0/ybar;
    wr_tparams par=wr_tparams_default(w->pitch);
    if(w->transport_depth>1) {par.max_depth=w->transport_depth;par.receiver_only=1;par.receiver_obj=w->screen_obj;}
    for(int l=0;l<L->spectrum.n;l++) {
        if(!wr_transport_build(s,w->light,l,ts,w->nsurf,&par,&r->lines[l],err,errlen)) return 0;
        r->nlines++;
    }
    r->shared_visibility=shared_positions(r);
    r->wave_evaluations=0;
    if(r->direct_wave) return 1;
    size_t np=(size_t)w->nu*w->nv;
    w->rgb=calloc(np*3,sizeof(float));
    if(r->spectral_mode) w->spectral=calloc(np*(size_t)w->spectral_lines,sizeof(float));
    if(!w->rgb || (r->spectral_mode && !w->spectral)){snprintf(err,errlen,"out of memory");return 0;}
    if(r->adaptive_tol>0) { if(!build_adaptive(s,r)) {snprintf(err,errlen,"adaptive allocation failed");return 0;} return 1; }
    r->wave_evaluations=np;
    double dx=2*w->hu/w->nu,dy=2*w->hv/w->nv,peak=0;
    #pragma omp parallel for schedule(dynamic,1) reduction(max:peak)
    for(int j=0;j<w->nv;j++) for(int i=0;i<w->nu;i++) {
        wr_vec3 p=wr_v3_add(w->center,wr_v3_add(wr_v3_scale(w->u,-w->hu+(i+.5)*dx),wr_v3_scale(w->v,-w->hv+(j+.5)*dy)));
        size_t q=(size_t)j*w->nu+i;
        wr_vec3 xyz=wave_xyz(s,r,p,w->spectral ? w->spectral+q*w->spectral_lines : NULL);
        wr_vec3 c=wr_xyz_to_srgb_linear(xyz.x,xyz.y,xyz.z);
        w->rgb[3*q]=(float)fmax(0,c.x); w->rgb[3*q+1]=(float)fmax(0,c.y); w->rgb[3*q+2]=(float)fmax(0,c.z);
        peak=fmax(peak,xyz.y);
    }
    w->peak_Y=peak;
    return 1;
}

static int clampi(int v, int lo, int hi) { return v < lo ? lo : (v > hi ? hi : v); }

int wr_wave_irradiance(const wr_render *r, wr_vec3 p, wr_vec3 *rgb)
{
    *rgb = wr_v3_zero();
    if (!r->have_wave || !r->wave.rgb) return 0;
    const wr_wavecache *w = &r->wave;
    wr_vec3 d = wr_v3_sub(p, w->center);
    double a = wr_v3_dot(d, w->u), b = wr_v3_dot(d, w->v);
    if (fabs(wr_v3_dot(d, w->n)) > 1e-4 || fabs(a) > w->hu || fabs(b) > w->hv) return 0;
    double dx = 2 * w->hu / w->nu, dy = 2 * w->hv / w->nv;
    double fx = (a + w->hu) / dx - 0.5, fy = (b + w->hv) / dy - 0.5;
    int i0 = (int)floor(fx), j0 = (int)floor(fy); double tx = fx - i0, ty = fy - j0;
    int i1 = i0 + 1, j1 = j0 + 1;
    i0 = clampi(i0, 0, w->nu - 1); i1 = clampi(i1, 0, w->nu - 1); j0 = clampi(j0, 0, w->nv - 1); j1 = clampi(j1, 0, w->nv - 1);
    double c[3];
    for (int k = 0; k < 3; k++) {
        double v00 = w->rgb[3 * ((size_t)j0 * w->nu + i0) + k], v10 = w->rgb[3 * ((size_t)j0 * w->nu + i1) + k];
        double v01 = w->rgb[3 * ((size_t)j1 * w->nu + i0) + k], v11 = w->rgb[3 * ((size_t)j1 * w->nu + i1) + k];
        c[k] = (1 - ty) * ((1 - tx) * v00 + tx * v10) + ty * ((1 - tx) * v01 + tx * v11);
    }
    *rgb = wr_v3(c[0], c[1], c[2]);
    return 1;
}

/* ------------------------------------------------------------------ conventional shading */
static int trace(const wr_scene *s, const wr_render *r, wr_ray *ray, wr_hit *h)
{   /* nearest hit that is not a virtual (wave-only) surface */
    for (int guard = 0; guard < 16; guard++) {
        if (!wr_scene_intersect(s, ray, h)) return 0;
        if (r->mat[h->obj].kind != WR_PBR_VIRTUAL) return 1;
        ray->tmin = h->t + EPS_T;
    }
    return 0;
}
static int occluded_to(const wr_scene *s, const wr_render *r, wr_vec3 from, wr_vec3 to)
{
    wr_vec3 d = wr_v3_sub(to, from); double L = wr_v3_len(d);
    wr_ray ray = wr_ray_make(from, d); ray.tmin = EPS_T; ray.tmax = L - 2 * EPS_T;
    if (ray.tmax <= ray.tmin) return 0;
    wr_hit h; return trace(s, r, &ray, &h);
}

/* Phase 7C final-segment visibility, with 5h virtual-material semantics.
 * This is a geometric visibility approximation, not edge diffraction. */
wr_cplx wr_render_visible_field(const wr_scene *s,const wr_render *r,const wr_transport *t,wr_vec3 p)
{
    wr_ksum re=wr_ksum_zero(),im=wr_ksum_zero();
    for(size_t i=0;i<t->n;i++) {
        const wr_tgroup *g=&t->g[i]; if(!g->final || g->medium!=s->ambient) continue;
        for(size_t j=0;j<g->n;j++) {
            const wr_source *q=&g->src[j];
            if(wr_v3_dot(wr_v3_sub(p,q->pos),q->m)<=0 || occluded_to(s,r,q->pos,p)) continue;
            wr_cplx u=wr_kirchhoff_point(q,1,p,g->k,NULL);
            wr_ksum_add(&re,u.re); wr_ksum_add(&im,u.im);
        }
    }
    return wr_c(wr_ksum_value(&re),wr_ksum_value(&im));
}
/* Reuse the same visibility result only when source positions match exactly across lines.
 * Complex amplitude, phase, medium and obliquity are still evaluated separately. */
static wr_vec3 wave_xyz(const wr_scene *s,const wr_render *r,wr_vec3 p,float *spectral)
{
    wr_vec3 xyz=wr_v3_zero();
    if(!r->shared_visibility) {
        for(int l=0;l<r->nlines;l++) { double v=r->wave_scale*wr_cabs2(wr_render_visible_field(s,r,&r->lines[l],p)); if(spectral) spectral[l]=(float)v; xyz=wr_v3_madd(xyz,r->line_xyz[l],v); }
        return xyz;
    }
    wr_ksum re[WR_MAX_LINES],im[WR_MAX_LINES];
    for(int l=0;l<r->nlines;l++){re[l]=wr_ksum_zero();im[l]=wr_ksum_zero();}
    const wr_transport *a=&r->lines[0];
    for(size_t i=0;i<a->n;i++) {
        const wr_tgroup *g=&a->g[i]; if(!g->final || g->medium!=s->ambient) continue;
        for(size_t j=0;j<g->n;j++) {
            if(occluded_to(s,r,g->src[j].pos,p)) continue;
            for(int l=0;l<r->nlines;l++) {
                const wr_tgroup *h=&r->lines[l].g[i];
                wr_cplx u=wr_kirchhoff_point(&h->src[j],1,p,h->k,NULL);
                wr_ksum_add(&re[l],u.re); wr_ksum_add(&im[l],u.im);
            }
        }
    }
    for(int l=0;l<r->nlines;l++) { double v=r->wave_scale*wr_cabs2(wr_c(wr_ksum_value(&re[l]),wr_ksum_value(&im[l]))); if(spectral) spectral[l]=(float)v; xyz=wr_v3_madd(xyz,r->line_xyz[l],v); }
    return xyz;
}
int wr_render_wave_at(const wr_scene *s,const wr_render *r,wr_vec3 p,wr_vec3 *rgb)
{
    if(!r->direct_wave) return wr_wave_irradiance(r,p,rgb);
    *rgb=wr_v3_zero(); if(!r->have_wave || !r->lines) return 0;
    const wr_wavecache *w=&r->wave; wr_vec3 d=wr_v3_sub(p,w->center);
    if(fabs(wr_v3_dot(d,w->n))>1e-4 || fabs(wr_v3_dot(d,w->u))>w->hu || fabs(wr_v3_dot(d,w->v))>w->hv) return 0;
    wr_vec3 xyz=wave_xyz(s,r,p,NULL);
    wr_vec3 c=wr_xyz_to_srgb_linear(xyz.x,xyz.y,xyz.z); *rgb=wr_v3(fmax(0,c.x),fmax(0,c.y),fmax(0,c.z)); return 1;
}

/* Nonnegative, bounded interpolation of RGB anchors; not measured spectra. */
double wr_rgb_spectrum(wr_vec3 c,double lambda)
{
    double nm=lambda*1e9, t;
    if(nm<=460) return c.z;
    if(nm<550) { t=(nm-460)/90; return (1-t)*c.z+t*c.y; }
    if(nm<610) { t=(nm-550)/60; return (1-t)*c.y+t*c.x; }
    return c.x;
}
static wr_vec3 at_lambda(wr_vec3 c,double lambda)
{ if(lambda<=0) return c; double v=wr_rgb_spectrum(c,lambda); return wr_v3(v,v,v); }
int wr_wave_line_at(const wr_scene *s,const wr_render *r,wr_vec3 p,int line,double *value)
{
    *value=0;
    if(!r->have_wave || line<0 || line>=s->lights[r->wave.light].spectrum.n) return 0;
    const wr_wavecache *w=&r->wave; wr_vec3 d=wr_v3_sub(p,w->center);
    double a=wr_v3_dot(d,w->u), b=wr_v3_dot(d,w->v);
    if(fabs(wr_v3_dot(d,w->n))>1e-4 || fabs(a)>w->hu || fabs(b)>w->hv) return 0;
    if(r->direct_wave) { if(!r->lines || line>=r->nlines) return 0; *value=r->wave_scale*wr_cabs2(wr_render_visible_field(s,r,&r->lines[line],p)); return 1; }
    if(!w->spectral || line>=w->spectral_lines) return 0;
    double fx=(a+w->hu)*w->nu/(2*w->hu)-.5, fy=(b+w->hv)*w->nv/(2*w->hv)-.5;
    int i=(int)floor(fx),j=(int)floor(fy); double tx=fx-i,ty=fy-j;
    for(int y=0;y<2;y++) for(int x=0;x<2;x++) {
        size_t q=(size_t)clampi(j+y,0,w->nv-1)*w->nu+clampi(i+x,0,w->nu-1);
        *value+=w->spectral[q*w->spectral_lines+line]*(x?tx:1-tx)*(y?ty:1-ty);
    }
    return 1;
}

static double D_ggx(double nh, double a2) { double t = nh * nh * (a2 - 1) + 1; return a2 / (WR_PI * t * t); }
static double G1(double nx, double a2) { return 2 * nx / (nx + sqrt(a2 + (1 - a2) * nx * nx)); }
static wr_vec3 schlick(wr_vec3 f0, double c) { double m = pow(1 - fmin(fmax(c, 0), 1), 5); return wr_v3(f0.x + (1 - f0.x) * m, f0.y + (1 - f0.y) * m, f0.z + (1 - f0.z) * m); }

typedef struct { wr_vec3 f; double pdf; } bsdf_val;

static wr_vec3 surface_albedo(const wr_pbr_mat *m, wr_vec3 p)
{
    if (m->checker > 0) { long a = (long)floor(p.x / m->checker) + (long)floor(p.z / m->checker); return (a & 1) ? m->albedo2 : m->albedo; }
    return m->albedo;
}

/* f * cos and pdf of direction wi for plastic / metal / diffuse; n faces the viewer, wo points away from the surface */
static bsdf_val eval_bsdf(const wr_pbr_mat *m, wr_vec3 alb, wr_vec3 n, wr_vec3 wo, wr_vec3 wi)
{
    bsdf_val out = { wr_v3_zero(), 0 };
    double nl = wr_v3_dot(n, wi), nv = wr_v3_dot(n, wo);
    if (nl <= 0 || nv <= 0) return out;
    if (m->kind == WR_PBR_DIFFUSE) { out.f = wr_v3_scale(alb, 1.0 / WR_PI); out.pdf = nl / WR_PI; return out; }
    double a = fmax(m->rough, 0.02); a *= a; double a2 = a * a;
    wr_vec3 f0 = m->kind == WR_PBR_METAL ? m->albedo : wr_v3(0.04, 0.04, 0.04);
    wr_vec3 hv = wr_v3_normalize(wr_v3_add(wo, wi)); double nh = wr_v3_dot(n, hv), vh = wr_v3_dot(wo, hv);
    double ps = (m->kind == WR_PBR_METAL) ? 1.0 : fmin(fmax(schlick(f0, nv).x, 0.1), 0.9);
    double pdf_s = D_ggx(nh, a2) * nh / (4 * vh), pdf_d = nl / WR_PI;
    wr_vec3 F = schlick(f0, vh);
    double spec = D_ggx(nh, a2) * G1(nl, a2) * G1(nv, a2) / (4 * nl * nv);
    wr_vec3 f = wr_v3_scale(F, spec);
    if (m->kind != WR_PBR_METAL) { double Fs = schlick(f0, nv).x; f = wr_v3_add(f, wr_v3_scale(alb, (1 - Fs) / WR_PI)); }
    out.f = f; out.pdf = (m->kind == WR_PBR_METAL) ? pdf_s : ps * pdf_s + (1 - ps) * pdf_d;
    return out;
}
static int sample_bsdf(const wr_pbr_mat *m, wr_vec3 n, wr_vec3 wo, unsigned long long *rng, wr_vec3 *wi)
{
    wr_vec3 t, b; wr_v3_basis(n, &t, &b);
    double u1 = rnd(rng), u2 = rnd(rng), u3 = rnd(rng);
    wr_vec3 f0 = m->kind == WR_PBR_METAL ? m->albedo : wr_v3(0.04, 0.04, 0.04);
    double nv = wr_v3_dot(n, wo);
    double ps = (m->kind == WR_PBR_METAL) ? 1.0 : fmin(fmax(schlick(f0, nv).x, 0.1), 0.9);
    if (u3 < ps) {
        double a = fmax(m->rough, 0.02); a *= a; double a2 = a * a;
        double ct = sqrt((1 - u1) / (1 + (a2 - 1) * u1)), st = sqrt(fmax(0, 1 - ct * ct)), ph = WR_TWO_PI * u2;
        wr_vec3 hv = wr_v3_add(wr_v3_scale(n, ct), wr_v3_add(wr_v3_scale(t, st * cos(ph)), wr_v3_scale(b, st * sin(ph))));
        *wi = wr_v3_reflect(wr_v3_neg(wo), hv);
    } else {
        double rr = sqrt(u1), ph = WR_TWO_PI * u2;
        *wi = wr_v3_add(wr_v3_scale(n, sqrt(fmax(0, 1 - u1))), wr_v3_add(wr_v3_scale(t, rr * cos(ph)), wr_v3_scale(b, rr * sin(ph))));
    }
    return wr_v3_dot(n, *wi) > 0;
}

static wr_vec3 sample_lamps(const wr_scene *s, const wr_render *r, wr_vec3 x, wr_vec3 n, wr_vec3 wo, const wr_pbr_mat *m, wr_vec3 alb, unsigned long long *rng, double lambda)
{
    wr_vec3 sum = wr_v3_zero();
    if (r->nlamps == 0) return sum;
    int li = r->lamps[(int)fmin(rnd(rng) * r->nlamps, r->nlamps - 1)];
    if(s->objects[li].kind==WR_OBJ_MESH) {
        const wr_mesh *mesh=s->objects[li].mesh;
        size_t ti=(size_t)(rnd(rng)*mesh->nt); if(ti>=mesh->nt) ti=mesh->nt-1;
        wr_triangle tr=wr_mesh_triangle(mesh,ti); double area=wr_triangle_area(&tr);
        double a=sqrt(rnd(rng)),b=rnd(rng);
        wr_vec3 p=wr_v3_add(wr_v3_scale(tr.v0,1-a),wr_v3_add(wr_v3_scale(tr.v1,a*(1-b)),wr_v3_scale(tr.v2,a*b)));
        wr_vec3 d=wr_v3_sub(p,x); double d2=wr_v3_len2(d); if(d2<=EPS_T*EPS_T || area<=0) return sum;
        wr_vec3 wi=wr_v3_scale(d,1/sqrt(d2)); double nl=wr_v3_dot(n,wi),cl=fabs(wr_v3_dot(wr_triangle_normal(&tr),wi));
        if(nl<=0 || cl<=0 || occluded_to(s,r,x,p)) return sum;
        double pdf=d2/(cl*area*mesh->nt*r->nlamps); bsdf_val bv=eval_bsdf(m,alb,n,wo,wi);
        double wl=1/(1+(bv.pdf/pdf)*(bv.pdf/pdf));
        return wr_v3_scale(wr_v3_mul(bv.f,at_lambda(r->mat[li].emit,lambda)),nl/pdf*wl);
    }
    const wr_sphere *sp = &s->objects[li].sphere;
    wr_vec3 c = sp->center, d = wr_v3_sub(c, x); double dist = wr_v3_len(d), R = sp->radius;
    if (dist <= R * 1.0001) return sum;
    double sin2 = R * R / (dist * dist), cmax = sqrt(1 - sin2);
    double u1 = rnd(rng), u2 = rnd(rng);
    double ct = 1 - u1 * (1 - cmax), st = sqrt(fmax(0, 1 - ct * ct)), ph = WR_TWO_PI * u2;
    wr_vec3 w = wr_v3_scale(d, 1 / dist), t, b; wr_v3_basis(w, &t, &b);
    wr_vec3 wi = wr_v3_add(wr_v3_scale(w, ct), wr_v3_add(wr_v3_scale(t, st * cos(ph)), wr_v3_scale(b, st * sin(ph))));
    double nl = wr_v3_dot(n, wi); if (nl <= 0) return sum;
    /* hit point on the lamp */
    wr_vec3 oc = wr_v3_sub(x, c); double bq = wr_v3_dot(oc, wi), cq = wr_v3_len2(oc) - R * R, disc = bq * bq - cq;
    if (disc < 0) return sum;
    double tl = -bq - sqrt(disc); wr_vec3 pl = wr_v3_madd(x, wi, tl);
    if (occluded_to(s, r, x, pl)) return sum;
    double pdf = 1.0 / (WR_TWO_PI * (1 - cmax)) / r->nlamps;
    bsdf_val bv = eval_bsdf(m, alb, n, wo, wi);
    double wl = pdf * pdf / (pdf * pdf + bv.pdf * bv.pdf);          /* power heuristic against BSDF sampling */
    return wr_v3_scale(wr_v3_mul(bv.f, at_lambda(r->mat[li].emit,lambda)), nl / pdf * wl);
}

/* solid-angle pdf with which sample_lamps would pick the direction from x toward lamp li */
static double lamp_pdf(const wr_scene *s, const wr_render *r, int li, wr_vec3 x, const wr_hit *h)
{
    if(s->objects[li].kind==WR_OBJ_MESH) {
        const wr_mesh *mesh=s->objects[li].mesh; if(h->prim<0 || !r->nlamps) return 0;
        wr_triangle tr=wr_mesh_triangle(mesh,(size_t)h->prim); double area=wr_triangle_area(&tr);
        wr_vec3 d=wr_v3_sub(h->p,x); double d2=wr_v3_len2(d),cl=fabs(wr_v3_dot(h->n,wr_v3_normalize(d)));
        return area>0 && cl>0 ? d2/(cl*area*mesh->nt*r->nlamps) : 0;
    }
    const wr_sphere *sp = &s->objects[li].sphere; double dist = wr_v3_dist(sp->center, x), R = sp->radius;
    if (dist <= R) return 0.0;
    double cmax = sqrt(1 - R * R / (dist * dist));
    return 1.0 / (WR_TWO_PI * (1 - cmax)) / r->nlamps;
}

static wr_vec3 radiance(const wr_scene *s, const wr_render *r, wr_ray ray, unsigned long long *rng,double lambda,int line)
{
    wr_vec3 L = wr_v3_zero(), T = wr_v3(1, 1, 1); int spec_prev = 1, had_diffuse = 0; double bpdf = 0; wr_vec3 prev_x = wr_v3_zero();
    for (int depth = 0; depth < r->depth; depth++) {
        wr_hit h;
        if (!trace(s, r, &ray, &h)) { L = wr_v3_add(L, wr_v3_mul(T, line>=0 ? wr_v3_zero() : at_lambda(r->sky,lambda))); break; }
        wr_pbr_mat local=r->mat[h.obj];
        local.albedo=at_lambda(local.albedo,lambda); local.albedo2=at_lambda(local.albedo2,lambda); local.emit=at_lambda(local.emit,lambda);
        const wr_pbr_mat *m=&local;
        wr_vec3 n = wr_hit_facing_normal(&h), wo = wr_v3_neg(ray.d), x = h.p;
        if (m->kind == WR_PBR_EMISSIVE) {
            if(line>=0) break;
            if (spec_prev) {   /* caustic paths (diffuse -> mirror/glass -> lamp) are clamped: firefly control, biased low */
                wr_vec3 c = wr_v3_mul(T, m->emit);
                if (depth > 0 && had_diffuse) { double mx = fmax(c.x, fmax(c.y, c.z)); if (mx > CAUSTIC_CLAMP) c = wr_v3_scale(c, CAUSTIC_CLAMP / mx); }
                L = wr_v3_add(L, c);
            } else if (s->objects[h.obj].kind == WR_OBJ_SPHERE || s->objects[h.obj].kind == WR_OBJ_MESH) {   /* sampled by NEE too: MIS weight of the BSDF-sampled hit */
                double lp = lamp_pdf(s, r, h.obj, prev_x, &h), w = bpdf * bpdf / (bpdf * bpdf + lp * lp);
                L = wr_v3_add(L, wr_v3_scale(wr_v3_mul(T, m->emit), w));
            } else L = wr_v3_add(L, wr_v3_mul(T, m->emit));
            break;
        }
        wr_vec3 org = wr_v3_madd(x, n, 0.0);
        if (m->kind == WR_PBR_MIRROR || m->kind == WR_PBR_GLASS || m->kind==WR_PBR_SPLITTER || m->kind==WR_PBR_THINFILM) {
            wr_vec3 nd;
            if(m->kind==WR_PBR_SPLITTER) nd=rnd(rng)<m->splitter_R?wr_v3_reflect(ray.d,n):ray.d;
            else if(m->kind==WR_PBR_THINFILM) {
                double ci=fmax(0,fmin(1,wr_v3_dot(wo,n))); double nf=m->film_n, ns=m->substrate_n, d=m->film_d;
                wr_vec3 F;
                if(lambda>0) {double v=wr_film_reflectance_angle(nf,ns,d,lambda,ci); F=wr_v3(v,v,v);}
                else F=wr_v3(wr_film_reflectance_angle(nf,ns,d,610e-9,ci),wr_film_reflectance_angle(nf,ns,d,550e-9,ci),wr_film_reflectance_angle(nf,ns,d,460e-9,ci));
                T=wr_v3_mul(T,F); nd=wr_v3_reflect(ray.d,n);
            }
            else if (m->kind == WR_PBR_MIRROR) nd = wr_v3_reflect(ray.d, n);
            else {
                double ior=m->ior;
                if(lambda>0) { const wr_material *om=&s->materials[s->objects[h.obj].material]; if(om->surface==WR_SURF_DIELECTRIC && om->model!=WR_IOR_CONSTANT) { int valid=0; wr_cplx nc=wr_material_index(om,lambda,&valid); if(valid && nc.re>0) ior=nc.re; } }
                double eta = h.front ? 1.0 / ior : ior, ci = wr_v3_dot(wo, n), s2 = eta * eta * (1 - ci * ci);
                double F = 1.0; wr_vec3 rf = wr_v3_zero();
                if (s2 < 1) { double ct = sqrt(1 - s2), rs = (eta * ci - ct) / (eta * ci + ct), rp = (ci - eta * ct) / (ci + eta * ct); F = 0.5 * (rs * rs + rp * rp); wr_v3_refract(ray.d, n, eta, &rf); }
                if (s2 >= 1 || rnd(rng) < F) nd = wr_v3_reflect(ray.d, n); else { nd = rf; org = x; n = wr_v3_neg(n); }
            }
            if (m->kind == WR_PBR_MIRROR) T = wr_v3_mul(T, m->albedo);
            ray = wr_ray_make(org, nd); ray.tmin = EPS_T; spec_prev = 1; continue;
        }
        wr_vec3 alb = surface_albedo(m, x); had_diffuse = 1;
        if (m->wave) { wr_vec3 E; double v; if(line>=0 && wr_wave_line_at(s,r,x,line,&v)) L=wr_v3_add(L,wr_v3_scale(wr_v3_mul(T,alb),v/WR_PI)); else if(lambda<=0 && wr_render_wave_at(s,r,x,&E)) L=wr_v3_add(L,wr_v3_mul(T,wr_v3_scale(wr_v3_mul(alb,E),1.0/WR_PI))); }
        if(line<0) L = wr_v3_add(L, wr_v3_mul(T, sample_lamps(s, r, x, n, wo, m, alb, rng,lambda)));
        if (m->kind == WR_PBR_DIFFUSE) {   /* cosine sampling: f cos / pdf = albedo */
            wr_vec3 t, b; wr_v3_basis(n, &t, &b); double u1 = rnd(rng), u2 = rnd(rng), rr = sqrt(u1), ph = WR_TWO_PI * u2;
            wr_vec3 wi = wr_v3_add(wr_v3_scale(n, sqrt(fmax(0, 1 - u1))), wr_v3_add(wr_v3_scale(t, rr * cos(ph)), wr_v3_scale(b, rr * sin(ph))));
            T = wr_v3_mul(T, alb); ray = wr_ray_make(x, wi); bpdf = wr_v3_dot(n, wi) / WR_PI;
        } else {
            wr_vec3 wi; if (!sample_bsdf(m, n, wo, rng, &wi)) break;
            bsdf_val bv = eval_bsdf(m, alb, n, wo, wi); if (bv.pdf <= 0) break;
            T = wr_v3_mul(T, wr_v3_scale(bv.f, wr_v3_dot(n, wi) / bv.pdf)); ray = wr_ray_make(x, wi); bpdf = bv.pdf;
        }
        ray.tmin = EPS_T; spec_prev = 0; prev_x = x;
        if (depth >= 3) { double q = fmin(0.95, fmax(T.x, fmax(T.y, T.z))); if (rnd(rng) >= q) break; T = wr_v3_scale(T, 1 / q); }
    }
    return L;
}

wr_vec3 wr_render_radiance(const wr_scene *s,const wr_render *r,wr_ray ray,unsigned long long *rng)
{ if (r->have_blackhole) return wr_blackhole_trace_rgb(&r->bh, ray, r->sky, NULL); return radiance(s,r,ray,rng,0,-1); }
/* Separate ordinary broadband and discrete wave-line estimators. Both carry a
 * single wavelength along the entire path; XYZ accumulation occurs at film. */
static wr_vec3 spectral_sample(const wr_scene *s,const wr_render *r,wr_ray ray,unsigned long long *rng,double ynorm)
{
    if (r->have_blackhole) {
        double lambda = (400.0 + 300.0 * rnd(rng)) * 1e-9;
        double v = wr_blackhole_trace_spectral(&r->bh, ray, r->sky, lambda, NULL);
        double x, y, z;
        wr_cie_xyz(lambda, &x, &y, &z);
        return wr_v3_scale(wr_v3(x, y, z), v / ynorm);
    }
    double lambda,scale; int line=-1;
    if(r->have_wave && rnd(rng)<.5) {
        const wr_spectrum *sp=&s->lights[r->wave.light].spectrum;
        line=(int)(rnd(rng)*sp->n); lambda=sp->lambda[line]; scale=2.0*sp->n;
    } else { lambda=(400+300*rnd(rng))*1e-9; scale=(r->have_wave?2.0:1.0)/ynorm; }
    double v=radiance(s,r,ray,rng,lambda,line).x,x,y,z; wr_cie_xyz(lambda,&x,&y,&z);
    return wr_v3_scale(wr_v3(x,y,z),scale*v);
}

/* Each cell is a finite screen footprint. Compare its four child rays
 * using radiance contrast and geodesic topology; subdivide only where needed.
 * This is screen-space quadrature, not a propagated Jacobi beam. */
typedef struct { wr_vec3 rgb; wr_geodesic_info g; } gr_probe;
static gr_probe gr_probe_at(const wr_camera *c,const wr_render *r,int x,int y,double u,double v) {
    gr_probe p={0};
    p.rgb=wr_blackhole_trace_rgb(&r->bh,wr_camera_ray(c,x,y,u,v,.5,.5),r->sky,&p.g);
    return p;
}
static wr_vec3 gr_footprint(const wr_camera *c,const wr_render *r,int x,int y,double u,double v,double half,int depth,gr_probe center) {
    gr_probe q[4]; wr_vec3 sum=wr_v3_zero(); double h=half*.5, diff=0, scale=0; int edge=0;
    for(int i=0;i<4;i++) {
        q[i]=gr_probe_at(c,r,x,y,u+((i&1)?h:-h),v+((i&2)?h:-h));
        sum=wr_v3_add(sum,q[i].rgb);
        wr_vec3 a=q[i].rgb,b=center.rgb;
        diff=fmax(diff,fmax(fabs(a.x-b.x),fmax(fabs(a.y-b.y),fabs(a.z-b.z))));
        scale=fmax(scale,fmax(fabs(a.x),fmax(fabs(a.y),fabs(a.z))));
        if(q[i].g.escaped && center.g.escaped && wr_v3_dist(q[i].g.final_dir,center.g.final_dir)>0.025) edge=1;
        if(r->bh.ring_refine>0 && abs(q[i].g.steps-center.g.steps)>30) edge=1;
        edge |= q[i].g.captured!=center.g.captured || q[i].g.escaped!=center.g.escaped || q[i].g.disk_hits!=center.g.disk_hits;
    }
    if(depth>0 && (edge || diff>r->gr_filter_tol*(scale+0.01))) {
        sum=wr_v3_zero();
        for(int i=0;i<4;i++) sum=wr_v3_add(sum,gr_footprint(c,r,x,y,u+((i&1)?h:-h),v+((i&2)?h:-h),h,depth-1,q[i]));
    }
    return wr_v3_scale(sum,.25);
}

int wr_render_image(const wr_scene *s, const wr_render *r, double *rgb, char *err, size_t errlen)
{
    if (!s->has_camera) { if (err && errlen) snprintf(err, errlen, "scene has no camera"); return 0; }
    double ynorm=0; for(int i=0;i<300;i++){double x,y,z;wr_cie_xyz((400+i+.5)*1e-9,&x,&y,&z);ynorm+=y/300;}
    if(r->spectral_mode && r->have_wave && !r->direct_wave && !r->wave.spectral) { snprintf(err,errlen,"spectral cache missing"); return 0; }
    const wr_camera *c = &s->camera; int W = c->width, H = c->height;
    #pragma omp parallel for collapse(2) schedule(runtime)
    for (int ty = 0; ty < H; ty += 8)
      for (int tx = 0; tx < W; tx += 16)
        for (int y = ty; y < H && y < ty+8; y++)
          for (int x = tx; x < W && x < tx+16; x++) {
            if(r->have_blackhole && !r->spectral_mode && r->gr_filter_depth>0) {
                wr_vec3 a=gr_footprint(c,r,x,y,.5,.5,.5,r->gr_filter_depth-1,gr_probe_at(c,r,x,y,.5,.5));
                double *o=&rgb[3*((size_t)y*W+x)]; o[0]=a.x; o[1]=a.y; o[2]=a.z; continue;
            }
            unsigned long long st = 0x1234567ULL ^ ((unsigned long long)(y * W + x) + 1ULL) * 0xD1B54A32D192ED03ULL; (void)splitmix(&st); st = splitmix(&st); wr_vec3 acc = wr_v3_zero();
            double shiftx=rnd(&st), shifty=rnd(&st);
            for (int k = 0; k < r->spp; k++) {
                double jx=rnd(&st), jy=rnd(&st), lu=rnd(&st), lv=rnd(&st);
                if(r->have_blackhole) {
                    /* Randomly rotated low-discrepancy pixel footprint. */
                    jx=fmod(shiftx+(k+0.5)*0.7548776662466927,1.0);
                    jy=fmod(shifty+(k+0.5)*0.5698402909980532,1.0);
                }
                wr_ray ray = wr_camera_ray(c, x, y, jx, jy, lu, lv);
                wr_vec3 v = r->spectral_mode ? spectral_sample(s,r,ray,&st,ynorm) : wr_render_radiance(s, r, ray, &st);
                if (isfinite(v.x) && isfinite(v.y) && isfinite(v.z)) acc = wr_v3_add(acc, v);
            }
            acc = wr_v3_scale(acc, 1.0 / r->spp);
            if(r->spectral_mode) acc=wr_xyz_to_srgb_linear(acc.x,acc.y,acc.z);
            double *o = &rgb[3 * ((size_t)y * W + x)]; o[0] = acc.x; o[1] = acc.y; o[2] = acc.z;
        }
    return 1;
}

static double aces(double x) { x = fmax(0,x)*0.6; double v = (x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14); return fmin(fmax(v, 0), 1); }
static double srgb_enc(double v) { return v <= 0.0031308 ? 12.92 * v : 1.055 * pow(v, 1 / 2.4) - 0.055; }

int wr_render_bloom(double *rgb, int w, int h, double strength)
{
    if (!rgb || w < 1 || h < 1 || !(strength > 0.0) || !isfinite(strength)) return 0;
    size_t n = (size_t)w * (size_t)h * 3;
    double *hi = malloc(n * sizeof *hi);
    double *tmp = malloc(n * sizeof *tmp);
    double *acc = calloc(n, sizeof *acc);
    if (!hi || !tmp || !acc) { free(hi); free(tmp); free(acc); return 0; }
    for (int i = 0; i < w * h; i++) {
        double r = rgb[3 * i + 0];
        double g = rgb[3 * i + 1];
        double b = rgb[3 * i + 2];
        double lum = 0.2126 * r + 0.7152 * g + 0.0722 * b;
        double excess = fmax(0.0, lum - 0.85);
        double wgt = lum > 1e-9 ? excess / lum : 0.0;
        hi[3 * i + 0] = r * wgt;
        hi[3 * i + 1] = g * wgt;
        hi[3 * i + 2] = b * wgt;
    }
    int radii[3] = { 4, 12, 28 };
    double weights[3] = { 0.45, 0.35, 0.20 };
    for (int pass = 0; pass < 3; pass++) {
        int rad = (int)fmax(1, radii[pass] * h / 540.0);
        if (rad > w && rad > h) rad = w > h ? w : h;
        double sigma = rad * 0.45;
        double inv2s2 = 1.0 / (2.0 * sigma * sigma);
        double *kern = malloc((size_t)(2 * rad + 1) * sizeof *kern);
        if (!kern) { free(hi); free(tmp); free(acc); return 0; }
        double ksum = 0.0;
        for (int k = -rad; k <= rad; k++) {
            double v = exp(-(double)(k * k) * inv2s2);
            kern[k + rad] = v;
            ksum += v;
        }
        for (int k = 0; k <= 2 * rad; k++) kern[k] /= ksum;
        #pragma omp parallel for schedule(static)
        for (int y = 0; y < h; y++) {
            for (int x = 0; x < w; x++) {
                double sr = 0.0, sg = 0.0, sb = 0.0;
                for (int k = -rad; k <= rad; k++) {
                    int xx = x + k;
                    if (xx < 0) xx = 0;
                    if (xx >= w) xx = w - 1;
                    double kw = kern[k + rad];
                    const double *p = &hi[3 * ((size_t)y * (size_t)w + (size_t)xx)];
                    sr += p[0] * kw;
                    sg += p[1] * kw;
                    sb += p[2] * kw;
                }
                double *o = &tmp[3 * ((size_t)y * (size_t)w + (size_t)x)];
                o[0] = sr; o[1] = sg; o[2] = sb;
            }
        }
        #pragma omp parallel for schedule(static)
        for (int y = 0; y < h; y++) {
            for (int x = 0; x < w; x++) {
                double sr = 0.0, sg = 0.0, sb = 0.0;
                for (int k = -rad; k <= rad; k++) {
                    int yy = y + k;
                    if (yy < 0) yy = 0;
                    if (yy >= h) yy = h - 1;
                    double kw = kern[k + rad];
                    const double *p = &tmp[3 * ((size_t)yy * (size_t)w + (size_t)x)];
                    sr += p[0] * kw;
                    sg += p[1] * kw;
                    sb += p[2] * kw;
                }
                double *o = &acc[3 * ((size_t)y * (size_t)w + (size_t)x)];
                o[0] += sr * weights[pass];
                o[1] += sg * weights[pass];
                o[2] += sb * weights[pass];
            }
        }
        free(kern);
    }
    for (size_t i = 0; i < n; i++) rgb[i] += strength * acc[i];
    free(hi);
    free(tmp);
    free(acc);
    return 1;
}

int wr_render_write_ppm(const double *rgb, int w, int h, double exposure, const char *path)
{
    FILE *f = fopen(path, "wb"); if (!f) return 0;
    fprintf(f, "P6\n%d %d\n255\n", w, h);
    for (size_t i = 0; i < (size_t)w * h * 3; i++) { double v = srgb_enc(aces(exposure * rgb[i])); fputc((int)(255.0 * v + 0.5), f); }
    fclose(f); return 1;
}

/* Luminance-based filmic curve with hue-preserving highlight gamut compression. */
int wr_render_write_ppm_filmic(const double *rgb, int w, int h, double exposure, const char *path)
{
    FILE *f = fopen(path, "wb"); if (!f) return 0;
    fprintf(f, "P6\n%d %d\n255\n", w, h);
    for (size_t i=0; i<(size_t)w*h; ++i) {
        double c[3]; for(int k=0;k<3;k++) c[k]=fmax(0,exposure*rgb[3*i+k]);
        double y=.2126*c[0]+.7152*c[1]+.0722*c[2];
        double t=aces(y), gain=y>0?t/y:0;
        for(int k=0;k<3;k++) c[k]*=gain;
        double peak=fmax(c[0],fmax(c[1],c[2]));
        double sat=peak>1 && peak>t?(1-t)/(peak-t):1;
        for(int k=0;k<3;k++) { double v=fmin(1,fmax(0,t+sat*(c[k]-t))); fputc((int)(255*srgb_enc(v)+.5),f); }
    }
    return fclose(f)==0;
}

/* ------------------------------------------------------------------ cache files */
#define CACHE_MAGIC 0x57524332u
static uint64_t effective_cache_key(const wr_render *r) {
    if(!(r->adaptive_tol>0)) return r->cache_key;
    uint64_t bits=0; memcpy(&bits,&r->adaptive_tol,sizeof bits);
    return r->cache_key ^ bits ^ UINT64_C(0xa8e0000000000001);
}
int wr_wave_cache_save(const wr_render *r, const char *path)
{
    if (!r->have_wave || !r->wave.rgb) return 0;
    const wr_wavecache *w = &r->wave; FILE *f = fopen(path, "wb"); if (!f) return 0;
    unsigned m = w->spectral ? CACHE_MAGIC+1 : CACHE_MAGIC; int dims[2] = { w->nu, w->nv };
    double hdr[5] = { w->hu, w->hv, w->step, w->E0, w->peak_Y };
    uint64_t key=effective_cache_key(r);
    int ok = fwrite(&m, 4, 1, f) == 1 && fwrite(&key,sizeof key,1,f)==1 && fwrite(dims, sizeof dims, 1, f) == 1 && fwrite(hdr, sizeof hdr, 1, f) == 1 &&
             fwrite(w->rgb, sizeof(float), (size_t)w->nu * w->nv * 3, f) == (size_t)w->nu * w->nv * 3;
    if(ok && w->spectral) { size_t n=(size_t)w->nu*w->nv*w->spectral_lines; ok=fwrite(&w->spectral_lines,sizeof(int),1,f)==1 && fwrite(w->spectral,sizeof(float),n,f)==n; }
    fclose(f); return ok;
}
/* Loads a cache written for the same grid; the stored irradiance is rescaled to the scene's E0 (the field is linear in E0). */
int wr_wave_cache_load(wr_render *r, const char *path)
{
    if (!r->have_wave) return 0;
    wr_wavecache *w = &r->wave; FILE *f = fopen(path, "rb"); if (!f) return 0;
    unsigned m = 0; uint64_t key=0; int dims[2]; double hdr[5];
    if (fread(&m, 4, 1, f) != 1 || (m != CACHE_MAGIC && m != CACHE_MAGIC+1) || (r->spectral_mode && m != CACHE_MAGIC+1) || fread(&key,sizeof key,1,f)!=1 || key!=effective_cache_key(r) || fread(dims, sizeof dims, 1, f) != 1 || fread(hdr, sizeof hdr, 1, f) != 1 ||
        dims[0] != w->nu || dims[1] != w->nv || hdr[0] != w->hu || hdr[1] != w->hv || hdr[2] != w->step || hdr[3] <= 0) { fclose(f); return 0; }
    size_t n = (size_t)w->nu * w->nv * 3; free(w->rgb); w->rgb = malloc(n * sizeof(float));
    int ok = w->rgb && fread(w->rgb, sizeof(float), n, f) == n;
    free(w->spectral); w->spectral=NULL;
    if(ok && m==CACHE_MAGIC+1) { int nl=0; ok=fread(&nl,sizeof(int),1,f)==1 && nl>0 && nl<=WR_MAX_LINES && nl==w->spectral_lines; if(ok) { size_t ns=(size_t)w->nu*w->nv*nl; w->spectral=malloc(ns*sizeof(float)); ok=w->spectral && fread(w->spectral,sizeof(float),ns,f)==ns; w->spectral_lines=nl; } }
    fclose(f);
    if (!ok) { free(w->rgb); w->rgb=NULL; free(w->spectral); w->spectral=NULL; return 0; }
    double k = w->E0 / hdr[3]; for (size_t i = 0; i < n; i++) w->rgb[i] = (float)(w->rgb[i] * k);
    if(w->spectral) for(size_t i=0;i<(size_t)w->nu*w->nv*w->spectral_lines;i++) w->spectral[i]=(float)(w->spectral[i]*k);
    w->peak_Y = hdr[4] * k; return 1;
}
