#include <math.h>
#include <stdlib.h>
#include "wr_test.h"
#include "wr_blackhole.h"
#include "wr_render.h"
#include "wr_optics.h"

static double luminance(wr_vec3 c)
{
    return 0.2126 * c.x + 0.7152 * c.y + 0.0722 * c.z;
}

int main(void)
{
    CHECK_NEAR(wr_blackhole_horizon(1.0, 0.0), 2.0, 1e-12);
    CHECK_NEAR(wr_blackhole_isco(1.0, 0.0), 6.0, 1e-12);
    CHECK(wr_blackhole_isco(1.0, 0.998) < 1.3);

    CHECK_NEAR(wr_blackhole_disk_temperature(49.0/36,1,10000),10000,1e-9);
    CHECK_NEAR(wr_blackhole_disk_temperature(1,1,10000),0,1e-12);
    CHECK(wr_blackhole_disk_temperature(10,1,10000)<5000);
    CHECK_NEAR(pow(1.7,5)*wr_blackhole_planck(1.7*550e-9,6000)/wr_blackhole_planck(550e-9,1.7*6000),1,1e-12);
    wr_blackhole bh;
    wr_blackhole_default(&bh);
    bh.mass = 1.0;
    bh.spin = 0.0;
    bh.disk_intensity = 0.0;
    bh.starfield = 0;
    bh.step_scale = 0.02;
    bh.max_dist = 300.0;
    bh.max_steps = 8000;
    CHECK(wr_blackhole_prepare(&bh));

    double bc = 3.0 * sqrt(3.0);
    wr_geodesic_info info;
    wr_ray r_in = wr_ray_make(wr_v3(bc - 0.15, 0.0, 80.0), wr_v3(0.0, 0.0, -1.0));
    wr_blackhole_trace_rgb(&bh, r_in, wr_v3_zero(), &info);
    CHECK(info.captured == 1);

    wr_ray r_out = wr_ray_make(wr_v3(bc + 0.15, 0.0, 80.0), wr_v3(0.0, 0.0, -1.0));
    wr_blackhole_trace_rgb(&bh, r_out, wr_v3_zero(), &info);
    CHECK(info.captured == 0);
    CHECK(info.escaped == 1);

    double b_weak = 40.0;
    wr_ray r_weak = wr_ray_make(wr_v3(b_weak, 0.0, 250.0), wr_v3(0.0, 0.0, -1.0));
    wr_blackhole_trace_rgb(&bh, r_weak, wr_v3_zero(), &info);
    CHECK(info.escaped == 1);
    double cos_ang = fmax(-1.0, fmin(1.0, wr_v3_dot(r_weak.d, info.final_dir)));
    double defl = acos(cos_ang);
    double expected_defl = 4.0 * bh.mass / b_weak + 15.0 * WR_PI * bh.mass * bh.mass / (4.0 * b_weak * b_weak);
    CHECK_NEAR(defl, expected_defl, 0.002);

    bh.relativistic = 1;
    wr_blackhole_trace_rgb(&bh, r_in, wr_v3_zero(), &info);
    CHECK(info.captured == 1);
    wr_blackhole_trace_rgb(&bh, r_out, wr_v3_zero(), &info);
    CHECK(info.escaped == 1 && !info.captured);

    wr_blackhole kerr;
    wr_blackhole_default(&kerr);
    kerr.mass = 1.0;
    kerr.spin = 0.92;
    kerr.disk_inner = 2.5;
    kerr.disk_outer = 14.0;
    kerr.disk_temp = 6200.0;
    kerr.disk_intensity = 3.0;
    kerr.doppler = 0.8;
    kerr.starfield = 0;
    CHECK(wr_blackhole_prepare(&kerr));

    wr_ray r_left = wr_ray_make(wr_v3(-5.0, 4.0, 20.0), wr_v3_normalize(wr_v3(0.0, -4.0, -20.0)));
    wr_ray r_right = wr_ray_make(wr_v3(5.0, 4.0, 20.0), wr_v3_normalize(wr_v3(0.0, -4.0, -20.0)));
    wr_geodesic_info il, ir;
    wr_vec3 cl = wr_blackhole_trace_rgb(&kerr, r_left, wr_v3_zero(), &il);
    wr_vec3 cr = wr_blackhole_trace_rgb(&kerr, r_right, wr_v3_zero(), &ir);
    CHECK(il.disk_hits >= 1);
    CHECK(ir.disk_hits >= 1);
    CHECK(luminance(cl) > luminance(cr));

    char err[256];
    wr_scene s;
    wr_render r;
    CHECK(wr_render_load("scenes/gargantua.scene", &s, &r, err, sizeof err));
    CHECK(r.have_blackhole == 1);
    s.camera.width = 48;
    s.camera.height = 27;
    r.spp = 2;
    double *rgb = malloc((size_t)48 * 27 * 3 * sizeof *rgb);
    CHECK(rgb != NULL);
    CHECK(wr_render_image(&s, &r, rgb, err, sizeof err));
    CHECK(wr_render_bloom(rgb, 48, 27, r.bloom));
    double max_v = 0.0;
    for (int i = 0; i < 48 * 27 * 3; i++) {
        CHECK(isfinite(rgb[i]));
        if (rgb[i] > max_v) max_v = rgb[i];
    }
    CHECK(max_v > 0.5);

    r.spectral_mode = 1;
    CHECK(wr_render_image(&s, &r, rgb, err, sizeof err));
    double max_s = 0.0;
    for (int i = 0; i < 48 * 27 * 3; i++) {
        CHECK(isfinite(rgb[i]));
        if (rgb[i] > max_s) max_s = rgb[i];
    }
    CHECK(max_s > 0.2);

    free(rgb);
    wr_render_free(&r);
    wr_scene_free(&s);
    TEST_REPORT("blackhole");
}
