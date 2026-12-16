# Phase 9: relativistic disk and plasma rendering

Existing phases 9.1–9.5 are retained. The new scene `scenes/gargantua_phase9.scene` enables the following opt-in extensions.

- 9.6: `nt_disk 1` uses the Page–Thorne zero-torque equatorial circular-orbit flux, numerically integrated in geometrized units. A 512-point logarithmic table is prepared once. Temperature is normalized to the peak in the modeled interval, not an absolute mass/accretion-rate calibration. The inner edge may be outside ISCO; returning radiation and disk self-gravity are not included.
- 9.7: `wr_blackhole_bundle` estimates endpoint position and direction derivatives by centered differences of four neighboring Kerr rays. It rejects captured/non-escaping bundles. Endpoints are at individual escape events, not a common affine parameter; this is not a covariant optical Jacobi matrix. Adaptive image sampling also checks outgoing-direction changes.
- 9.8: `time` (in M), `turbulence` (0–1) animate a sheared procedural disk pattern using the integrated past-directed Kerr–Schild coordinate time. This is not a fluid evolution or MHD simulation.
- 9.9: `synchrotron`, `plasma_tau`, `plasma_index` (2–5) add normalized nonthermal power-law emissivity and absorption, approximate pitch-angle dependence, and wavelength-dependent scalar transfer. The reference wavelength is 550 nm; normalization is artistic, not physical plasma units. Spectral mode is recommended, because RGB mode uses reference-band foreground attenuation. No thermal synchrotron kernel or physical density/field calibration.
- 9.10: `faraday` adds approximate wavelength-dependent rotation to linear Stokes emissivity. `wr_blackhole_trace_stokes` returns I,Q,U,V; V is zero by construction. The screen basis is a fixed projection proxy, not parallel transported. No dichroism, conversion, or full covariant polarized transfer. The CLI writes center-ray monochromatic Stokes CSV, independent of RGB sampling and exposure.

## Build and use

```
make -j$(nproc)
./build/test_phase9
./build/test_blackhole
./build/wr_render scenes/gargantua_phase9.scene preview.ppm --size 480 270 --spp 2 --time 0 --stokes stokes.csv 550
./build/wr_render scenes/gargantua_phase9.scene spectral.ppm --size 640 360 --integrator spectral --spp 64 --hdr spectral.pfm
```

Validation: phase9 checks and legacy blackhole suite (7803 checks) passed. 480x270 RGB and Stokes output generated. Full regression suite not rerun. No external GRMHD or polarized reference comparison performed.
