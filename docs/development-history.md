# Wave Renderer

A CPU-based physically based ray tracer with integrated scalar wave optics, written in C17 with OpenMP. It renders ordinary 3D geometry, materials and lighting while computing diffraction and interference on physical scene surfaces. The camera observes those surfaces through the same path tracer as the rest of the scene.

![Optical experiments rendered by Wave Renderer](renders/experiments/gallery.png)

**Development status:** Phase 12.2 — research prototype. The original wave-optics experiments and later Kerr/plasma rendering scenes are retained. The renderer is not a calibrated astrophysical simulator.

## Features

- RGB and wavelength-sampled spectral path tracing; GGX metal and plastic, diffuse, dielectric, mirror and emissive materials.
- Direct illumination, indirect illumination, sphere and mesh light sampling, multiple importance sampling and Russian roulette.
- Complex scalar optical fields, coherent accumulation, Kirchhoff diffraction, spectral and adaptive irradiance caching, geometric visibility checks.
- Finite beam splitters and detector-port transport for interferometer scenes; angle-dependent thin-film reflection.
- BVH acceleration, OBJ geometry, scene files, camera overrides, OpenMP parallelism and binary P6 PPM output.

## Build and run

Requirements: a C17 compiler with OpenMP support (GCC recommended), GNU Make, standard C library and libm. Python 3 is optional for the experiment geometry generator. On Debian/Ubuntu, install `build-essential` if needed.

From the repository root:

```sh
make -j"$(nproc)"
mkdir -p renders
OMP_NUM_THREADS=8 ./build/wr_render scenes/double_slit.scene renders/test.ppm \
  --integrator spectral --wave adaptive --wave-tol 0.005 \
  --cache-step 0.0002 --cache renders/adaptive.cache \
  --spp 128 --size 480 300 --depth 5
xdg-open renders/test.ppm
```

The included release ZIP contains PPMs and caches; Git ignores these generated files by default. If a cache is absent or incompatible, the renderer builds it. Do not compile with `-ffast-math`: compensated summation depends on strict floating-point evaluation.

## Experiment gallery

All images below are actual renderer outputs at 960 × 600. The aperture and interferometer images were produced at 64 SPP; the thin-film image at 256 spectral SPP. The commands in the next section provide reproducible rendering configurations; exact pixel equality to the gallery is not guaranteed if cache, sampling or camera settings differ.

| Experiment | Scene | Preview |
|---|---|---|
| **Double slit** — Coherent contributions from two finite apertures | [`double_slit.scene`](scenes/double_slit.scene) | [![Double slit](renders/experiments/double_slit.png)](renders/experiments/double_slit.png) |
| **Single slit** — Finite aperture diffraction | [`single_slit.scene`](scenes/experiments/single_slit.scene) | [![Single slit](renders/experiments/single_slit.png)](renders/experiments/single_slit.png) |
| **Triple slit** — Three-aperture interference | [`triple_slit.scene`](scenes/experiments/triple_slit.scene) | [![Triple slit](renders/experiments/triple_slit.png)](renders/experiments/triple_slit.png) |
| **Diffraction grating** — Wavelength-dependent diffraction orders | [`diffraction_grating.scene`](scenes/experiments/diffraction_grating.scene) | [![Diffraction grating](renders/experiments/diffraction_grating.png)](renders/experiments/diffraction_grating.png) |
| **Circular aperture** — Airy diffraction | [`circular_aperture.scene`](scenes/experiments/circular_aperture.scene) | [![Circular aperture](renders/experiments/circular_aperture.png)](renders/experiments/circular_aperture.png) |
| **Michelson interferometer** — Recombined reflected optical paths | [`michelson.scene`](scenes/experiments/michelson.scene) | [![Michelson interferometer](renders/experiments/michelson.png)](renders/experiments/michelson.png) |
| **Mach–Zehnder interferometer** — Two beam-splitter optical paths | [`mach_zehnder.scene`](scenes/experiments/mach_zehnder.scene) | [![Mach–Zehnder interferometer](renders/experiments/mach_zehnder.png)](renders/experiments/mach_zehnder.png) |
| **Thin-film interference** — Angle- and wavelength-dependent coating reflection | [`thin_film.scene`](scenes/experiments/thin_film.scene) | [![Thin-film interference](renders/experiments/thin_film.png)](renders/experiments/thin_film.png) |

### Apparatus views

![Interferometer apparatus overview](renders/experiments/overviews.png)

[Michelson overview](renders/experiments/michelson_overview.png) · [Mach–Zehnder overview](renders/experiments/mach_zehnder_overview.png)

## Render every experiment

```sh
mkdir -p renders/experiments
export OMP_NUM_THREADS=8
./build/wr_render scenes/double_slit.scene renders/experiments/double_slit.ppm \
  --integrator spectral --wave adaptive --cache renders/experiments/double_slit.cache \
  --spp 64 --size 960 600 --depth 5
for name in single_slit triple_slit diffraction_grating circular_aperture michelson mach_zehnder; do
  ./build/wr_render "scenes/experiments/$name.scene" "renders/experiments/$name.ppm" \
    --integrator spectral --wave cached --cache "renders/experiments/$name.cache" \
    --spp 64 --size 960 600 --depth 5 || exit 1
done
./build/wr_render scenes/experiments/thin_film.scene renders/experiments/thin_film.ppm \
  --integrator spectral --spp 256 --size 960 600 --depth 5
```

Interferometer cache construction can be expensive. Use saved caches when compatible. The thin-film scene needs no detector cache. Run commands from the repository root; the geometry paths are part of the scene definitions.

## CLI reference

| Option | Meaning |
|---|---|
| `--spp N` | Samples per pixel |
| `--size W H` | Image resolution |
| `--depth N` | Maximum path depth |
| `--exposure X` | Display exposure |
| `--integrator rgb\|spectral` | Color transport mode |
| `--wave cached\|direct\|adaptive` | Wave evaluation method |
| `--cache FILE` | Read or write compatible illumination cache |
| `--cache-step METRES` | Override scene grid spacing |
| `--wave-tol FRACTION` | Adaptive sampled-error tolerance |
| `--view PX PY PZ TX TY TZ VFOV_DEG` | Override camera position, target and vertical field of view |

## Validation

```sh
./build/test_experiments
./build/test_nearfield
./build/test_unified
./build/test_spectral
./build/test_adaptive
OMP_NUM_THREADS=8 make test
```

Phase 8G experiment validation: **278 checks, zero failures** in the recorded run. See [actual test output](validation/phase8g-experiments.log).

| Experiment | Peak-normalized RMS intensity error |
|---|---:|
| Single slit | 0.008094% |
| Triple slit | 0.261557% |
| Diffraction grating | 0.320143% |
| Circular aperture | 0.088079% |
| Michelson | 0.359119% |
| Mach–Zehnder | 0.358080% |

Thin-film checks: maximum normal-incidence Airy error 2.84e-16; zero-thickness oblique Fresnel error 1.67e-16. The interferometer tests compare independent arm contributions and an unfolded Gaussian reference. These are specific benchmark errors, not global accuracy guarantees. Phase 8F completed 36 of 38 legacy programs; two timed out. Phase 8G targeted regression logs are included; a complete new regression run is not claimed.

## Architecture and limitations

The path tracer combines geometric transport with scalar wave illumination evaluated directly or cached on configured receiving surfaces. Coherent contributions are summed as complex amplitudes before conversion to intensity; independent spectral contributions are combined through the color pipeline. Fields follow the exp(-iωt) convention; distances and wavelengths use SI units.

This is not a full Maxwell solver. Intermediate wave interactions still use geometric approximations; geometric occlusion does not model all edge diffraction. Apertures and receiving surfaces require explicit configuration. Adaptive error estimates can miss undersampled structure. RGB-derived spectral reflectance is approximate; thin-film models and polarization support do not constitute full vector wave transport. Path-depth truncation and caustic clamping can introduce bias.

## Repository layout

```text
apps/                 command-line renderer
include/              public C headers
src/                  optics, geometry, materials and rendering
scenes/               original Phase 5h scenes and OBJ geometry
scenes/experiments/   seven additional scenes and generator
tests/                numerical and regression tests
renders/experiments/  gallery and release PPMs/caches
validation/           recorded validation logs
docs/                 design notes and historical documentation
```

Further reading: [Physically Based Rendering, 4th ed.](https://pbr-book.org/4ed/contents); Joseph W. Goodman, *Introduction to Fourier Optics*. Project-specific notes: [original transport design](docs/phase5_design.md), [wave-tracing primitives](docs/phase5g_wave_tracing.md), [unified renderer](docs/phase8_unified.md), [spectral rendering](docs/phase8d_spectral.md), [adaptive caching](docs/phase8e_adaptive.md), [validation](docs/phase8f_validation.md), and [historical README](docs/legacy_readme.md).

## Roadmap

Next: complete outstanding full-suite validation, improve generalized beam scattering and intermediate diffraction, then benchmark and optimize. The current implementation does not claim general wave path-integral transport.

## License

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

## Phase 9 — Kerr black hole (experimental)

```sh
make -j$(nproc)
./build/wr_render scenes/kerr_cinematic.scene kerr.ppm --size 1920 1080 --spp 16
```

The new `relativistic 1` scene option selects Cartesian outgoing Kerr–Schild null Hamiltonian integration with analytic metric derivatives, radius-controlled RK4, horizon capture, and circular equatorial emitter frequency shifts. The legacy approximation remains the default for existing scenes. `doppler` is ignored in relativistic mode: the full orbital shift is used. The camera uses a static observer with coordinate-space launch directions (not a full orthonormal tetrad); keep the camera outside the ergosphere. The disk is a procedural, partially transparent thermal surface, not a GRMHD or Novikov–Thorne simulation. Unresolved rays do not contribute sky light. RGB mode integrates a sampled thermal spectrum per hit; spectral mode also works through the existing interface. For convergence checks reduce `step_scale` and increase `steps` and samples. The image is a model visualization, not a prediction for a particular observed black hole.

### Phase 9 cinematic volumetric preset

```sh
make -j$(nproc)
./build/wr_render scenes/gargantua_cinematic.scene gargantua.ppm --size 1920 1080 --spp 16
```

`thickness` sets the disk Gaussian vertical scale height as a fraction of radius (0 retains the original surface model). The volumetric Kerr path integrates procedural thermal emission and absorption along geodesics. `doppler 1` retains the unmodified computed relativistic shift; lower values artistically soften the total shift. This is a cinematic procedural model, not GRMHD or a covariant plasma transfer solver. Bloom scales with image height. Use smaller step scales and compare renders for convergence.

### Gargantua IMAX and detail presets

`scenes/gargantua_imax.scene` uses a thinner disk, sheared nonperiodic multiscale density noise, a diffuse atmosphere, and finer integration steps near the emitting layer. `scenes/gargantua_detail.scene` reduces exposure and bloom to preserve highlights. Both are artistic procedural Kerr renders, not GRMHD simulations.

```sh
make -j$(nproc)
./build/wr_render scenes/gargantua_imax.scene imax.ppm --size 2560 1200 --spp 16
./build/wr_render scenes/gargantua_detail.scene detail.ppm --size 2560 1200 --spp 16
```

Black-hole suite: 7799 checks, zero failures. Full regression and full-resolution renders not verified in this pass.

### DNGR-inspired precision upgrade

`scenes/gargantua_dngr.scene` uses a static observer rest-frame launch, Kerr–Schild Hamiltonian RK4 step doubling with local error control, emitter-frame optical path length, and low-discrepancy pixel sampling. The optional `--hdr file.pfm` exports linear floating-point RGB after bloom, before display exposure and tone mapping. The artistic preset suppresses frequency shifts; set doppler to 1 for physical shifts. This is not DNGR: moving observers, Jacobi/elliptical beam propagation, caustic footprint filtering, and production lens models remain unimplemented. Reference: James et al. 2015, https://arxiv.org/abs/1502.03808.

```
./build/wr_render scenes/gargantua_dngr.scene gargantua.ppm --size 1920 900 --spp 32 --hdr gargantua.pfm
```

### Phase 9: adaptive relativistic pixel footprints

Use `--gr-filter 3 0.08` with RGB pinhole black-hole scenes. This replaces fixed SPP with deterministic quadtree pixel quadrature, refining where radiance or capture/escape/disk-hit topology changes. Depth 1 uses four area samples plus a center probe; depth 3 allows up to 85 total probes per pixel. The tolerance is a local contrast heuristic, not a guaranteed error bound. Thin features can evade probes; this is not DNGR's propagated elliptical Jacobi beam. Spectral and non-pinhole modes are deliberately rejected. Fixed SPP remains unchanged when the flag is omitted.

### Phase 9 — thermal atmosphere upgrade

`scenes/gargantua_physical.scene` enables `physical_disk 1`, a Newtonian zero-torque temperature profile normalized to the specified peak `temp`, a Gaussian grey absorption atmosphere with reference vertical `optical_depth`, and a diluted blackbody with `color_factor` (1–3). The color correction raises the temperature by that factor and reduces the bolometric normalization by its fourth power. `doppler 1` retains the full computed shift. Legacy presets remain available. This is a phenomenological thermal disk, not a Novikov–Thorne solution, GRMHD, or frequency-dependent plasma transport; density perturbations remain procedural. 

```sh
make -j$(nproc)
./build/wr_render scenes/gargantua_physical.scene preview.ppm --size 480 270 --spp 2
./build/wr_render scenes/gargantua_physical.scene physical.ppm --size 1920 1080 --gr-filter 3 0.08 --hdr physical.pfm
```

Validation: black-hole suite 7803 checks, zero failures; 240×135 single-sample preview rendered successfully. Full regression was not completed in this environment.

## Phase 9 extensions

See [Phase 9 physics and limitations](docs/phase9.md) for the new relativistic disk, ray-bundle, animation, plasma and Stokes interfaces.

## Phase 9.11 — Cinematography

Three optional presets retain the Phase 9 physics implementation:
- `gargantua_observatory.scene`: 13.6 degree camera elevation, full Doppler.
- `gargantua_portrait.scene`: 20.4 degree elevation, full Doppler.
- `gargantua_film.scene`: 8.9 degree elevation, lower optical depth and artistic Doppler moderation (0.38). Not a calibrated observation.

Use `--filmic` for a luminance-based tone curve with highlight gamut compression instead of independent RGB curves. HDR export is unchanged by this option; the legacy output remains default. Temperatures and exposure are aesthetic choices, not physical mass/accretion-rate calibration.

```
make -j$(nproc)
./build/wr_render scenes/gargantua_film.scene film.ppm --size 1920 1080 --gr-filter 3 0.05 --filmic --exposure 1.4 --hdr film.pfm
```

Validation: rebuilt renderer and Phase 9 test; Phase 9 checks passed; all three new scenes rendered at preview resolution and the filmic CLI rendered at 480x270, 2 spp. Full historical suite and high-resolution output not verified.

## Phase 10 — first integration increment

See [Phase 10 notes](docs/phase10.md) for implemented features, snapshot format and limitations.

```sh
make -j5
./build/wr_render scenes/gargantua_phase10.scene preview.ppm --size 480 270 --spp 2 --filmic --glare 0.06
./build/wr_render scenes/gargantua_phase10_physical.scene snapshot.ppm --size 480 270 --spp 2 --filmic --snapshot scenes/demo.wrp
```

### Phase 10 scientific increment
See [scientific increment documentation](docs/phase10_science.md) for optional HDF5 build, snapshot schema, covariant numerical APIs, tests and remaining limitations.

## Phase 11 — Astrophysical observations

New optional orbiting/moving-observer cameras, retarded two-snapshot interpolation, orbiting hotspots, analytic jet emission, frequency-band observation mode, temporal supersampling, and sampled Airy PSF. See [Phase 11 documentation](docs/phase11.md) for units, examples, validation and scientific limitations. Use `tools/orbit_movie.py` for orbit sequences.

## Phase 12 — CPU performance

See [Phase 12 performance notes](docs/phase12.md) and `benchmarks/phase12_portable.csv` / `benchmarks/phase12_native.csv`. The default portable build retains strict floating-point behavior. Optional `PERF=1 NATIVE=1` enables CPU-specific compilation; clean before switching. `--threads N` and `OMP_SCHEDULE` control the renderer's parallel scheduling. The benchmark utility compares identical HDR renders against a separately built baseline.

## Phase 12.2 — Shared spectral trajectories and compute acceleration

Frequency-band observations now trace one Kerr trajectory for up to 128 independent wavelength channels. AVX2 plasma interpolation and reusable two-grid interpolation stencils retain scalar fallback. The optional `--rk45` selects Dormand–Prince integration; `--gpu-psf R` attempts OpenCL image-plane diffraction with an explicit CPU fallback. Full GPU ray tracing is not implemented. See [Phase 12.2 documentation](docs/phase122.md), benchmark CSVs, and `tools/benchmark_phase122.py`.

```sh
make -j4 HDF5=1
./build/wr_render scenes/gargantua_phase11_radio.scene radio.ppm --size 1920 1080 --spp 1 --band radio --band-samples 8 --threads 4 --hdr radio.pfm
```

## Phase 13 — Curved-spacetime wave optics (initial research implementation)

See [Phase 13 documentation](docs/phase13.md) for the coherent path API, Kerr source-plane tracing, source shooting, point-mass diffraction, scalar Schwarzschild scattering, time-coordinate correction and tests. Run `make build/wr_grwave build/test_phase13` (use consistent HDF5 flags) and `./build/test_phase13`. The cinematic renderer remains incoherent by default. Full Kerr Maxwell propagation and automatic caustic/Maslov tracking remain future work.

## Phase 13.2

See [electromagnetic scattering and finite coherence](docs/phase132.md). Run `build/wr_grwave em`, `build/wr_grwave band`, or `build/wr_grwave fold` for CSV experiments.

### Interstellar-inspired showcase

`scenes/gargantua_interstellar.scene` is a cinematic, nearly edge-on thermal disk preset. Doppler contrast is deliberately moderated, and the sky is kept dark. No changes to the numerical solver are required.

```sh
./build/wr_render scenes/gargantua_interstellar.scene gargantua.ppm --size 1920 1080 --threads 8 --rk45 --gr-filter 3 0.05 --filmic --glare 0.025 --hdr gargantua.pfm
```

Preview tested at 480x270, 2 spp, four threads (12.9 seconds). High-resolution settings are suggested, not benchmarked.

### Gargantua cinematic texture upgrade

`scenes/gargantua_imax_v3.scene` enables `cinematic_bands 0.65`, an optional artistic modulation of the volumetric disk density and effective temperature (range 0–1, default 0). The bands use three warped logarithmic radial frequencies; a gated outer temperature enhancement brightens the foreground disk. This deliberately departs from the calibrated Novikov–Thorne thermal model. Existing scenes retain their previous behavior when the option is zero.

```sh
make -j8 HDF5=1 build/wr_render
./build/wr_render scenes/gargantua_imax_v3.scene gargantua.ppm --size 1920 1080 --threads 8 --rk45 --gr-filter 3 0.05 --filmic --glare 0.018 --hdr gargantua.pfm
```

Validated: HDF5 build, 7803 black-hole checks (zero failures), 480x270 preview at 2 spp (15.2 seconds). Full HD and full regression suite not tested. Fine bands can alias at low sample counts. The earlier V2 scene is an alternative with stronger bands and higher optical depth.

### Gargantua V3: irregular orbital streams

The optional `cinematic_streams` scene parameter (0–1, default 0) blends regular cinematic bands with anisotropic, domain-warped multiscale noise evaluated in co-rotating disk coordinates. It requires `physical_disk` and nonzero `cinematic_bands`. The temperature lift is artistic, not a calibrated physical model. Existing scenes retain their previous defaults.

```sh
make -j$(nproc) HDF5=1 build/wr_render
./build/wr_render scenes/gargantua_streams.scene gargantua.ppm --size 1920 1080 --threads 8 --rk45 --gr-filter 3 0.05 --filmic --glare 0.018 --hdr gargantua.pfm
```

Validated with HDF5-enabled compilation, 7803 black-hole checks (zero failures), and a 480x270 two-sample preview (13.9 seconds). Full HD and full regression suite not tested. See `renders/gargantua_v3.png`.

## Gargantua V4

See [V4 directional disk lighting](docs/gargantua_v4.md) and `scenes/gargantua_atmosphere.scene`.

### Experimental GPU thermal Kerr backend (Phase 12.3)

`--backend opencl --device 0` executes the V4 thermal Kerr ray tracer on an OpenCL GPU, rather than only optical filtering. See [GPU backend documentation](docs/gpu_kerr.md) for supported features, installation prerequisites and validation limitations. CPU remains the default; explicit GPU requests never silently fall back.

## Gargantua Studio

Optional progressive GPU desktop viewer: see [docs/gargantua_studio.md](docs/gargantua_studio.md).
