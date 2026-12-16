# Wave Tracer

**Relativistic ray tracing, spectral wave optics and an interactive GPU-powered black hole studio.**

[![CI](https://github.com/mahan-mohammadi/wave_tracer/actions/workflows/ci.yml/badge.svg)](https://github.com/mahan-mohammadi/wave_tracer/actions/workflows/ci.yml) ![Language](https://img.shields.io/badge/C-C17-555555) ![Compute](https://img.shields.io/badge/compute-OpenCL%201.2-467d43) ![License](https://img.shields.io/badge/license-MIT-blue)

![Gargantua-inspired black hole rendered by Wave Tracer](renders/gargantua_v4.png)

Wave Tracer is a Linux-first research rendering engine combining a conventional spectral path tracer, coherent optical experiments and Kerr-spacetime ray tracing. Gargantua Studio provides a desktop interface to explore a cinematic black hole with progressive GPU rendering. The gallery below contains actual renderer outputs and a screenshot of the desktop application, not AI-generated illustrations.

## Render gallery

<table>
  <tr>
    <td width="50%"><a href="renders/gargantua_v4.png"><img src="renders/gargantua_v4.png" alt="Gargantua V4 atmospheric accretion disk" width="100%"></a><br><b>Atmospheric Gargantua</b><br>Thin luminous disk and grazing-angle emission.</td>
    <td width="50%"><a href="renders/gargantua_v3.png"><img src="renders/gargantua_v3.png" alt="Irregular orbital plasma streams" width="100%"></a><br><b>Orbital plasma streams</b><br>Warped multiscale texture in the emitting volume.</td>
  </tr>
  <tr>
    <td><a href="renders/phase911/portrait.png"><img src="renders/phase911/portrait.png" alt="Higher inclination black hole portrait" width="100%"></a><br><b>Higher inclination</b><br>Alternative camera composition with full relativistic shifts.</td>
    <td><a href="renders/phase11/phase11_cinematic.png"><img src="renders/phase11/phase11_cinematic.png" alt="Analytic jet and accretion flow" width="100%"></a><br><b>Astrophysical environment</b><br>Experimental jet and hotspot model.</td>
  </tr>
</table>

### Scientific visualization

<table>
  <tr>
    <td width="50%"><a href="renders/phase11/radio_1080p.png"><img src="renders/phase11/radio_1080p.png" alt="Full HD grayscale radio observation" width="100%"></a><br><b>Radio-band observation</b><br>1920 × 1080; grayscale specific intensity at 220–240 GHz.</td>
    <td width="50%"><a href="renders/phase13/phase13_diffraction.png"><img src="renders/phase13/phase13_diffraction.png" alt="Gravitational diffraction numerical visualization" width="100%"></a><br><b>Wave-optics experiment</b><br>Frequency-dependent point-mass gravitational diffraction.</td>
  </tr>
</table>

These are outputs from different development presets, not a controlled scientific comparison. Click an image to open its original file.

## Gargantua Studio

[![Gargantua Studio desktop screenshot](renders/studio.png)](renders/studio.png)

The desktop application displays progressive renders and exposes camera, disk, spin, exposure and sampling controls. This screenshot shows the bundled reference render, not a live GPU performance measurement.

## Highlights

- Kerr–Schild null geodesics, adaptive RK4/RK45, gravitational lensing and relativistic frequency shifts.
- OpenCL GPU thermal ray tracing in FP64 or experimental FP32; OpenMP CPU reference backend.
- Volumetric accretion disks, Novikov–Thorne-inspired flux, orbital streams, atmospheric emission and cinematic HDR controls.
- Interactive camera, progressive sampling, cancellation, PNG/PFM export with Tk/Pillow.
- CPU spectral PBR path tracing, diffraction, interferometers, thin films and coherent optical experiments.
- Experimental plasma snapshots (optional HDF5), polarization, finite-bandwidth interference and Schwarzschild scalar/electromagnetic scattering.

## Quick start (Linux)

Arch Linux:

```sh
sudo pacman -S base-devel python tk python-pillow ocl-icd clinfo
```

Debian/Ubuntu:

```sh
sudo apt install build-essential python3 python3-tk python3-pil python3-pil.imagetk ocl-icd-libopencl1 clinfo
```

A compatible vendor OpenCL runtime is required for GPU rendering. Use the runtime matching your existing GPU driver; do not replace a working legacy driver with an incompatible version. `clinfo -l` should list a GPU. The CPU renderer does not require OpenCL.

```sh
git clone https://github.com/mahan-mohammadi/wave_tracer.git
cd wave_tracer
make -j"$(nproc)" build/wr_render build/wr_grwave
python3 tools/gargantua_viewer.py --device 0 --auto
```

Drag to orbit, scroll to zoom, and use Apply / Render to restart after editing parameters. See [Studio documentation](docs/gargantua_studio.md).

### CLI rendering

```sh
./build/wr_render scenes/gargantua_atmosphere.scene gargantua.ppm \
  --backend opencl --device 0 --gpu-fp32 --size 480 270 --spp 16 \
  --progressive 2 preview.ppm --filmic --glare 0.018 --hdr gargantua.pfm
```

For CPU rendering, omit the GPU and progressive flags and use `--threads 8 --rk45`. GPU selection is strict: a missing GPU causes an error rather than silently switching to CPU. FP32 is experimental; omit `--gpu-fp32` for FP64 where supported.

## Installation and packages

```sh
make -j"$(nproc)" build/wr_render build/wr_grwave
sudo make install PREFIX=/usr/local
wave-tracer-studio --device 0
```

Installed CLI commands: `wave-tracer`, `wave-tracer-grwave`, `wave-tracer-studio`. The renderer wrapper locates the installed kernel; use absolute scene paths or run from the shared asset directory (`/usr/local/share/wave-tracer` with the above prefix) for scenes with relative geometry references. The viewer uses bundled assets automatically. See [packaging guide](docs/packaging.md) for relocatable tarballs, Debian packages and Arch recipes. Release builds use portable compiler settings rather than machine-specific `-march=native`.

## Science and validation

```sh
make -j"$(nproc)" check
# Optional HDF5 support (install libhdf5-dev or hdf5 and pkg-config first):
make clean
make -j"$(nproc)" HDF5=1 check
# Full historical suite (may take considerably longer):
OMP_NUM_THREADS=4 make -j"$(nproc)" test
```

The targeted suite includes Kerr checks, host-side OpenCL math comparisons and phase-specific numerical tests. GPU tests can skip hardware execution when no GPU is present. The earlier non-progressive OpenCL renderer has been reported working on a Quadro M2000M; hardware validation of the latest progressive version remains pending. CI does not establish GPU performance or scientific calibration.

| Area | Details |
|---|---|
| GPU backend | [Kerr OpenCL](docs/gpu_kerr.md) |
| Astrophysics | [Phase 10 science](docs/phase10_science.md), [Phase 11](docs/phase11.md) |
| Wave optics | [Phase 13](docs/phase13.md), [electromagnetic scattering](docs/phase132.md) |
| Performance | [Phase 12](docs/phase12.md), [multiwavelength optimization](docs/phase122.md) |
| Visual presets | [Gargantua V4](docs/gargantua_v4.md) |
| Earlier experiments | [Development history](docs/development-history.md) |

## Scope and limitations

This is a research prototype, not a calibrated astrophysical simulator or a full Maxwell solver. The cinematic preset intentionally moderates Doppler contrast and uses artistic atmosphere/temperature modifications. GPU rendering supports the thermal disk path, not all CPU features (snapshots, polarized transfer, nonthermal plasma and adaptive footprints are not supported on GPU). Progressive accumulation and post-processing remain on CPU; camera edits restart the render. No real-time frame-rate guarantee is made.

## License and credits

MIT — see [LICENSE](LICENSE). Developed by Mahan Mohammadi. Gargantua is a cinematic inspiration from *Interstellar*; this independent project is not affiliated with the film or its creators.

Contributions and reproducible bug reports are welcome: see [CONTRIBUTING.md](CONTRIBUTING.md).
# Gargantua
