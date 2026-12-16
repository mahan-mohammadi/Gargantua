# Phase 12.2 — Shared spectral trajectories and numerical acceleration

This increment builds on Phase 12's CPU renderer without changing the existing scene files, camera presets, default RK4 tolerance, RGB spectral quadrature, or physical approximations. The ordinary portable C17 build remains the reference. The optional numerical and GPU paths are explicitly selected; the scalar CPU path remains available.

## 12.11: One trajectory for many wavelengths

`wr_blackhole_trace_multi()` integrates 1–128 positive, finite observer wavelengths (in metres) on a single ray. Input and output arrays must not overlap. It stores a separate cumulative intensity and transmission for each wavelength; each channel stops accumulating at the same `1e-3` transmission threshold as the original monochromatic ray. Geometry, redshift, retarded time, plasma samples and material properties are reused. It handles volumetric and surface disks, approximate jet emission, and the escaped-ray background. `wr_observe_ray()` automatically uses this path for frequency-band observations; the independent monochromatic and Stokes APIs remain available. This is valid for the present wavelength-independent vacuum geodesics, not for dispersive plasma trajectories or coupled polarization transfer.

## 12.12 and 12.14: SIMD and plasma locality

- Eight fields of each `wr_plasma_cell` are packed into two AVX2 vectors. The eight trilinear corner weights are applied in the same order as the scalar reference. No alignment assumptions are made.
- GCC/Clang x86 runtime CPU detection selects the AVX2 implementation; other architectures and older CPUs use the scalar implementation. `wr_plasma_sample_scalar()` is exposed as a numerical reference.
- A spatial interpolation stencil (base cell, eight offsets, eight weights) is resolved once for compatible time-adjacent grids and reused by `wr_plasma_sample_pair()`. The renderer integrates that path into retarded two-snapshot sampling. Incompatible library-supplied grids retain independent lookup behavior.
- This optimizes the existing fixed 16^3 AoS grid. It does not introduce large, sparse, compressed, out-of-core, or general GRMHD grid structures, and the spectral transcendental functions are not explicitly SIMD-vectorized.

## 12.13: Optional Dormand–Prince RK45

`--rk45` selects an embedded Dormand–Prince 5(4) pair for the Kerr Hamiltonian ODE. The fifth-order estimate advances the state; the difference with the fourth-order estimate supplies a normalized local error estimate. The current geometric step cap and thin-disk/ring restrictions are retained; rejected trials halve the step, reusing the initial derivative. The tolerance remains 2e-9, but the error estimator differs from step-doubled RK4. After 16 failed trials, the existing RK4 adaptive integrator is used with the reduced step. This does not claim global convergence or identical trajectories near critical photon orbits. RK4 remains the default. The separate tangent/geodesic-deviation solver is unchanged.

## 12.15: Optional OpenCL optical compute backend (partial)

`--gpu-psf R` attempts a GPU OpenCL 1.2 Airy diffraction filter with the same truncated sampled kernel and edge-weight redistribution as `--psf R`. The host dynamically loads `libOpenCL.so.1` on Linux, so no OpenCL headers or link-time OpenCL dependency are required. The selected device must be a GPU exposed through an installed ICD. The filter uses float32, unlike the CPU's double-precision reference; it is an optional image-plane operation, not the scientific ray-transfer solver. The CLI logs a reason and falls back to CPU if no GPU is available or execution fails. In band mode, raw PFM intensity is written before display filtering, as in Phase 11.

The embedded kernel passed an offline OpenCL C 1.2 syntax check. The OpenCL loader is present in the validation environment but exposes no GPU; execution and speedup on actual hardware are unverified. `test_gpu` checks that failure does not alter the input, skips only when the runtime/device is absent, and compares numerical accuracy and total flux with the CPU on a usable device. Full GPU Kerr geodesics, spectral plasma transfer, and polarized tracing remain outstanding. There is no claim of GPU rendering speedup.

## Build and usage

```sh
make clean
make -j4 HDF5=1

# Shared trajectory multi-frequency observation (default for --band)
./build/wr_render scenes/gargantua_phase11_radio.scene radio.ppm \
  --size 1920 1080 --spp 1 --band radio --band-samples 8 --threads 4 --hdr radio.pfm

# Faster optional integrator, cinematic preset, preserved filmic color pipeline
./build/wr_render scenes/gargantua_phase11.scene film.ppm \
  --size 1280 720 --spp 4 --rk45 --threads 4 --filmic --glare 0.025 --hdr film.pfm

# Optional GPU image-plane diffraction (logs fallback if GPU absent)
./build/wr_render scenes/gargantua_phase11.scene optics.ppm \
  --size 640 360 --spp 2 --gpu-psf 1.5 --filmic

# For a host-specific compiler build (clean before switching)
make clean
make -j4 HDF5=1 PERF=1 NATIVE=1 build/wr_render
```

## 12.16: Benchmarking and validation

`tools/benchmark_phase122.py` accepts comma-separated dimensions, spectral sample counts, thread counts, optional baseline, and optional RK45 comparison. It alternates versions and records median wall time, SHA-256 HDR hashes, repeatability and speedup. It requires Python 3 standard library only.

```sh
python3 tools/benchmark_phase122.py --baseline /path/to/phase12/build/wr_render \
  --resolutions 80x45,160x90 --samples 1,4,8 --threads 4 --repeats 3
python3 tools/benchmark_phase122.py --band rgb --scene scenes/gargantua_phase11.scene \
  --resolutions 160x90 --rk45 --threads 4 --repeats 3
python3 tools/benchmark_phase122.py --resolutions 1920x1080,3840x2160 \
  --samples 8 --threads 4 --repeats 1 --rk45
```

Measured results (four-thread CPU container, not ThinkPad P50):

| Test | Baseline | New path | Speedup |
|---|---:|---:|---:|
| Radio, 80x45, 1 spp, 1 frequency | 0.115827 s | 0.116342 s | 1.00x |
| Radio, 80x45, 1 spp, 4 frequencies | 0.376998 s | 0.106850 s | 3.53x |
| Radio, 80x45, 1 spp, 8 frequencies | 0.760343 s | 0.113494 s | 6.70x |
| RGB cinematic, 160x90, 1 spp, RK4 vs RK45 | 1.225950 s | 0.924285 s | 1.33x |

Each short benchmark is the median of three runs. All three spectral PFM hashes matched the Phase 12 portable baseline. RK45's tested RGB PFM relative L1 difference was 2.0524e-11, max absolute difference 5.9605e-8, RMSE 4.0496e-10. This is a limited image comparison, not a global error bound. A single Full HD radio render (1920x1080, 1 spp, eight frequency samples, default RK4) took 57.5 s of rendering time, 57.67 s wall time; no Full HD baseline comparison was run. A single 4K radio render (3840x2160, 1 spp, eight frequency samples, optional RK45) took 171.7 s rendering time, 172.56 s wall time. These high-resolution runs use different integrators and are not a controlled scaling comparison. The 4K run overlapped final compilation near its end; this is a single shared-container observation, not an isolated throughput benchmark. Both high-resolution runs used the shared-trajectory path before the final two-snapshot stencil refactor; the radio scene does not use external snapshots. See `benchmarks/phase122_spectral.csv`, `benchmarks/phase122_rk45.csv` and `benchmarks/phase122_hd.csv` for evidence.

Targeted validation includes 385 plasma/jet wavelength comparisons with exact scalar agreement, legacy and thermal paths, 128-channel bounds, RK45 direction comparison, SIMD/scalar and paired-grid comparisons, and the Phase 9–11/GR science/black hole regression tests. The full historical optical-rendering test suite and native-CPU LTO configuration are not revalidated here. All physical-model limitations from the Phase 10 and Phase 11 documentation still apply.
