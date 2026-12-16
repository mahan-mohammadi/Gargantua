# Phase 12.3 — OpenCL thermal Kerr renderer

Run from the project root on Linux. `make -j$(nproc) build/wr_render` needs no OpenCL headers; the runtime loads `libOpenCL.so.1`. Install a GPU OpenCL ICD appropriate for your GPU and verify with `clinfo -l`. The backend selects GPU devices only (zero-based across platforms); no CPU fallback. The device name and precision are printed. On devices without FP64, explicitly try `--gpu-fp32` (experimental, relaxed 2e-6 local integration tolerance vs 2e-9 in FP64). FP32 uses a normalized Planck formula to avoid underflow. Neither precision has been run on a GPU in the development container.

```
./build/wr_render scenes/gargantua_atmosphere.scene preview.ppm --backend opencl --device 0 --size 160 90 --spp 2 --filmic --hdr preview.pfm
```

The GPU runs camera sampling, the Kerr–Schild Hamiltonian, adaptive Dormand–Prince RK45 (with RK4 fallback on difficult steps), retarded time, NT disk temperature interpolation, noise, bands, streams, atmosphere, directional emission, Doppler shift, 16-wavelength blackbody/CIE integration and front-to-back transfer. Each work item traces a pixel's samples. The flux table is computed on the host and shared in device memory. GPU dispatches are batched. The host still performs scene parsing, image bloom, glare, tone mapping and file output. The optional prior GPU PSF remains independent. No GPU runtime is bundled.

Supported subset: pinhole camera, static observer, volumetric physical Novikov–Thorne thermal disk, uniform spp, constant sky. The backend always uses RK45 irrespective of the CPU integrator flag. Unsupported features fail explicitly: adaptive GR pixel footprints, spectral observation modes, nonthermal plasma, snapshots, jets, procedural stars/galaxy, moving observers, temporal integration, Stokes export and wave caches. Use CPU for those. This is not a GPU port of the entire renderer.

## Validation

- C17 host build and 7,803 black-hole regression checks passed.
- Clang OpenCL 1.2 syntax validation passed for both precision modes.
- `OMP_NUM_THREADS=4 ./build/test_gpu_kernel_host`: exact kernel source compiled as C and compared against the original CPU reference on the V4 scene (48x27, 2 spp, RK45), 1,296 pixels; peak-normalized max error 4.30478506e-14, relative L2 3.86443425e-14, no invalid pixels. This is a host-side FP64 mathematical comparison, NOT GPU execution.
- No OpenCL GPU device accessible in the development container; strict backend error confirmed. No GPU speedup or image equivalence on GPU hardware has been measured. FP32 numerical image equivalence remains unverified.

## Hardware comparison

Use `python3 tools/benchmark_gpu.py --width 160 --height 90 --spp 2` for a matched CPU/GPU render comparison. Results include wall time (including startup and compilation), HDR differences, device diagnostics. Add `--fp32` for experimental mode. Increase size and spp only after successful small tests. On low-power GPUs, FP64 can be slower than CPU; benchmark before assuming a speedup.
