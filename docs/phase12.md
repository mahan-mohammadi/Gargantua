# Phase 12 — CPU performance

This increment preserves the Phase 11 camera, scene and physics interface. It does not change ray step tolerances, sample counts, spectral band counts or the adaptive filter criterion.

## Changes

- Reuse the initial Hamiltonian RHS across full and half RK4 steps, including rejected trials (11 rather than 12 RHS evaluations per initial attempt).
- Reuse the endpoint Kerr metric for velocity and radius; avoid computing unused momentum derivatives.
- Skip legacy procedural disk evaluation when the physical disk model overwrites its output.
- Cache the per-ray CIE quadrature weights and Planck reference; hoist wavelength-independent synchrotron and absorption factors out of the spectral loop; reuse trigonometric values across noise octaves.
- Schedule 16x8 image tiles with OpenMP runtime scheduling. Pixel seeds and per-pixel accumulation order remain unchanged. The CLI defaults to dynamic,2 unless OMP_SCHEDULE is supplied. `--threads N` sets the thread count. Existing library callers can use omp_set_schedule.
- Optional PERF=1 (O3 and LTO) and NATIVE=1 (march=native) profiles; neither adds fast-math. Clean between build configurations. Native binaries should not be redistributed to different CPU architectures.

## Reproduction

```
make clean
make -j4 HDF5=1
OMP_SCHEDULE=dynamic,2 ./build/wr_render scenes/gargantua_phase11.scene output.ppm --size 480 270 --spp 2 --threads 4 --filmic --hdr output.pfm
python3 tools/benchmark_phase12.py --baseline /path/to/phase11/build/wr_render --threads 1,2,4 --repeats 3
```

For the native profile use `make clean && make -j4 HDF5=1 PERF=1 NATIVE=1 build/wr_render`. The renderer-only target avoids linking all historical tests with LTO.

## Evidence and limits

Three alternating runs per executable at 160x90, 1 spp, 4 OpenMP threads, same scene and options, wall-clock median, container limited to four CPU cores. Portable: 1.7055 s baseline, 1.3432 s candidate (1.270x); native: 1.7119 s baseline, 1.3415 s candidate (1.276x). PFM SHA-256 hashes identical across each set. An odd-sized 73x41 adaptive depth-2 render produced identical PFM files with one thread/dynamic and four threads/static. Targeted portable tests test_blackhole (7803 checks), test_phase9, test_phase10, test_grscience and test_phase11 passed. Native renderer built and rendered; full LTO test build timed out and is not validated. Compiler emits existing warnings in other source modules. No full historical regression, Full HD/4K benchmark, explicit SIMD kernel, GPU backend, or hardware-counter profiling yet. No claims of global bitwise equivalence beyond tested outputs. No changes to scientific limitations from Phase 11.
