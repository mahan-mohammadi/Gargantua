# Contributing

Build with `make -j$(nproc) check` before opening a PR. Keep CPU reference behavior intact; new cinematic effects must be opt-in. Avoid fast-math in numerical solvers. Include numerical tolerances, a reproducible command and reference data for physics changes. For GPU reports include GPU model, driver, OpenCL platform, FP32/FP64 mode, scene and complete error output. Do not include generated PPM/PFM images or build products in commits. Small PNG reference images are welcome.
