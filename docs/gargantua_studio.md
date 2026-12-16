# Gargantua Studio

Optional Python/Tk/Pillow desktop viewer over the existing C17/OpenCL thermal renderer. It does not use a software ray tracer or require OpenGL interop. The renderer is strict OpenCL GPU only; no silent CPU fallback. On Arch, install Python, Tk and Pillow (typically `python`, `tk`, `python-pillow`).

```
make -j$(nproc) PERF=1 NATIVE=1 build/wr_render
python tools/gargantua_viewer.py --device 0
```

FP32 is the default in the viewer (experimental precision); select FP64 for reference. Set target samples and pass size, then Apply / Render. Orbit by dragging and releasing the mouse, dolly using scroll. Change sliders then Apply. Edits restart the renderer and discard old accumulation; the last completed displayed image remains until the first new pass arrives. GPU context and compiled program persist for all passes in one render, not across camera changes. Stop terminates the child process. Save the displayed image or export the finished PFM. The initial display is the bundled V4 reference render. The viewer isn't a real-time simulation or OpenGL/ImGui interface.

CLI progressive example:
```
./build/wr_render scenes/gargantua_atmosphere.scene final.ppm --backend opencl --device 0 --gpu-fp32 --size 480 270 --spp 16 --progressive 2 preview.ppm --filmic --glare 0.018 --hdr final.pfm
```

Each pass traces a disjoint range of deterministic sample indices. Host accumulation is a weighted linear HDR mean, with tone mapping and bloom/glare applied to copies only. A complete preview is atomically renamed into place and `progress N` printed. PFM is written at completion; progressive mode currently disallows PSF to avoid preview/final mismatches. Output and preview must be distinct paths. GPU kernel source is located relative to the project root.

Validation: portable C17 build, OpenCL 1.2 FP32/FP64 offline syntax, 7803 black-hole checks, host kernel comparison (1296 pixels, peak-normalized error 4.31e-14), disjoint 2+3+2 sample batches vs 7 samples (1.40e-16 peak-normalized difference), Tk startup under Xvfb. No accessible OpenCL device here: updated GPU execution, hardware speed and GPU numerical equivalence still need local testing. Existing GPU support excludes snapshots, nonthermal plasma, stars and adaptive footprints. Post-processing and accumulation remain on CPU; display uses Tk/Pillow. No GPU adaptive sampling or GPU post-processing added in this increment.
