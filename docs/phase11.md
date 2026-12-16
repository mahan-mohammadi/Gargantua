# Phase 11: astrophysical observations and cameras

This increment builds on Phase 10 science. It is not a GRMHD simulator or a calibrated observatory simulator.

## Camera and temporal sampling
`--orbit R ELEV AZ` uses R in gravitational radii and angles in degrees about the black-hole axis. `--view` remains available for arbitrary static pinhole positioning. `--observer-beta X Y Z` specifies local static tetrad velocity in world-oriented components, units c; for a past-directed look n, the boost maps to the static direction and multiplies the frequency shift by 1/[gamma(1-beta dot n)]. The ray launch remains restricted to locations where a static tetrad exists. No moving-camera polarization export. `--shutter WIDTH N` averages N midpoint observation times across a shutter interval in M units, at fixed camera position. For camera motion, the Python orbit tool renders distinct camera positions per frame; no continuous camera-motion blur.

`--snapshot A --snapshot-next B T0 T1` interpolates compatible grids at the retarded coordinate time along each ray, clamping outside the time interval. Grid density, temperature, magnetic field and coordinate velocity are interpolated independently; no fluid evolution is solved. HDF5 schema from Phase 10 remains unchanged. `--hotspot STRENGTH` adds an orbiting emissivity/density perturbation at approximately 8M. `--jet STRENGTH` adds optically thin, bipolar analytic synchrotron emission in a sheath; the flow uses a prescribed coordinate velocity and a power-law spectral proxy. No self-absorption within the jet or jet polarization, no MHD evolution. The existing disk still supplies foreground attenuation.

## Bands and optics
`--band radio|infrared|visible|uv|xray|gamma` or `--frequency LOW_HZ HIGH_HZ` selects a frequency interval. `--band-samples N` uses midpoint integration in log frequency, weighted by frequency to estimate mean I_nu. The output is normalized to the specific intensity of the reference Planck spectrum at 550 nm and 5800 K, expressed per Hz. PFM stores the raw three-channel replicated scalar *before* display normalization or optical filtering. PPM is normalized by its own peak and shown in grayscale, so compare raw PFM rather than display brightness. Frequencies outside visible use no RGB background extrapolation. Radio/IR emission uses the existing approximate synchrotron law and absorption, which are not physically calibrated; UV/X-ray/gamma are exploratory extrapolations only (no Comptonization, bremsstrahlung, pair physics or high-energy cutoffs). Gamma output is especially not a prediction. Band mode does not support GR adaptive filtering. `--psf R` applies a sampled circular Airy intensity kernel with first zero radius R pixels, truncated to a finite square, conserving flux; edge weights returned to center. This is a shift-invariant display approximation, not full wave optics in curved spacetime. RGB HDR includes applied optics as before.

## Example
```
make -j HDF5=1
./build/wr_render scenes/gargantua_phase11.scene preview.ppm --size 480 270 --spp 2 --orbit 35 15 0 --hotspot 1.6 --jet .018 --filmic --glare .025 --psf .85
./build/wr_render scenes/gargantua_phase11_radio.scene radio.ppm --size 320 180 --spp 2 --band radio --band-samples 4 --orbit 40 22 0 --jet .03 --filmic --hdr radio.pfm
python3 tools/orbit_movie.py --frames 120 --width 640 --height 360
ffmpeg -framerate 30 -i frames/frame_%05d.ppm -c:v libx264 -pix_fmt yuv420p orbit.mp4
```

## Tests and limitations
Targeted tests: test_phase11, test_phase9, test_phase10, test_grscience, test_blackhole. Camera aberration checked against analytic flat local-tetrad cases, orbit geometry, snapshot interpolation, PSF flux and constant preservation, dark band and invalid parameters. Preview at 240x135, radio at 160x90. No full historical suite or high-resolution convergence tests in this increment. Existing incomplete coupled Stokes transfer and optical Jacobi map remain incomplete. Native simulation-specific adapters, actual GRMHD data, external calibrated spectral maps, physical binary-star and tidal-disruption dynamics, complete high-energy emission mechanisms, sensor throughput and camera trajectory integration during exposure remain future work.
