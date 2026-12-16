# Gargantua V4 — directional disk lighting

Build: `make -j8 HDF5=1 build/wr_render build/test_blackhole`.

Preview: `./build/wr_render scenes/gargantua_atmosphere.scene preview.ppm --size 480 270 --threads 4 --rk45 --spp 2 --filmic --glare 0.018`

Two opt-in physical-disk artistic parameters default to zero:
- `cinematic_atmosphere` (0–1) adds a diffuse Gaussian density layer with twice the core scale height and modest temperature reduction.
- `cinematic_grazing` (0–4) multiplies the local thermal source intensity by `1 + strength * exp(-mu^2/0.0225)`, where mu is the absolute vertical coordinate-ray direction cosine. This is an artistic proxy, not a comoving atmosphere calculation or a scattering solver. It affects both direct and lensed paths according to their local inclination.

The scene parser token capacity was expanded from 64 to 256 to accommodate long blackhole records. The scene uses lower optical depth and filament contrast, with a warmer temperature. Underlying Kerr geodesics unchanged. The moderate Doppler setting is artistic.

Validation: HDF5-enabled renderer compiled; blackhole suite 7803 checks, zero failures; 480x270, 2 spp preview completed in 14.1 s on four threads. Full HD, full historical regression, native LTO and physical atmosphere calibration unverified.
