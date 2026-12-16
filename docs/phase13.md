# Phase 13: coherent propagation in curved spacetime

This increment adds a separate research-oriented scalar wave module, while preserving the incoherent thermal renderer. It is not a full electromagnetic or Kerr wave equation solver.

## Build and reproducible experiments

```
make clean
make -j$(nproc) HDF5=1 build/wr_render build/wr_grwave build/test_phase13
./build/test_phase13
./build/wr_grwave > lens.csv
./build/wr_grwave paths > paths.csv
./build/wr_grwave scatter > scatter.csv
./build/wr_render scenes/gargantua_phase11.scene color.ppm --size 480 270 --threads 4 --rk45 --spp 2 --filmic --glare 0.025 --exposure 1.4 --hdr color.pfm
```
Omit HDF5=1 for the dependency-free build (clean first). The cinematic image uses the existing incoherent transfer; the new wave experiments are separate. Do not apply a single coherent phase to independent thermal emitters.

## Numerical models and conventions

- Vacuum Kerr geodesics: fixed source-plane crossing, adaptive RK4, crossing refinement, Simpson time quadrature and null Hamiltonian residual. The ray is past-directed with p_t=+1. The source-plane routine uses RK4 regardless of the renderer's RK45 option. The black hole must be prepared before use.
- Important correction: outgoing Kerr-Schild l_mu=(-1,l_i), matching the existing spatial Hamiltonian and launch. The earlier coordinate-time term had the wrong sign, and the standalone metric helper had opposite time-space components. Both now agree with the spatial Hamiltonian. This changes retarded-time images, snapshot velocity normalization and polarization transport. Snapshot velocities/times must refer to the outgoing chart, not an arbitrary GRMHD chart.
- Source shooting: Newton iteration with finite-difference screen Jacobian, relative solid-angle magnification and signed parity. The user supplies initial guesses; this is not an exhaustive image finder. It requires a static observer and rejects singular Jacobians. It is not a full optical Jacobi map.
- Coherent paths: complex amplitude sqrt(abs(mu))*exp(-tau/2) times exp(i*2*pi*f*delta_t-i*pi*n/2). Maslov indices are supplied by the caller, not automatically inferred from parity. Use consistent frequency and delay units (Hz/seconds, or inverse M/M in demo). Delay differences use matched endpoints. Convert geometric units to seconds using GM/c^3 per mass unit; local observer frequency requires an appropriate coordinate-time conversion. At optical frequencies around astrophysical masses, even tiny numerical delay errors may destroy phase accuracy.
- Thin point-mass lens: scalar wave amplification evaluated using a Lanczos complex log gamma and extended-precision confluent hypergeometric series, with earliest-image phase removed. Supported domain 0<=w<=10, 0<=y<=2. w=8*pi*GM*f/c^3 (no cosmological redshift in demo). Geometric stationary-phase comparison is valid away from caustics and at high w, not at every plotted frequency.
- Schwarzschild massless spin-0 wave equation: integrate u''+[omega^2-V]u=0 in tortoise radius, V=(1-2/r)[ell(ell+1)/r^2+2/r^3], units M=1. Ingoing horizon data and plane-wave matching at a finite outer radius; output includes flux conservation error and outer potential / omega^2 as a boundary-quality diagnostic. Results require step and boundary convergence; flux conservation alone is not proof of correct boundary conditions. No spin-1 Maxwell field, Kerr mode scattering, or time-domain PDE implemented.

## Validation

HDF5 build and targeted test_phase13, test_grscience, test_phase9, test_phase10, test_phase11, test_phase122, test_blackhole passed. 7803 black-hole checks, zero failures. Phase 13 also checks coherent cancellation, Maslov shift, absorption, on-axis diffraction, exact Schwarzschild radial delays, source-plane convergence, two images of one source, scalar scattering step convergence and low-frequency s-wave transmission. Independent mpmath 50-digit evaluation of 277 thin-lens samples gave maximum absolute complex amplitude difference 1.02e-9. Full historical regression suite not rerun. No external strong-field wave simulation benchmark.

## References

- Nakamura and Deguchi, Wave Optics in Gravitational Lensing, Prog. Theor. Phys. Suppl. 133 (1999), DOI 10.1143/PTPS.133.137.
- Wave effects in the microlensing of pulsars and FRBs by point masses, MNRAS 497 (2020), https://academic.oup.com/mnras/article/497/4/4956/5881315.
