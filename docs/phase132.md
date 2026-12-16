# Phase 13.2 — electromagnetic scattering and finite coherence

New APIs in wr_grwave.h and CLI experiments `wr_grwave em`, `band`, `fold`.
The spin-1 Schwarzschild master potential is (1-2/r) l(l+1)/r^2 in M=1 units. Both parity sectors share this potential in vacuum. Horizon ingoing and finite-radius plane wave matching are inherited from the scalar solver. Flux closure is not by itself an accuracy proof; the tests additionally refine the outer boundary and step. At omega M=.3, ell=1, T=.825858683685, refinement difference 3.1e-6 (r=1000 to 2000, h=.05 to .025).

The band model analytically averages intensity over a rectangular frequency band with constant path amplitudes and delays. Cross terms are multiplied by sinc(pi bandwidth delay_difference). This assumes a single coherent source at each frequency and mutually incoherent frequencies. The fold model computes Ai(x) on [-5,5] via its ODE Taylor recurrence, and is a canonical diffraction kernel, not a physical Kerr caustic mapping.

Build: make -j8 HDF5=1 build/wr_grwave build/test_phase132 build/test_phase13 build/test_blackhole. All three targeted tests passed. CSV files are in validation/phase132. No changes to the production renderer or thermal emission. Rotating Kerr Teukolsky angular and radial boundary-value solver, automatic Maslov counting, vector transport and photon ring diffraction remain outstanding. Full historical tests not run.
