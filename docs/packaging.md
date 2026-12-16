# Linux packaging

Run `make clean && bash packaging/package.sh` from the source root using a portable GCC build. The release script packages CPU/OpenCL binaries without HDF5; do not reuse HDF5 or native-optimized build objects. Optional HDF5 is supported in source builds. OpenCL vendor drivers are deliberately not bundled.

- Source tarball: extract and build normally.
- Linux binary tarball: extract, then run `./wave-tracer/bin/wave-tracer-studio --device 0`. Keep `bin` and `share` together. The binaries require a compatible glibc and libgomp.
- Debian package: `sudo apt install ./wave-tracer_0.2.0_amd64.deb`. The dependency floors reflect the build system; this is not a universal Ubuntu package.
- Arch kit: extract `wave-tracer-0.2.0-arch-build-kit.tar.gz` into a fresh directory, then run `makepkg -si` as a normal user with base-devel installed. This builds locally and checks the source checksum. It is not published to AUR.

Installed commands are `wave-tracer`, `wave-tracer-grwave`, and `wave-tracer-studio`. For CLI scenes containing relative geometry, change into the asset directory (`/usr/share/wave-tracer` for system packages), and specify an output path in a writable directory. `wave-tracer` supplies the bundled GPU kernel path. The Python viewer is optional and requires Tk and Pillow. Use `clinfo -l` to check your vendor runtime.

Verify release assets with `sha256sum -c SHA256SUMS.txt`. CI builds and tests the source; release workflow builds assets on a version tag. Actual GPU execution requires a machine with a supported OpenCL device.
