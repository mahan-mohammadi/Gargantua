#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
v=$(cat VERSION); arch=$(uname -m); out=$(pwd)/dist
mkdir -p "$out"
# Source archive excludes local build artifacts and release output.
tar --exclude='./build' --exclude='./dist' --exclude='./.git' --exclude='__pycache__' --exclude='*.pyc' --transform="s,^\.,wave-tracer-$v," -czf "$out/wave-tracer-$v.tar.gz" .
make -j"${JOBS:-2}" build/wr_render build/wr_grwave
stage=$(mktemp -d); trap 'rm -rf "$stage"' EXIT
make install PREFIX=/wave-tracer DESTDIR="$stage"
tar -C "$stage" -czf "$out/wave-tracer-$v-linux-$arch.tar.gz" wave-tracer
if command -v dpkg-deb >/dev/null && command -v dpkg-architecture >/dev/null; then
  make install PREFIX=/usr DESTDIR="$stage/deb"
  mkdir -p "$stage/deb/DEBIAN" "$stage/deb/usr/share/doc/wave-tracer"
  cp LICENSE "$stage/deb/usr/share/doc/wave-tracer/copyright"
  # Derive dependency versions from the build environment (conservative floor).
  libc=$(dpkg-query -W -f='${Version}' libc6)
  gomp=$(dpkg-query -W -f='${Version}' libgomp1)
  cat > "$stage/deb/DEBIAN/control" <<CONTROL
Package: wave-tracer
Version: $v
Architecture: $(dpkg-architecture -qDEB_HOST_ARCH)
Maintainer: Wave Tracer contributors
Depends: libc6 (>= $libc), libgomp1 (>= $gomp)
Recommends: ocl-icd-libopencl1, python3, python3-tk, python3-pil, python3-pil.imagetk
Section: graphics
Priority: optional
Description: Relativistic ray tracing and Gargantua Studio
 CPU and OpenCL thermal rendering, wave optics and optional desktop viewer.
CONTROL
  dpkg-deb --root-owner-group --build "$stage/deb" "$out/wave-tracer_${v}_$(dpkg-architecture -qDEB_HOST_ARCH).deb"
fi
mkdir -p "$stage/arch"
cp "$out/wave-tracer-$v.tar.gz" "$stage/arch/"
hash=$(sha256sum "$out/wave-tracer-$v.tar.gz" | cut -d' ' -f1)
sed -e "s/@VERSION@/$v/g" -e "s/@SHA256@/$hash/g" packaging/PKGBUILD.in > "$stage/arch/PKGBUILD"
tar -C "$stage/arch" -czf "$out/wave-tracer-$v-arch-build-kit.tar.gz" .
(cd "$out"; sha256sum *.tar.gz *.deb 2>/dev/null > SHA256SUMS.txt || test -s SHA256SUMS.txt)
