#!/bin/sh
set -eu
prefix=${PREFIX:-/usr/local}
dest=${DESTDIR:-}
root="$dest$prefix/share/wave-tracer"
mkdir -p "$root/build" "$dest$prefix/bin" "$dest$prefix/share/licenses/wave-tracer"
install -m755 build/wr_render build/wr_grwave "$root/build/"
for d in scenes kernels renders; do cp -R "$d" "$root/"; done
mkdir -p "$root/tools" "$root/docs"
install -m644 tools/gargantua_viewer.py "$root/tools/"
install -m644 docs/*.md README.md VERSION "$root/docs/"
install -m644 LICENSE "$dest$prefix/share/licenses/wave-tracer/LICENSE"
for name in wave-tracer wave-tracer-grwave wave-tracer-studio; do
cat > "$dest$prefix/bin/$name" <<'WRAPPER'
#!/bin/sh
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")/../share/wave-tracer" && pwd)
case "${0##*/}" in
 wave-tracer) exec "$base/build/wr_render" "$@" --gpu-kernel "$base/kernels/kerr_thermal.cl" ;;
 wave-tracer-grwave) exec "$base/build/wr_grwave" "$@" ;;
 wave-tracer-studio) exec python3 "$base/tools/gargantua_viewer.py" "$@" ;;
esac
WRAPPER
chmod 755 "$dest$prefix/bin/$name"
done
