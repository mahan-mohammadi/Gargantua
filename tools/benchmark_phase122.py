#!/usr/bin/env python3
"""Reproducible spectral / integrator benchmarks; no third-party packages."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import statistics
import subprocess
import tempfile
import time


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def dimensions(text):
    sizes = [tuple(map(int, item.lower().split("x"))) for item in text.split(",")]
    if any(len(s) != 2 or min(s) <= 0 for s in sizes):
        raise argparse.ArgumentTypeError("use WIDTHxHEIGHT[,WIDTHxHEIGHT]")
    return sizes


def numbers(text):
    values = [int(x) for x in text.split(",")]
    if not values or min(values) < 1:
        raise argparse.ArgumentTypeError("use positive comma-separated integers")
    return values


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--candidate", default="build/wr_render")
    p.add_argument("--baseline", help="previous renderer executable (optional)")
    p.add_argument("--scene", default="scenes/gargantua_phase11_radio.scene")
    p.add_argument("--band", default="radio", help="radio, infrared, visible, uv, xray, gamma; rgb disables band mode")
    p.add_argument("--samples", type=numbers, default=[1, 4, 8])
    p.add_argument("--resolutions", type=dimensions, default=[(160, 90)])
    p.add_argument("--threads", type=numbers, default=[4])
    p.add_argument("--spp", type=int, default=1)
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--rk45", action="store_true", help="also test candidate's optional Dormand–Prince integrator")
    p.add_argument("--schedule", default="dynamic,2")
    p.add_argument("--out", default="benchmarks/phase122_local.csv")
    args = p.parse_args()
    if args.repeats < 1 or args.spp < 1 or max(args.samples) > 128:
        p.error("positive repeats and spp; 1..128 spectral samples")
    variants = []
    if args.baseline:
        variants.append(("baseline", args.baseline, []))
    variants.append(("shared", args.candidate, []))
    if args.rk45:
        variants.append(("shared_rk45", args.candidate, ["--rk45"]))
    fields = ["width", "height", "band", "frequency_samples", "spp", "threads", "mode", "median_wall_s", "speedup_vs_first", "hdr_sha256", "deterministic", "hdr_matches_first"]
    destination = Path(args.out)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as work, destination.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        for width, height in args.resolutions:
            for threads in args.threads:
                for n in args.samples if args.band != "rgb" else [0]:
                    timings = [[] for _ in variants]
                    hashes = [set() for _ in variants]
                    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE", OMP_SCHEDULE=args.schedule)
                    ppm, pfm = str(Path(work) / "out.ppm"), str(Path(work) / "out.pfm")
                    for repeat in range(args.repeats):
                        # Alternate versions to reduce clock/thermal-order bias.
                        order = range(len(variants)) if repeat % 2 == 0 else reversed(range(len(variants)))
                        for i in order:
                            mode, exe, flags = variants[i]
                            cmd = [exe, args.scene, ppm, "--size", str(width), str(height), "--spp", str(args.spp), "--hdr", pfm, "--filmic"]
                            if args.band != "rgb":
                                cmd += ["--band", args.band, "--band-samples", str(n)]
                            started = time.perf_counter()
                            subprocess.run(cmd + flags, env=env, check=True, stdout=subprocess.DEVNULL)
                            elapsed = time.perf_counter() - started
                            timings[i].append(elapsed)
                            hashes[i].add(digest(pfm))
                            print(f"{width}x{height}, {threads} threads, {n} frequencies, {mode}, run {repeat+1}: {elapsed:.3f}s", flush=True)
                    ref = statistics.median(timings[0])
                    for i, (mode, _, _) in enumerate(variants):
                        elapsed = statistics.median(timings[i])
                        writer.writerow(dict(width=width, height=height, band=args.band, frequency_samples=n, spp=args.spp, threads=threads, mode=mode, median_wall_s=elapsed, speedup_vs_first=ref/elapsed, hdr_sha256=";".join(sorted(hashes[i])), deterministic=len(hashes[i]) == 1, hdr_matches_first=len(hashes[0]) == 1 and hashes[0] == hashes[i]))
                    output.flush()


if __name__ == "__main__":
    main()
