#!/usr/bin/env python3
"""Matched GPU/CPU HDR render comparison (no third-party Python modules)."""
import argparse, array, math, pathlib, subprocess, sys, tempfile, time

def pfm(path):
    with open(path,'rb') as f:
        assert f.readline().strip()==b'PF'
        w,h=map(int,f.readline().split()); scale=float(f.readline())
        a=array.array('f'); a.frombytes(f.read())
        if (scale<0)!=(sys.byteorder=='little'): a.byteswap()
        assert len(a)==w*h*3
        return a

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--width',type=int,default=160);p.add_argument('--height',type=int,default=90)
    p.add_argument('--spp',type=int,default=2);p.add_argument('--threads',type=int,default=8)
    p.add_argument('--device',type=int,default=0);p.add_argument('--fp32',action='store_true')
    p.add_argument('--renderer',default='./build/wr_render');p.add_argument('--scene',default='scenes/gargantua_atmosphere.scene')
    a=p.parse_args()
    with tempfile.TemporaryDirectory() as d:
        def render(backend):
            base=pathlib.Path(d)/backend
            cmd=[a.renderer,a.scene,str(base)+'.ppm','--backend',backend,'--size',str(a.width),str(a.height),'--spp',str(a.spp),'--threads',str(a.threads),'--rk45','--filmic','--hdr',str(base)+'.pfm']
            if backend=='opencl': cmd+=['--device',str(a.device)]+(['--gpu-fp32'] if a.fp32 else [])
            start=time.perf_counter();subprocess.run(cmd,check=True);elapsed=time.perf_counter()-start
            return elapsed,pfm(str(base)+'.pfm')
        try: gpu,g=render('opencl');cpu,c=render('cpu')
        except subprocess.CalledProcessError as e: print('Benchmark failed; no GPU speedup measured.',file=sys.stderr);return e.returncode
        if len(c)!=len(g) or not all(math.isfinite(x) for x in c) or not all(math.isfinite(x) for x in g): raise ValueError('invalid HDR data')
        peak=max(map(abs,c));den=sum(x*x for x in c);diff=[x-y for x,y in zip(c,g)]
        print(f'CPU {cpu:.3f}s | OpenCL {gpu:.3f}s | speedup {cpu/gpu:.3f}x (wall time)')
        print(f'Peak-normalized max error: {max(map(abs,diff))/max(peak,1e-30):.9g} | relative L2: {math.sqrt(sum(x*x for x in diff)/max(den,1e-30)):.9g}')
    return 0
if __name__=='__main__': sys.exit(main())
