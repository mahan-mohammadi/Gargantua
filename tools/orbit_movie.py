#!/usr/bin/env python3
"""Render deterministic orbit frames; encode separately with ffmpeg."""
import argparse
import pathlib
import subprocess
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--renderer',default='./build/wr_render')
p.add_argument('--scene',default='scenes/gargantua_phase11.scene')
p.add_argument('--output',default='frames')
p.add_argument('--frames',type=int,default=120)
p.add_argument('--width',type=int,default=640)
p.add_argument('--height',type=int,default=360)
p.add_argument('--spp',type=int,default=2)
p.add_argument('--radius',type=float,default=35)
p.add_argument('--elevation',type=float,default=15)
p.add_argument('--duration',type=float,default=120)
p.add_argument('--shutter',type=float,default=0)
p.add_argument('--temporal',type=int,default=1)
a=p.parse_args()
if min(a.frames,a.width,a.height,a.spp,a.temporal)<1 or a.frames>100000:p.error('invalid dimensions or sample count')
folder=pathlib.Path(a.output);folder.mkdir(parents=True,exist_ok=True)
for i in range(a.frames):
    f=i/a.frames
    subprocess.run([a.renderer,a.scene,str(folder/f'frame_{i:05d}.ppm'),'--size',str(a.width),str(a.height),'--spp',str(a.spp),'--orbit',str(a.radius),str(a.elevation),str(360*f),'--time',str(a.duration*f),'--shutter',str(a.shutter),str(a.temporal),'--filmic','--hotspot','1.6','--jet','.018'],check=True)
