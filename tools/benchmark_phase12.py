#!/usr/bin/env python3
import argparse,csv,hashlib,os,pathlib,statistics,subprocess,tempfile,time
p=argparse.ArgumentParser();p.add_argument('--baseline',required=True);p.add_argument('--candidate',default='build/wr_render');p.add_argument('--scene',default='scenes/gargantua_phase11.scene');p.add_argument('--threads',default='1,2,4');p.add_argument('--repeats',type=int,default=3);p.add_argument('--width',type=int,default=160);p.add_argument('--height',type=int,default=90);p.add_argument('--out',default='benchmarks/phase12.csv');a=p.parse_args();rows=[]
with tempfile.TemporaryDirectory() as d:
 for n in map(int,a.threads.split(',')):
  times=[[],[]]; hashes=[set(),set()]
  for r in range(a.repeats):
   for i,exe in enumerate([a.baseline,a.candidate]):
    ppm=d+'/out.ppm';pfm=d+'/out.pfm';env=dict(os.environ,OMP_NUM_THREADS=str(n),OMP_DYNAMIC='FALSE',OMP_SCHEDULE='dynamic,2');t=time.perf_counter();subprocess.run([exe,a.scene,ppm,'--size',str(a.width),str(a.height),'--spp','1','--filmic','--hdr',pfm],env=env,check=True,stdout=subprocess.DEVNULL);times[i].append(time.perf_counter()-t);hashes[i].add(hashlib.sha256(pathlib.Path(pfm).read_bytes()).hexdigest())
  b,c=map(statistics.median,times);row=dict(threads=n,baseline_s=b,candidate_s=c,speedup=b/c,hdr_identical=hashes[0]==hashes[1] and len(hashes[0])==1);rows.append(row);print(row,flush=True)
pathlib.Path(a.out).parent.mkdir(parents=True,exist_ok=True)
with open(a.out,'w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
