#!/usr/bin/env python3
"""Synthetic normalized grid for testing the importer; NOT GRMHD data."""
import math,sys
n=16;e=28
with open(sys.argv[1] if len(sys.argv)>1 else 'demo.wrp','w') as f:
    print('WRPLASMA1',n,e,file=f)
    for k in range(n):
        for j in range(n):
            for i in range(n):
                x,y,z=[e*(2*a/(n-1)-1) for a in (i,j,k)]
                r=math.hypot(x,z); a=math.atan2(z,x)
                d=1+.25*math.sin(5*a+math.log1p(r)*4)
                print(d,1+.08*math.cos(3*a),-math.sin(a),.1,math.cos(a),file=f)
