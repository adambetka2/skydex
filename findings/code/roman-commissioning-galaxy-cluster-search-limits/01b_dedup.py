import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, warnings
warnings.simplefilter("ignore")
import numpy as np, pandas as pd
# usage: 01b_dedup.py <prog>
# Greedy dedup within 1.5 arcsec, brightest (smallest m158) first (Amendment A1).
prog=sys.argv[1]
s=pd.read_parquet(f"work/muse_clusters/cat/sample_{prog}.parquet")
s=s.sort_values("m158").reset_index(drop=True)
dec0=np.radians(np.median(s.dec.values)); cosd=np.cos(dec0)
x=s.ra.values*cosd*3600; y=s.dec.values*3600
cell=1.5
from collections import defaultdict
grid=defaultdict(list)
keep=np.zeros(len(s),bool)
for i in range(len(s)):
    gx,gy=int(x[i]//cell),int(y[i]//cell)
    dup=False
    for a in (gx-1,gx,gx+1):
        for b in (gy-1,gy,gy+1):
            for j in grid.get((a,b),()):
                if (x[i]-x[j])**2+(y[i]-y[j])**2<=cell*cell: dup=True; break
            if dup: break
        if dup: break
    if not dup:
        keep[i]=True; grid[(gx,gy)].append(i)
out=s[keep].copy(); out["mult"]=1
print(prog,"sample",len(s),"dedup",len(out),flush=True)
out.to_parquet(f"work/muse_clusters/cat/sample2_{prog}.parquet",index=False)
