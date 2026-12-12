import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, warnings
warnings.simplefilter("ignore")
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
# usage: 03_inject.py <prog>
# Catalogue-level injections into position-scrambled sample (RULES.md frozen design).
# Recovery = frozen candidate within 120" of injected centre. NOT pixel completeness.
prog=sys.argv[1]
samp=pd.read_parquet(f"work/muse_clusters/cat/sample2_{prog}.parquet")
ra=samp.ra.values; dec=samp.dec.values; C1=samp.C1.values; M=samp.m158.values
dec0=np.radians(np.median(dec)); cosd=np.cos(dec0)
xy=np.column_stack([ra*cosd,dec])*3600.0
R=90.0; STEP=30.0; CENTRES=np.arange(0.50,3.001,0.25); HALF=0.20
rng=np.random.default_rng(20261212)
# footprint centres (same rule as search): grid every 120" for injection placement is fine (discovery grid is 30"; here we test with the real 30" grid via candidate check on injected catalogue using same counting on a coarser centre set offset by injection centre)
def count_at(pts,cols,ctr):
    tree=cKDTree(pts); idx=tree.query_ball_point(ctr,r=R)
    return idx
# global slice background from real sample (scrambled positions preserve density approx)
xmin,ymin=xy.min(axis=0); xmax,ymax=xy.max(axis=0)
area=(xmax-xmin)*(ymax-ymin)
def recovered(pts,cols,mags,centre):
    # evaluate frozen test at the true centre and nearby 30" grid points (max S)
    tree=cKDTree(pts)
    best=0; bestN=0
    for dx in (-30,0,30):
        for dy in (-30,0,30):
            ctr=np.array([centre[0]+dx,centre[1]+dy])
            idx=tree.query_ball_point(ctr,r=R)
            if len(idx)<15: continue
            aidx=tree.query_ball_point(ctr,r=360.0)
            d2=((pts[aidx]-ctr)**2).sum(axis=1); aidx=np.array(aidx)[d2>180**2]
            if len(aidx)<50: continue
            cc=cols[idx]; ca=cols[aidx]
            Nt_ap=len(idx); Nt_ann=len(aidx)
            for cen in CENTRES:
                Na=int((np.abs(ca-cen)<=HALF).sum()); f=Na/max(Nt_ann,1); mu=Nt_ap*f
                if mu<=0 or f>=1: continue
                N=int((np.abs(cc-cen)<=HALF).sum())
                var=Nt_ap*f*(1-f)*(1+Nt_ap/max(Nt_ann,1))
                S=(N-mu)/np.sqrt(var)
                if N>=15 and N-mu>=10 and S>=7: best=max(best,S); bestN=max(bestN,N)
    return bestN,best

rows=[]
configs=[]
for excess in (10,20,40,80):
    for cen_c in (1.0,1.5,2.0):
        for bcg in (20.5,21.5):
            for sig in (30.0,60.0):
                configs.append((excess,cen_c,bcg,sig))
for (excess,cen_c,bcg,sig) in configs:
    rec=0; trials=20
    for t in range(trials):
        r=np.random.default_rng(770000+excess*1000+int(cen_c*10)*100+int(bcg*10)+t)
        # scrambled base
        perm=r.permutation(len(xy)); base_xy=xy[perm].copy(); base_c=C1.copy(); base_m=M.copy()
        centre=np.array([r.uniform(xmin+300,xmax-300), r.uniform(ymin+300,ymax-300)])
        inj_xy=centre+r.normal(0,sig,size=(excess,2))
        inj_c=r.normal(cen_c,0.12,size=excess)
        inj_m=r.uniform(bcg,25.5,size=excess)
        pts=np.vstack([base_xy,inj_xy]); cols=np.concatenate([base_c,inj_c]); mags=np.concatenate([base_m,inj_m])
        N,S=recovered(pts,cols,mags,centre)
        if S>=7: rec+=1
        rows.append(dict(prog=prog,excess=excess,cen=cen_c,bcg=bcg,sig=sig,trial=t,recovered=int(S>=7),bestS=S,bestN=N))
    print(prog,excess,cen_c,bcg,sig,"rec",rec,"/",trials,flush=True)
out=pd.DataFrame(rows); out.to_csv(f"work/muse_clusters/results/injection3_{prog}.csv",index=False)
print(out.groupby(["excess","cen","bcg","sig"]).recovered.agg(["sum","count","mean"]).to_string(),flush=True)
