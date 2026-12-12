import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, warnings, json, shutil
warnings.simplefilter("ignore")
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
# usage: 02_search_v3.py <prog> [nctrl=3]  (Amendment A2: slice-fraction statistic)
prog=sys.argv[1]; NCTRL=int(sys.argv[2]) if len(sys.argv)>2 else 3
for suf in ("csv","json"):
    src=f"work/muse_clusters/results/candidates_{prog}.{suf}" if suf=="csv" else f"work/muse_clusters/results/summary_{prog}.json"
    if os.path.exists(src): shutil.copy(src,src.replace(".csv","_v1.csv").replace(".json","_v1.json"))
R=90.0; STEP=30.0; CENTRES=np.arange(0.50,3.001,0.25); HALF=0.20
S_MIN,EX_MIN,N_MIN=7.0,10.0,15
samp=pd.read_parquet(f"work/muse_clusters/cat/sample2_{prog}.parquet")
ra=samp.ra.values; dec=samp.dec.values; C1=samp.C1.values; M=samp.m158.values
print(prog,"sample2",len(samp),flush=True)
dec0=np.radians(np.median(dec)); cosd=np.cos(dec0)
xy=np.column_stack([ra*cosd,dec])*3600.0
def grid_centres(xy):
    mins=xy.min(axis=0); maxs=xy.max(axis=0)
    gx=np.arange(mins[0],maxs[0]+1,STEP); gy=np.arange(mins[1],maxs[1]+1,STEP)
    GX,GY=np.meshgrid(gx,gy); return np.column_stack([GX.ravel(),GY.ravel()])
def dedup(cand):
    cand=sorted(cand,key=lambda d:-d["S"]); kept=[]
    for c in cand:
        if not any((c["x"]-k["x"])**2+(c["y"]-k["y"])**2<=120**2 and abs(c["cen"]-k["cen"])<0.45 for k in kept): kept.append(c)
    return kept
def run(xy_pts,cols,mags,centres,label):
    tree=cKDTree(xy_pts)
    neigh=tree.query_ball_point(centres,r=R)
    neigh15=tree.query_ball_point(centres,r=1.5*R)
    keep=np.array([len(n)>=20 for n in neigh15])
    centres_k=centres[keep]; neigh=[neigh[i] for i in np.where(keep)[0]]
    ann=tree.query_ball_point(centres_k,r=360.0)
    cand=[]
    for ci,(ctr,idxs,aidxs) in enumerate(zip(centres_k,neigh,ann)):
        if len(idxs)<N_MIN or len(aidxs)<50: continue
        # annulus members: distance >180 (from tree query we have only <=360 set; filter by dist)
        d2=((xy_pts[aidxs]-ctr)**2).sum(axis=1)
        aidxs=np.array(aidxs)[(d2>180**2)]
        if len(aidxs)<50: continue
        cc=cols[idxs]; ca=cols[aidxs]
        Nt_ap=len(idxs); Nt_ann=len(aidxs)
        mu_t=Nt_ann/12.0; S_tot=(Nt_ap-mu_t)/np.sqrt(mu_t*13/12.0) if mu_t>0 else 0.0
        for cen in CENTRES:
            N=int((np.abs(cc-cen)<=HALF).sum())
            if N<N_MIN: continue
            Na=int((np.abs(ca-cen)<=HALF).sum())
            f=Na/max(Nt_ann,1)
            mu=Nt_ap*f
            if mu<=0 or f>=1: continue
            var=Nt_ap*f*(1-f)*(1+Nt_ap/max(Nt_ann,1))
            S=(N-mu)/np.sqrt(var); ex=N-mu
            if S>=S_MIN and ex>=EX_MIN:
                mm=mags[idxs][np.abs(cc-cen)<=HALF]
                cand.append(dict(x=float(ctr[0]),y=float(ctr[1]),cen=float(cen),N=N,mu=float(mu),excess=float(ex),S=float(S),
                                 S_tot=float(S_tot),depth_step_suspect=int(S_tot>=8),
                                 brightest_mag=float(mm.min()),median_mag=float(np.median(mm))))
    kept=dedup(cand)
    for k in kept: k["ra"]=float(k["x"]/3600.0/cosd); k["dec"]=float(k["y"]/3600.0); k["mode"]=label; k["prog"]=prog
    return kept,centres_k
centres=grid_centres(xy)
results={}
real,centres_k=run(xy,C1,M,centres,"real"); results["real"]=real
print(f"REAL kept_centres={len(centres_k)} candidates={len(real)}",flush=True)
for r in real: print(" REALCAND",r,flush=True)
for mode in ["colourshuffle","posscramble"]:
    for k in range(NCTRL):
        rng=np.random.default_rng(20261212+k+(0 if mode=="colourshuffle" else 1000))
        if mode=="colourshuffle":
            kk,_=run(xy,rng.permutation(C1),M,centres,f"{mode}{k}")
        else:
            # random uniform positions within kept footprint cells
            pick=centres_k[rng.integers(0,len(centres_k),size=len(xy))]
            pp=pick+rng.uniform(-15,15,size=(len(xy),2))
            kk,_=run(pp,C1,M,centres,f"{mode}{k}")
        results[f"{mode}{k}"]=kk; print(f"{mode}{k} candidates={len(kk)}",flush=True)
kk,_=run(xy,C1-1.25,M,centres,"displaced"); results["displaced"]=kk
print(f"displaced candidates={len(kk)}",flush=True)
rows=[]
for mode,lst in results.items():
    for r in lst: r=dict(r); r["mode"]=mode; rows.append(r)
os.makedirs("work/muse_clusters/results",exist_ok=True)
pd.DataFrame(rows).to_csv(f"work/muse_clusters/results/candidates3_{prog}.csv",index=False)
summ=dict(prog=prog,n_sample2=int(len(samp)),kept_centres=int(len(centres_k)),
          counts={m:len(v) for m,v in results.items()}, version="v3_fraction_A2",
          thresh=dict(S=S_MIN,excess=EX_MIN,N=N_MIN,R=R,annulus="180-360"))
json.dump(summ,open(f"work/muse_clusters/results/summary3_{prog}.json","w"),indent=1)
print(json.dumps(summ,indent=1),flush=True)
