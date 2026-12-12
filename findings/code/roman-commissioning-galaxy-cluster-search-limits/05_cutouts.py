import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, warnings
warnings.simplefilter("ignore")
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
# usage: 05_cutouts.py <candidates_csv> <prog> <filt>
# Plots candidate member positions (catalogue evidence figure) and, if L3 image
# available in work/muse_clusters/l3/, an image cutout. Pure catalogue figure is
# honest labelling: it shows members, not pixels. Pixel cutouts added in 06 if L3 fetched.
cand=pd.read_csv(sys.argv[1]); prog=sys.argv[2]
samp=pd.read_parquet(f"work/muse_clusters/cat/sample2_{prog}.parquet")
cand=cand[cand["mode"]=="real"] if "mode" in cand.columns else cand
os.makedirs("work/muse_clusters/figs",exist_ok=True)
for i,r in cand.iterrows():
    ra0,dec0=float(r.ra),float(r.dec)
    sub=samp[(np.abs((samp.ra-ra0)*np.cos(np.radians(dec0)))<0.06)&(np.abs(samp.dec-dec0)<0.06)]
    fig,axes=plt.subplots(1,2,figsize=(10,4))
    for ax,col,title in [(axes[0],None,"all sample sources"),(axes[1],r.cen,"slice members")]:
        if col is None: ss=sub
        else: ss=sub[np.abs(sub.C1-col)<=0.20]
        ax.scatter((ss.ra-ra0)*3600*np.cos(np.radians(dec0)),(ss.dec-dec0)*3600,s=6,c=ss.C1,cmap="viridis")
        ax.add_patch(plt.Circle((0,0),90,fill=False,color="red"))
        ax.set_xlabel("dRA arcsec"); ax.set_ylabel("dDec arcsec"); ax.set_title(f"{title} n={len(ss)}")
        ax.set_aspect("equal")
    fig.suptitle(f"{prog} candidate RA {ra0:.5f} Dec {dec0:.5f} slice {r.cen} N={r.N} S={r.S:.1f} (catalogue positions, not pixels)")
    fig.tight_layout(); fig.savefig(f"work/muse_clusters/figs/cand_{i}_{prog}.png",dpi=110); plt.close(fig)
    print("fig cand",i,flush=True)
