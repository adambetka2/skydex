import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[_v]="1"
import numpy as np, pandas as pd
ROOT="the project root"
pv=pd.read_csv(f"{ROOT}/work/muse_occulters/results/pixel_vet.csv")
pp=pv[pv.pix_pass==1]
SRC={"lmc":"work/lmc/lc","m13":"work/m13/lc","p1092":"work/exoplanet/lc1092"}
for _,r in pp.iterrows():
    src,det,date=r.src,r.det,int(r.date)
    ref=pd.read_parquet(f"{ROOT}/{SRC[src]}/{det}_d{date}_ref.parquet")
    dra=(ref.ra.values-r.ra)*np.cos(np.deg2rad(r.dec))*3600; ddec=(ref.dec.values-r.dec)*3600
    sep=np.hypot(dra,ddec)
    nb=np.where((sep<3.0)&(sep>0.05))[0]
    d=pd.read_csv(f"{ROOT}/work/muse_occulters/search/{src}_{det}_d{date}.csv")
    d=d[d["mode"]=="real"]
    hits=[]
    for i in nb:
        sid_ref=int(ref.sid.values[i])
        sel=d[(d.ref_sid==sid_ref)]
        for _,n in sel.iterrows():
            if abs(int(n.istart)-int(r.istart))<=1:
                hits.append((sid_ref, round(float(sep[i]),2), int(n.istart), round(float(n.S_box),1), round(float(n.depth_frac),3), int(n.pass_all)))
    print(r.src, r.det, "ref", int(r.ref_sid), "istart", int(r.istart), "neighbours<3arcsec:", len(nb), "same-epoch triggered neighbours:", hits)
