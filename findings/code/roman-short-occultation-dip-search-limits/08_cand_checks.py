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
    nb=np.argsort(sep)[1:4]
    neigh=[(int(ref.sid.values[i]), round(float(sep[i]),2), round(float(31.4-2.5*np.log10(ref.psf_flux.values[i])),2) if ref.psf_flux.values[i]>0 else None) for i in nb]
    # other date: triggered real rows for same position in other-date search csv
    other=None
    if src in ("lmc","m13"):
        od=1-date
        try:
            d=pd.read_csv(f"{ROOT}/work/muse_occulters/search/{src}_{det}_d{od}.csv")
            dra2=(d.ra.values-r.ra)*np.cos(np.deg2rad(r.dec))*3600; ddec2=(d.dec.values-r.dec)*3600
            s2=np.hypot(dra2,ddec2)
            sel=d[(s2<2.0)&(d["mode"]=="real")]
            other=(len(sel), float(sel.S_box.max()) if len(sel) else None, int(sel.pass_all.sum()) if len(sel) else 0)
        except Exception as e:
            other=str(e)
    print(r.src, r.det, "d"+str(date), "ref_sid", int(r.ref_sid), "W", int(r.W), "depth", round(r.depth_frac,3),
          "nearest neighbours (sid,sep\",mag):", neigh, "other-date triggered/pass:", other)
# fetch_failed breakdown
ff=pv[pv.pix_status.astype(str).str.startswith("fetch_failed")]
print("fetch_failed by src:", ff.src.value_counts().to_dict(), "total", len(ff))
print("failed W/mag med:", ff.W.value_counts().to_dict() if len(ff) else {})
