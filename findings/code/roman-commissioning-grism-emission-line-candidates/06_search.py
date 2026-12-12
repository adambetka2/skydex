import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, numpy as np, pandas as pd, glob
# usage: 06_search.py <stack_dir> <objects.csv> <out.csv>
# Frozen statistic (see RULES.md): max S/N of the continuum-subtracted line-sum spectrum over 1020-1900 nm,
# with per-offset blank maxima, anti-line minimum, half-split values at the peak, and cmag at the peak.
stackdir,objs,out=sys.argv[1],sys.argv[2],sys.argv[3]
O=pd.read_csv(objs).set_index("cid"); rows=[]
for f in sorted(glob.glob(stackdir+"/GRISM_*.npz")):
    cid=f.split("GRISM_")[1][:-4]; z=np.load(f,allow_pickle=False)
    if "flux" not in z.files or cid not in O.index: continue
    lam=z["lam"]
    with np.errstate(all="ignore"):
        sn=np.where(z["sigma"]>0, z["flux"]/z["sigma"], np.nan)
    k=(lam>=1020)&(lam<=1900)&np.isfinite(sn)
    if k.sum()<10: continue
    j=np.where(k)[0][np.nanargmax(sn[k])]; lamj=float(lam[j])
    def at(arr):
        with np.errstate(all="ignore"):
            q=np.where(z["sigma"]>0, arr/z["sigma"], np.nan)
        kk=(np.abs(lam-lamj)<=2)&np.isfinite(q); return float(np.nanmax(q[kk])) if kk.sum() else np.nan
    def at_half(arr,sg):
        with np.errstate(all="ignore"):
            q=np.where(sg>0, arr/sg, np.nan)
        kk=(np.abs(lam-lamj)<=2)&np.isfinite(q); return float(np.nanmax(q[kk])) if kk.sum() else np.nan
    with np.errstate(all="ignore"):
        bsn=np.where(z["sigma"]>0, z["blank"]/z["sigma"], np.nan)
    rows.append(dict(cid=cid,ra=float(O.loc[cid,"ra"]),dec=float(O.loc[cid,"dec"]),m_f158=float(O.loc[cid,"m_f158"]) if "m_f158" in O else np.nan,
        n_frames=int(z["n_frames"]),max_sn=float(sn[j]),lam_max=lamj,line_flux_1e17=float(z["flux"][j]*1e17),
        sigma_1e17_at=float(z["sigma"][j]*1e17),min_sn=float(np.nanmin(sn[k])),
        h1_sn=at_half(z["h1"],z["h1_sigma"]) if "h1" in z.files else np.nan, h2_sn=at_half(z["h2"],z["h2_sigma"]) if "h2" in z.files else np.nan,
        blank_max_med=float(np.nanmedian(np.nanmax(bsn[:,k],axis=1))),blank_max_max=float(np.nanmax(bsn[:,k])),
        cmag_at=float(z["cmag"][j]) if "cmag" in z.files else np.nan,
        inj_sn_max=float(np.nanmax(z["inj"]/z["sigma"])) if "inj" in z.files else np.nan))
R=pd.DataFrame(rows); R.to_csv(out,index=False)
print(R.sort_values("max_sn",ascending=False).head(40).to_string(index=False))
print("n objects stacked:",len(R))
