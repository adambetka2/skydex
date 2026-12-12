import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import numpy as np, pandas as pd, glob
# Evaluate PFAC controls: DESI galaxies at predicted NIR line wavelengths; vstars/gal/tdwarf global max vs blanks.
LINES=[(906.9,"[SIII]9069"),(953.1,"[SIII]9531"),(1083.0,"HeI10830"),(1093.8,"Pagamma"),(1256.7,"[FeII]12567"),(1282.2,"Pabeta"),(1644.0,"[FeII]16440")]
desi=pd.read_csv("work/muse_grism/spec/objects_desi.csv").set_index("cid")
rows=[]
for f in sorted(glob.glob("work/muse_grism/spec/stack/GRISM_*.npz")):
    cid=f.split("GRISM_")[1][:-4]; z=np.load(f,allow_pickle=False)
    if "flux" not in z.files: continue
    lam=z["lam"]; sn=z["flux"]/z["sigma"]; k=(lam>=1020)&(lam<=1900)&np.isfinite(sn)
    if k.sum()<10: continue
    r=dict(cid=cid,max_sn=float(np.nanmax(sn[k])),lam_max=float(lam[k][np.nanargmax(sn[k])]),min_sn=float(np.nanmin(sn[k])),n_frames=int(z["n_frames"]),sigma_med_1e17=float(np.nanmedian(z["sigma"][k])*1e17))
    if cid in desi.index:
        zz=float(desi.loc[cid,"z_desi"]); r["z_desi"]=zz
        for lam0,nm in LINES:
            lo=lam0*(1+zz); kk=(np.abs(lam-lo)<=3)&np.isfinite(sn)
            if kk.sum():
                r[nm+"_sn"]=float(np.nanmax(sn[kk])); r[nm+"_flux1e17"]=float(z["flux"][kk][np.nanargmax(sn[kk])]*1e17)
            else:
                r[nm+"_sn"]=np.nan; r[nm+"_flux1e17"]=np.nan
        sn_man=[]
        for lo,nm in [(l0*(1+zz),n) for l0,n in LINES]:
            kk=(np.abs(lam-lo)<=3)&np.isfinite(sn); sn_man.append(float(np.nanmax(sn[kk])) if kk.sum() else np.nan)
        r["n_lines_gt3"]=int(np.nansum(np.array(sn_man)>3)); r["best_line_sn"]=float(np.nanmax(sn_man))
    # blank max distribution
    bsn=z["blank"]/z["sigma"]
    with np.errstate(all="ignore"):
        bm=np.nanmax(bsn[:,k],axis=1) if k.sum() else np.array([np.nan]); r["blank_max_med"]=float(np.nanmedian(bm)); r["blank_max_max"]=float(np.nanmax(bsn[:,k])) if np.isfinite(bsn[:,k]).any() else np.nan
    rows.append(r)
R=pd.DataFrame(rows); R.to_csv("work/muse_grism/control_eval.csv",index=False)
print(R.sort_values("max_sn",ascending=False).head(30).to_string(index=False))
print("\nDESI controls by best predicted-line S/N:")
if "best_line_sn" in R: print(R.dropna(subset=["best_line_sn"]).sort_values("best_line_sn",ascending=False).head(20).to_string(index=False))
