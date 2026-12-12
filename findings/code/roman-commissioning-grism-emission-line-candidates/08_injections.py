import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, glob, numpy as np, pandas as pd
# usage: 08_injections.py <stack_dir> <threshold_sn>
stackdir=sys.argv[1]; thr=float(sys.argv[2]) if len(sys.argv)>2 else 5.0
rows=[]
for f in sorted(glob.glob(stackdir+"/GRISM_*.npz")):
    cid=f.split("GRISM_")[1][:-4]; z=np.load(f,allow_pickle=False)
    if "inj" not in z.files: continue
    lam=z["lam"]; sn=z["inj"]/z["sigma"]
    for i,fl in enumerate(z["inj_flux"]):
        k=(lam>=1020)&(lam<=1900)&np.isfinite(sn[i])
        if k.sum()<10: continue
        j=np.where(k)[0][np.nanargmax(sn[i][k])]
        rows.append(dict(cid=cid,inj_flux_1e17=float(fl*1e17),inj_off=float(z["inj_off"][i]),rec_sn=float(sn[i][j]),rec_lam=float(lam[j]),rec_flux_1e17=float(z["inj"][i][j]*1e17),sigma_1e17=float(z["sigma"][j]*1e17)))
R=pd.DataFrame(rows)
if len(R):
    R["recovered"]=R.rec_sn>=thr
    print(R.groupby("inj_flux_1e17").agg(n=("cid","size"),frac_rec=("recovered","mean"),med_sn=("rec_sn","median"),med_ratio=("rec_flux_1e17",lambda s: np.nan)).to_string())
    R["ratio"]=R.rec_flux_1e17/R.inj_flux_1e17
    print(R.groupby("inj_flux_1e17")["ratio"].median().to_string())
    R.to_csv("work/muse_grism/injection_recovery.csv",index=False)
else: print("no injection stacks (kind=target/cand with pixel injections required)")
