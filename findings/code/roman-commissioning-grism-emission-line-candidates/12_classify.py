import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, numpy as np, pandas as pd
# usage: 12_classify.py <candidates.csv with cid,lam_max> <stack_dir>
# For each candidate peak wavelength + any secondary peaks >4sigma in its stack, list rest-line identifications.
REST=[(372.72,"[OII]3727"),(486.13,"Hb"),(500.69,"[OIII]5007"),(495.89,"[OIII]4959"),(654.81,"[NII]6548"),(656.28,"Ha"),(658.34,"[NII]6583"),(671.64,"[SII]6717"),(673.08,"[SII]6731"),(906.87,"[SIII]9069"),(953.14,"[SIII]9531"),(1083.0,"HeI10830"),(1093.8,"Pagamma"),(1256.7,"[FeII]12567"),(1282.2,"Pabeta"),(1644.0,"[FeII]16440")]
C=pd.read_csv(sys.argv[1]); stackdir=sys.argv[2]; rows=[]
for r in C.itertuples():
    f="%s/GRISM_%s.npz"%(stackdir,r.cid)
    try: z=np.load(f,allow_pickle=False)
    except Exception: continue
    lam=z["lam"]; sn=z["flux"]/z["sigma"]; k=(lam>=1020)&(lam<=1900)
    # local peaks >4
    peaks=[]
    idx=np.where(k&np.isfinite(sn))[0]
    for j in idx:
        if sn[j]>4 and sn[j]==np.nanmax(sn[max(0,j-3):j+4]): peaks.append((float(lam[j]),float(sn[j]),float(z["flux"][j]*1e17)))
    peaks=sorted(peaks,key=lambda t:-t[1])[:6]
    for lamj,snj,fl in peaks:
        ids=[]
        for l0,nm in REST:
            zz=lamj/l0-1
            if -0.01<=zz<=2.0: ids.append("%s(z=%.3f)"%(nm,zz))
        rows.append(dict(cid=r.cid,lam=lamj,sn=snj,flux_1e17=fl,possible_id="; ".join(ids)))
R=pd.DataFrame(rows); R.to_csv("work/muse_grism/candidate_lines.csv",index=False)
print(R.to_string(index=False) if len(R) else "no peaks >4 sigma")
