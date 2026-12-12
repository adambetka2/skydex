import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import numpy as np, pandas as pd
P=pd.read_csv("work/muse_grism/candidates_pass.csv")
REST=[("Ha",656.28),("[NII]6583",658.34),("[OIII]5007",500.69),("[OIII]4959",495.89),("Hb",486.13),("[OII]3727",372.72),("[SIII]9531",953.14),("[SIII]9069",906.87),("HeI10830",1083.0),("Pagamma",1093.8),("Pabeta",1282.2),("[FeII]12567",1256.7)]
for r in P.sort_values("max_sn",ascending=False).itertuples():
    try: z=np.load("work/muse_grism/spec/stack/GRISM_%s.npz"%r.cid,allow_pickle=False)
    except Exception: continue
    lam=z["lam"]
    with np.errstate(all="ignore"): sn=np.where(z["sigma"]>0,z["flux"]/z["sigma"],np.nan)
    print("\n%s m158=%.2f peak %.0f nm sn %.1f flux %.3g e-17 cmag %.1f fnu %.2f"%(r.cid,r.m_f158,r.lam_max,r.max_sn,r.line_flux_1e17,r.cmag_at,r.fnu_ratio_med))
    for hyp,l0 in [("Ha",656.28),("[OIII]5007",500.69),("Pabeta",1282.2),("[SIII]9531",953.14)]:
        zz=r.lam_max/l0-1
        if zz<-0.02 or zz>2.5: continue
        vals=[]
        for nm,l1 in REST:
            lo=l1*(1+zz); kk=(np.abs(lam-lo)<=3)&np.isfinite(sn)
            if kk.sum(): vals.append("%s@%.0f:%.1f"%(nm,lo,np.nanmax(sn[kk])))
        print("  hyp %s z=%.3f | %s"%(hyp,zz," ".join(vals)))
