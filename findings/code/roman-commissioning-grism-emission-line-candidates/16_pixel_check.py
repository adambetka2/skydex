import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, glob, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
# usage: 16_pixel_check.py <passers.csv cid,lam_max> -> per-cid 2D median cutout figure + stats csv
P=pd.read_csv(sys.argv[1]); rows=[]
for r in P.itertuples():
    files=sorted(glob.glob("work/muse_grism/spec/ext/GRISM/%s__*.npz"%r.cid))
    cuts=[]; lams=[]; starts=[]
    for f in files:
        z=np.load(f,allow_pickle=False)
        if "cut" in z.files: cuts.append(z["cut"].astype(np.float64)); lams.append(z["lam"]); starts.append(str(z["start"]))
    if not cuts: print(r.cid,"no cutouts"); continue
    # align by wavelength: rows are detector rows with lam per file (lam grids differ by t_ref); interpolate each cut row onto common lam grid by row index offset of lam_max
    # simpler: median in detector-row space after shifting each cut so lam_max row aligns
    shifted=[]
    for c,lam in zip(cuts,lams):
        j0=int(np.argmin(np.abs(lam-r.lam_max))); out=np.full((201,c.shape[1]),np.nan); lo=max(0,j0-100); hi=min(c.shape[0],j0+101); out[lo-(j0-100):lo-(j0-100)+(hi-lo)]=c[lo:hi]; shifted.append(out)
    med=np.nanmedian(np.array(shifted),axis=0)
    fig,ax=plt.subplots(1,2,figsize=(10,4))
    v=np.nanpercentile(med,99.5); ax[0].imshow(med,origin="lower",vmin=-0.1*v,vmax=v,cmap="gray_r",aspect="auto"); ax[0].set_title("%s median 2D cut (row100=peak lam)"%r.cid); ax[0].set_xlabel("cross-dispersion px (0=trace)"); ax[0].set_ylabel("row rel. peak")
    prof=np.nanmedian(med[95:106,:],axis=0); ax[1].plot(prof); ax[1].set_title("cross profile at peak rows"); ax[1].set_xlabel("offset px from trace")
    fig.tight_layout(); fig.savefig("work/muse_grism/fig_cut_%s.png"%r.cid,dpi=100); plt.close(fig)
    rows.append(dict(cid=r.cid,n_cuts=len(cuts),dates=";".join(sorted(set(s[:10] for s in starts))),peak_cross_txt="center=%.1f"% (int(np.argmax(prof))-20)))
    print(rows[-1])
pd.DataFrame(rows).to_csv("work/muse_grism/pixel_check.csv",index=False)
