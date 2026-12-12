import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, glob, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
# usage: 07_plot.py <stack_dir> <cids comma> <out.png> [z]
stackdir,cids,out=sys.argv[1],sys.argv[2].split(","),sys.argv[3]
z=float(sys.argv[4]) if len(sys.argv)>4 else None
LINES=[(906.9,"[SIII]9069"),(953.1,"[SIII]9531"),(1083.0,"HeI"),(1256.7,"[FeII]"),(1282.2,"PaB"),(1644.0,"[FeII]1644")]
fig,axes=plt.subplots(len(cids),1,figsize=(10,3*len(cids)),squeeze=False)
for ax,cid in zip(axes[:,0],cids):
    f="%s/GRISM_%s.npz"%(stackdir,cid); zz=np.load(f,allow_pickle=False); lam=zz["lam"]; sn=zz["flux"]/zz["sigma"]
    ax.plot(lam,zz["flux"]*1e17,lw=0.8,color="k",label="flux (1e-17)")
    ax2=ax.twinx(); ax2.plot(lam,sn,lw=0.6,color="r",alpha=0.7,label="S/N"); ax2.axhline(0,color="r",lw=0.4); ax2.axhline(5,color="r",lw=0.4,ls="--")
    if z:
        for l0,nm in LINES:
            ax.axvline(l0*(1+z),color="b",lw=0.6,ls=":"); ax.text(l0*(1+z),ax.get_ylim()[1]*0.9,nm,rotation=90,fontsize=6,color="b")
    ax.set_title("%s n_frames=%d maxSN=%.1f"%(cid,int(zz["n_frames"]),np.nanmax(sn))); ax.set_xlabel("nm"); ax.set_xlim(1000,1950)
fig.tight_layout(); fig.savefig(out,dpi=110); print("wrote",out)
