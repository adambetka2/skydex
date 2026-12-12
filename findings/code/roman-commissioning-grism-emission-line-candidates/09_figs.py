import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
# Inventory figure: WFSS detector-exposures by program/element + field centres from transients2 dispersed index (read-only)
I=pd.read_csv("work/transients2/spec/dispersed_index.csv")
fig,ax=plt.subplots(1,2,figsize=(12,5))
g=I.groupby(["program","element"]).size().unstack(fill_value=0)
g.plot.bar(ax=ax[0]); ax[0].set_title("Dispersed detector-exposures in public bucket (L2 only)"); ax[0].set_ylabel("detector-exposures")
for (prog,el),d in I.groupby(["program","element"]):
    ax[1].scatter(d.ra_ref,d.dec_ref,s=2,label="%s %s"%(prog,el))
ax[1].set_xlabel("RA deg"); ax[1].set_ylabel("Dec deg"); ax[1].set_title("WFSS pointing centres"); ax[1].legend(markerscale=4,fontsize=6,ncol=2)
fig.tight_layout(); fig.savefig("work/muse_grism/fig_wfss_inventory.png",dpi=110); print("wrote fig_wfss_inventory.png")
