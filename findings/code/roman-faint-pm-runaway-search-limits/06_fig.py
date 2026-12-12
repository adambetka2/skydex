import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("MKL_NUM_THREADS","1"); os.environ.setdefault("NUMEXPR_NUM_THREADS","1")
# Uniform equal-width bins (coordinator revision): 25 km/s bins, 0-1100 km/s, same bins every panel.
import csv, pathlib
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import numpy as np
ROOT=pathlib.Path("the project root"); W=ROOT/"work/muse_runaway"; T=W/"tables"
def fl(x):
    try: return float(x)
    except: return float('nan')
rows=list(csv.DictReader(open(T/"consolidated_all.csv")))
bins=np.arange(0,1125,25)  # uniform 25 km/s bins
fig,axes=plt.subplots(1,2,figsize=(10,4))
panels=[(axes[0],[("COSMOS_pmstars","COSMOS catalogue MS/UCD (bulk, A2)"),("Kepler772","Kepler772 second pass")]),
        (axes[1],[("COSMOS_final","COSMOS final vetted"),("EDFS","EDFS")])]
for ax,specs in panels:
    for sample,label in specs:
        vs=[fl(r['vtan_recomp']) for r in rows if r['sample']==sample and r.get('dist_class_ok')=="True" and fl(r['vtan_recomp'])==fl(r['vtan_recomp'])]
        if vs: ax.hist(vs,bins=bins,alpha=0.55,label=f"{label} n={len(vs)}")
for ax in axes:
    for x in (200,250,400): ax.axvline(x,color="k",lw=0.8,ls="--")
    ax.set_xlim(0,1100); ax.set_xlabel("v_tan, class-appropriate distance (km/s); uniform 25 km/s bins")
    ax.set_yscale("log"); ax.legend(fontsize=7); ax.grid(alpha=0.3)
axes[0].set_ylabel("count per 25 km/s bin (log)")
fig.suptitle("Transverse velocities from pm proper motions (A1/A3/A6 class-appropriate distances; dashed: 200/250/400 km/s)")
fig.tight_layout(); fig.savefig(W/"figures/vtan_distribution.png",dpi=150)
print("wrote figures/vtan_distribution.png (uniform 25 km/s bins, 0-1100)")
