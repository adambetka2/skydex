import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, warnings, glob, re
warnings.simplefilter("ignore")
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0,"code")
from s3util import get
# usage: 08_pixel_batch.py <candidates_csv_with_label>
# Groups candidates by L3 sky cell, downloads each coadd once, renders +-2arcmin
# cutouts (slice members marked), deletes the file. Output figs/batch/<label>.png
cand=pd.read_csv(sys.argv[1])
os.makedirs("work/muse_clusters/figs/batch",exist_ok=True)
# per-prog meta for cell lookup (f158 rows)
metas={}
for prog in cand.prog.unique():
    m=pd.concat([pd.read_csv(f,dtype=str) for f in glob.glob(f"work/highz/cat/{prog}/meta_*.csv")],ignore_index=True).drop_duplicates(["cell","visit","filt"])
    metas[prog]=m[m.filt.str.lower()=="f158"].copy()
samples={}
def find_cell(prog,ra,dec):
    m=metas[prog]
    d=((m.ra_c.astype(float)-ra)*np.cos(np.radians(dec)))**2+(m.dec_c.astype(float)-dec)**2
    row=m.iloc[int(np.argmin(d.values))]
    return row
cand["cell"]=[find_cell(r.prog,float(r.ra),float(r.dec)).cell for r in cand.itertuples()]
cand["visit"]=[str(find_cell(r.prog,float(r.ra),float(r.dec)).visit) for r in cand.itertuples()]
print(cand.groupby(["prog","cell"]).size().to_dict(),flush=True)
for (prog,cell,visit),grp in cand.groupby(["prog","cell","visit"]):
    if prog not in samples:
        samples[prog]=pd.read_parquet(f"work/muse_clusters/cat/sample2_{prog}.parquet")
    m=metas[prog]
    pat=re.compile(rf"^roman/public/{prog}/L3/r\d+_p_v{visit}_{re.escape(cell)}_f158_coadd\.asdf\t")
    key=None
    for line in open("data/index/keys.tsv"):
        if pat.search(line): key=line.split("\t")[0]; break
    if not key:
        print("NOKEY",prog,cell,visit,flush=True); continue
    dest=f"work/muse_clusters/l3tmp_batch_{prog}_{cell}.asdf"
    get(key,dest)
    import asdf
    with asdf.open(dest) as af:
        rom=af.tree["roman"]; img=np.array(rom.data); wcs=rom.meta.wcs
        samp=samples[prog]
        for _,r in grp.iterrows():
            if os.path.exists(f"work/muse_clusters/figs/batch/{r.label}.png"): print("skip exists",r.label,flush=True); continue
            ra,dec=float(r.ra),float(r.dec)
            sub=samp[(np.abs((samp.ra-ra)*np.cos(np.radians(dec)))<0.035)&(np.abs(samp.dec-dec)<0.035)]
            try:
                cx,cy=[float(v[0]) for v in wcs.world_to_pixel_values([ra],[dec])]
                px,py=wcs.world_to_pixel_values(sub.ra.values,sub.dec.values)
            except Exception as e:
                print("WCSFAIL",r.label,e,flush=True); continue
            half=int(120/0.055); x0,x1=int(cx-half),int(cx+half); y0,y1=int(cy-half),int(cy+half)
            cut=img[max(y0,0):y1,max(x0,0):x1]
            # coverage fraction: finite & nonzero pixels in aperture disc approx by box
            med=np.nanmedian(cut); mad=np.nanmedian(np.abs(cut-med))*1.4826
            p99=np.nanpercentile(cut,99)
            scale=max(3*mad,(p99-med)/3.0,1e-30)
            disp=np.arcsinh(np.clip((cut-med)/scale,-2,10))
            fig,ax=plt.subplots(figsize=(7,7))
            ax.imshow(disp,origin="lower",cmap="gray_r",vmin=-1,vmax=3)
            px=np.asarray(px,float); py=np.asarray(py,float)
            inslice=np.abs(sub.C1.values-float(r.cen))<=0.20
            rel=((px-x0)>=0)&((px-x0)<cut.shape[1])&((py-y0)>=0)&((py-y0)<cut.shape[0])
            ax.scatter((px-x0)[rel&~inslice],(py-y0)[rel&~inslice],s=25,facecolors="none",edgecolors="gray",alpha=0.6)
            ax.scatter((px-x0)[rel&inslice],(py-y0)[rel&inslice],s=90,facecolors="none",edgecolors="red",label="slice members")
            # brightest slice member
            if inslice.sum():
                j=np.where(inslice)[0][np.argmin(sub.m158.values[inslice])]
                if rel[j]: ax.scatter([(px-x0)[j]],[(py-y0)[j]],s=220,marker="*",color="cyan",label="brightest slice member")
            ax.add_patch(plt.Circle((cx-x0,cy-y0),90/0.055,fill=False,color="cyan",lw=2))
            ax.set_title(f"{r.label} prog{prog} RA{ra:.5f} Dec{dec:.5f} cen{r.cen} S{r.S:.1f} exc{r.excess:.0f} step{int(r.depth_step_suspect) if 'depth_step_suspect' in r else '?'}")
            ax.set_xticks([]); ax.set_yticks([]); ax.legend(loc="lower left",fontsize=8)
            fig.tight_layout(); fig.savefig(f"work/muse_clusters/figs/batch/{r.label}.png",dpi=100); plt.close(fig)
            print("rendered",r.label,flush=True)
    os.remove(dest)
    print("deleted",dest,flush=True)
cand.to_csv("work/muse_clusters/results/batch_cells.csv",index=False)
print("BATCH DONE",flush=True)
