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
# usage: 06_pixels.py <prog> <ra> <dec> <filt> <label>
# Downloads the single L3 coadd covering the candidate (cell found via highz meta),
# renders a ~4 arcmin cutout with catalogue slice members marked, deletes the file.
prog,ra,dec,filt,label=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),sys.argv[4],sys.argv[5]
meta=pd.concat([pd.read_csv(f,dtype=str) for f in glob.glob(f"work/highz/cat/{prog}/meta_*.csv")],ignore_index=True).drop_duplicates(["cell","visit","filt"])
meta=meta[meta.filt.str.lower()==filt.lower()]
# live cells only: use ra_c/dec_c or ra_ref (names vary); pick nearest centre
for col_ra,col_dec in [("ra_c","dec_c"),("ra_ref","dec_ref")]:
    if col_ra in meta and meta[col_ra].notna().any(): break
meta["_d"]=((meta[col_ra].astype(float)-ra)*np.cos(np.radians(dec)))**2+(meta[col_dec].astype(float)-dec)**2
cellrow=meta.sort_values("_d").iloc[0]; cell=cellrow.cell; visit=cellrow.visit
print("cell",cell,"visit",visit,"centre",cellrow[col_ra],cellrow[col_dec],flush=True)
key=cellrow.key if isinstance(cellrow.get("key",None),str) and cellrow.key.startswith("roman/") else None
if key is None or "L4" in key:
    # find L3 coadd key from index
    pat=re.compile(rf"^roman/public/{prog}/L3/r\d+_p_v{visit}_{re.escape(cell)}_{filt.lower()}_coadd\.asdf\t")
    key=None
    for line in open("data/index/keys.tsv"):
        if pat.search(line): key=line.split("\t")[0]; break
print("key",key,flush=True)
if not key: sys.exit("no L3 coadd key found (recorded as pixel check not done)")
dest=f"work/muse_clusters/l3tmp_{label}_{filt}.asdf"
get(key,dest)
import asdf
with asdf.open(dest) as af:
    rom=af.tree.get("roman",af.tree); img=np.array(rom["data"] if isinstance(rom,dict) else rom.data); wcs=rom["meta"]["wcs"] if isinstance(rom,dict) else rom.meta.wcs
    print("img shape",img.shape,"wcs",type(wcs),flush=True)
    # world via gwcs/asdf wcsinfo fallback: use roman_datamodels? try wcs object
    samp=pd.read_parquet(f"work/muse_clusters/cat/sample_{prog}.parquet")
    sub=samp[(np.abs((samp.ra-ra)*np.cos(np.radians(dec)))<0.035)&(np.abs(samp.dec-dec)<0.035)]
    pix=None
    try:
        pix=wcs.world_to_pixel_values(sub.ra.values,sub.dec.values)
    except Exception as e:
        print("wcs world_to_pixel failed:",e,flush=True)
    # centre pixel
    try: cx,cy=wcs.world_to_pixel_values([ra],[dec]); cx,cy=float(cx[0]),float(cy[0])
    except Exception as e: print("centre wcs failed",e); cx,cy=img.shape[1]/2,img.shape[0]/2
    half=int(120/0.055)
    x0,x1=int(cx-half),int(cx+half); y0,y1=int(cy-half),int(cy+half)
    cut=img[max(y0,0):y1,max(x0,0):x1]
    fig,ax=plt.subplots(figsize=(8,8))
    med=np.nanmedian(cut); mad=np.nanmedian(np.abs(cut-med))*1.4826
    disp=np.arcsinh(np.clip((cut-med)/(3*mad+1e-30),-2,10))
    ax.imshow(disp,origin="lower",cmap="gray_r",vmin=-1,vmax=3)
    if pix is not None:
        px,py=[np.asarray(p,dtype=float) for p in pix]
        rel=((px-x0)>=0)&((px-x0)<cut.shape[1])&((py-y0)>=0)&((py-y0)<cut.shape[0])
        # slice members only if C1 available in sub (label encodes cen via env-free heuristic: all marked, title states sample)
        ax.scatter((px-x0)[rel],(py-y0)[rel],s=90,facecolors="none",edgecolors="red",label="sample sources")
        ax.add_patch(plt.Circle((cx-x0,cy-y0),90/0.055,fill=False,color="cyan",lw=2,label="90arcsec aperture"))
    ax.set_title(f"{label} prog {prog} {filt} cell {cell} RA {ra:.5f} Dec {dec:.5f}\nL3 coadd cutout +-2 arcmin (red circles=catalogue sources)")
    ax.legend(); fig.tight_layout()
    os.makedirs("work/muse_clusters/figs",exist_ok=True)
    fig.savefig(f"work/muse_clusters/figs/pixel_{label}_{filt}.png",dpi=120); plt.close(fig)
os.remove(dest)
print("deleted",dest,flush=True)
