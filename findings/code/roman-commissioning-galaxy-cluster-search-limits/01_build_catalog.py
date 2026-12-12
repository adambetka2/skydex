import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, glob, warnings
warnings.simplefilter("ignore")
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

# usage: 01_build_catalog.py <prog> [short_filter]
# Reads L3 sky-cell L4 cats cached read-only in work/highz/cat/<prog>/ (public bucket
# products fetched by code/highz/01_fetch_l3cat.py; see that script to refetch).
# Builds per-source median fluxes per filter and the RULES.md quality sample.
prog=sys.argv[1]
short_default={"1049":"f062","1062":"f062","1084":"f106","1089":"f062","1020":"f062","1061":"f062"}
SHORT=(sys.argv[2] if len(sys.argv)>2 else short_default.get(prog,"f062")).lower()
REF="f158"
cols=["ra","dec","kron_flux","kron_flux_err","aper08_flux","aper08_flux_err","psf_flags","filt"]
files=sorted(glob.glob(f"work/highz/cat/{prog}/*.parquet")) or sorted(glob.glob(f"work/muse_clusters/catraw/{prog}/*.parquet"))
print(prog,"cells",len(files),"short",SHORT,flush=True)
parts=[]
for f in files:
    try: d=pd.read_parquet(f,columns=cols)
    except Exception as e: print("skip",f,e); continue
    parts.append(d)
D=pd.concat(parts,ignore_index=True)
D["filt"]=D["filt"].astype(str).str.lower()
print("rows",len(D),"filters",D.filt.value_counts().to_dict(),flush=True)

def per_filter(d):
    # cluster repeat detections within 0.5 arcsec grid cell, median flux
    fl=np.where((d.kron_flux>0),d.kron_flux,d.aper08_flux)
    fe=np.where((d.kron_flux>0),d.kron_flux_err,d.aper08_flux_err)
    g=pd.DataFrame({"ra":d.ra.values,"dec":d.dec.values,"fl":fl,"fe":fe,"pf":d.psf_flags.values})
    g=g[np.isfinite(g.fl.values)&(g.fl.values>0)]
    key=(np.round(g.ra.values*7200).astype(np.int64)*1000003+np.round(g.dec.values*7200).astype(np.int64))
    g["k"]=key
    out=g.groupby("k").agg(ra=("ra","median"),dec=("dec","median"),fl=("fl","median"),fe=("fe","median"),pf=("pf","median"),n=("fl","size")).reset_index(drop=True)
    return out

def match(ref,other,tol_arcsec=0.6):
    dec0=np.radians(np.median(ref.dec.values))
    def xy(d): return np.column_stack([d.ra.values*np.cos(dec0),d.dec.values])
    tree=cKDTree(xy(other)); dist,idx=tree.query(xy(ref),k=1)
    ok=dist<=tol_arcsec/3600.0
    return ok,idx

ref=per_filter(D[D.filt==REF]); ref=ref.rename(columns={"fl":"fl158","fe":"fe158","pf":"pf158","n":"n158"})
print("ref clusters",len(ref),flush=True)
res=ref.copy()
for filt,prefix in [(SHORT,"short"),("f184","184")]:
    sub=D[D.filt==filt]
    if len(sub)==0: 
        res[f"fl{prefix}"]=np.nan; res[f"fe{prefix}"]=np.nan; res[f"n{prefix}"]=0; continue
    o=per_filter(sub); ok,idx=match(ref,o)
    fl=np.full(len(ref),np.nan); fe=np.full(len(ref),np.nan); nn=np.zeros(len(ref),int)
    fl[ok]=o.fl.values[idx[ok]]; fe[ok]=o.fe.values[idx[ok]]; nn[ok]=o.n.values[idx[ok]]
    res[f"fl{prefix}"]=fl; res[f"fe{prefix}"]=fe; res[f"n{prefix}"]=nn
    print(filt,"clusters",len(o),"matched",int(ok.sum()),flush=True)

def ab(flux): return 31.4-2.5*np.log10(np.where(flux>0,flux,np.nan))
res["m158"]=ab(res.fl158.values); res["mshort"]=ab(res.flshort.values); res["m184"]=ab(res.fl184.values) if "fl184" in res else np.nan
res["C1"]=res.mshort-res.m158; res["C2"]=res.m158-res.m184
res["sn158"]=res.fl158/res.fe158; res["snshort"]=res.flshort/res.fe158*0+res.flshort/res.flshort.replace(0,np.nan)  # placeholder overwritten below
res["snshort"]=res.flshort/res["feshort"] if "feshort" in res else np.nan
res["prog"]=prog; res["short_filt"]=SHORT
os.makedirs("work/muse_clusters/cat",exist_ok=True)
out=f"work/muse_clusters/cat/merged_{prog}.parquet"
res.to_parquet(out,index=False)
q=res[(res.sn158>=5)&(res.snshort>=3)&(res.m158>=17)&(res.m158<=26.5)&(res.pf158==0)&np.isfinite(res.C1)].copy()
q.to_parquet(f"work/muse_clusters/cat/sample_{prog}.parquet",index=False)
print("merged",len(res),"sample",len(q),"saved",out,flush=True)
print(q[["m158","C1"]].describe().to_string(),flush=True)
