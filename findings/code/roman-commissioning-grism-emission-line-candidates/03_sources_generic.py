import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
# usage: 03_sources_generic.py <prog> <catdir>  -> work/muse_grism/spec/sources_<prog>.parquet
# Base = first f158 (else f184) L4 catalogue in catdir; other filters matched within 0.6 arcsec.
prog,catdir=sys.argv[1],sys.argv[2]
CEN=(float(sys.argv[3]),float(sys.argv[4])) if len(sys.argv)>4 else None
def load(filt):
    fs=sorted(glob.glob("%s/*_%s.parquet"%(catdir,filt)))
    if not fs: return None
    if CEN is None:
        c=pd.read_parquet(fs[0]); print(filt,fs[0],len(c),list(c.columns)[:14]); return c
    best=None
    for f in fs:
        c=pd.read_parquet(f,columns=["ra_psf","dec_psf"]); d=np.hypot(np.nanmedian(c.ra_psf.values)-CEN[0],np.nanmedian(c.dec_psf.values)-CEN[1])
        if best is None or d<best[0]: best=(d,f)
    c=pd.read_parquet(best[1]); print(filt,best[1],"dist %.3f deg"%best[0],len(c)); return c
base=load("f158")
if base is None: base=load("f184")
if base is None: raise SystemExit("no base catalogue")
ok=np.isfinite(base.ra_psf.values)&np.isfinite(base.dec_psf.values); base=base[ok].reset_index(drop=True)
ra=base.ra_psf.values; dec=base.dec_psf.values
out=pd.DataFrame(dict(ra=ra,dec=dec))
def mag(c,fluxcol="psf_flux"):
    f=c[fluxcol].values; return 31.4-2.5*np.log10(np.where(f>0,f,np.nan))
cd=np.cos(np.radians(np.nanmedian(dec))); tree=cKDTree(np.c_[ra*cd,dec])
filtset={}
for filt in ("f106","f129","f158","f184"):
    c=load(filt)
    if c is None: out["m_"+filt]=np.nan; continue
    if filt in ("f158",) and len(c)==len(base): out["m_"+filt]=mag(c); filtset[filt]=c; continue
    c=c[np.isfinite(c.ra_psf.values)&np.isfinite(c.dec_psf.values)].reset_index(drop=True)
    t=cKDTree(np.c_[c.ra_psf.values*cd,c.dec_psf.values]); d,i=t.query(np.c_[ra*cd,dec])
    m=np.full(len(out),np.nan); ok=d*3600<0.6; m[ok]=mag(c)[i[ok]]; out["m_"+filt]=m; filtset[filt]=c
# compactness proxy: is_extended if present else False; r50 not in single-exposure cats -> use is_extended
ext=base.is_extended.values if "is_extended" in base else np.zeros(len(base),bool)
out["r50_f158"]=np.nan
out["star"]=(~ext)&(out.m_f158>16.5)&(out.m_f158<20.5)
if "psf_flags" in base.columns: out["star"]&= (base.psf_flags.fillna(1).values==0)
out=out[(out.m_f158<24.5)|(out.m_f129<24.5)].reset_index(drop=True)
out.to_parquet("work/muse_grism/spec/sources_%s.parquet"%prog,index=False)
print(prog,"sources",len(out),"stars",int(out.star.sum()),"filters present",[k for k in filtset])
