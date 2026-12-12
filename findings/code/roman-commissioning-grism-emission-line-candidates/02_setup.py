import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import numpy as np, pandas as pd, glob, shutil
from scipy.spatial import cKDTree
os.makedirs("work/muse_grism/spec/frames",exist_ok=True)
os.makedirs("work/muse_grism/spec/wcs",exist_ok=True)
# symlink cached PFAC frames from highz (read-only reuse; speclib.fetch_frame downloads any missing)
n=0
for f in glob.glob("work/highz/spec/frames/*.npz"):
    dst="work/muse_grism/spec/frames/"+os.path.basename(f)
    if not os.path.exists(dst): os.symlink(os.path.abspath(f),dst); n+=1
print("linked frames",n)
for fn in ("geom_list.csv","coverage_objects.csv"):
    shutil.copy("work/highz/spec/"+fn,"work/muse_grism/spec/"+fn)
# --- PFAC positive-control objects: DESI galaxies with secure z matched to sources.parquet
S=pd.read_parquet("work/muse_grism/spec/sources.parquet")
D=pd.read_csv("work/highz/spec/field_redshifts_desi.csv")
D=D[(D.zwarn==0)&(D.spectype=="GALAXY")&(D.z>0.05)&(D.z<0.5)&(D.deltachi2>100)].reset_index(drop=True)
cd=np.cos(np.radians(73.0)); tree=cKDTree(np.c_[S.ra.values*cd,S.dec.values])
rows=[]
for r in D.itertuples():
    d,i=tree.query([r.mean_fiber_ra*cd,r.mean_fiber_dec],k=1)
    if d*3600<2.0:
        s=S.iloc[i]
        if np.isfinite(s.m_f158) and s.m_f158<23:
            rows.append(dict(cid="desi_%d"%r.targetid,ra=s.ra,dec=s.dec,kind="desigal",m_f106=s.m_f106,m_f129=s.m_f129,m_f158=s.m_f158,m_f184=s.m_f184,z_desi=r.z,deltachi2=r.deltachi2,sep_arcsec=d*3600))
R=pd.DataFrame(rows).sort_values("m_f158").reset_index(drop=True)
# dedupe by source position
R=R.drop_duplicates(subset=["ra","dec"]).reset_index(drop=True)
R.to_csv("work/muse_grism/spec/objects_desi.csv",index=False)
print("DESI controls matched:",len(R)); print(R.head(20).to_string(index=False))
# highz vstar/gal/tdwarf control objects (continuum controls), with mags already present
O=pd.read_csv("work/highz/spec/objects.csv"); O=O[O.kind.isin(["vstar","gal","tdwarf","target"])].copy()
O.to_csv("work/muse_grism/spec/objects_highz.csv",index=False); print(O.kind.value_counts().to_dict())
# combined control list for extraction test (desigal kind renamed in stack outputs later)
C=pd.concat([R[["cid","ra","dec","kind","m_f106","m_f129","m_f158","m_f184"]],O],ignore_index=True)
C.to_csv("work/muse_grism/spec/objects_controls.csv",index=False); print("controls total",len(C))
