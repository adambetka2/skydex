import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, re, warnings, numpy as np, pandas as pd
warnings.simplefilter("ignore")
sys.path.insert(0,"code/muse_grism"); import speclib as SP
from matplotlib.path import Path
# usage: 40_coverage.py <objects.csv cid,ra,dec> <progs comma> <out.csv> [index.csv]
O=pd.read_csv(sys.argv[1]); progs=[int(x) for x in sys.argv[2].split(",")]
I=pd.read_csv(sys.argv[4] if len(sys.argv)>4 else "work/transients2/spec/dispersed_index.csv"); 
if "program" in I: I=I[I.program.isin(progs)]
rows=[]
for e in I.itertuples():
    v=np.array(re.findall(r"[-\d.]+", e.s_region_pred.split("ICRS")[1]), float).reshape(-1,2); c=v.mean(0); cd=np.cos(np.radians(c[1]))
    P=Path(np.c_[(v[:,0]-c[0])*cd, v[:,1]-c[1]]*1.03)
    ins=P.contains_points(np.c_[(O.ra-c[0])*cd, O.dec-c[1]])
    if not ins.any(): continue
    w=SP.wcs_of(e.exposure)
    for r in O[ins].itertuples():
        x,y=w.invert(r.ra,r.dec)
        if np.isfinite(x) and -0.5<float(x)<4087.5 and -0.5<float(y)<4087.5:
            rows.append(dict(cid=r.cid,exposure=e.exposure,program=e.program,detector=e.detector,element=e.element,start=e.start_utc,exptime=e.exptime_s,roll_ref=e.roll_ref,x0=round(float(x),2),y0=round(float(y),2)))
R=pd.DataFrame(rows); R.to_csv(sys.argv[3],index=False)
print(R.groupby(["cid","element"]).size().head(50).to_string() if len(R) else "no coverage")
print("rows",len(R))
