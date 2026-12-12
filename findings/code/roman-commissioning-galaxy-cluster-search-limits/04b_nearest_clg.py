import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, io, time, warnings
warnings.simplefilter("ignore")
import pandas as pd, numpy as np, requests
# usage: 04b_nearest_clg.py <candidates_csv> <out_csv>
# SIMBAD cone 600" per candidate; nearest ClG/cluster-like object distance.
UA={"User-Agent":"sky-research-client/1.0 (public-data research; read-only)"}
URL="https://simbad.harvard.edu/simbad/sim-tap/sync"
def cone(ra,dec,rad):
    q="SELECT main_id, ra, dec, otype FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', %.6f, %.6f, %.6f)) = 1"%(ra,dec,rad/3600)
    r=requests.post(URL,data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),headers=UA,timeout=180)
    if r.status_code!=200 or r.text.lstrip().startswith("<"): return None
    return pd.read_csv(io.StringIO(r.text))
def sep_arcsec(ra1,dec1,ra2,dec2):
    return np.hypot((ra1-ra2)*np.cos(np.radians(dec1)),dec1-dec2)*3600
cand=pd.read_csv(sys.argv[1])
if "mode" in cand.columns: cand=cand[cand["mode"]=="real"]
# control
ctrl=cone(52.725,-52.39,600); print("CONTROL rows",0 if ctrl is None else len(ctrl),flush=True)
rows=[]
for i,r in cand.iterrows():
    d=cone(float(r.ra),float(r.dec),600); time.sleep(0.3)
    if d is None: rows.append(dict(ra=r.ra,dec=r.dec,prog=r.get("prog",""),nearest_ClG_arcsec=np.nan,nearest_name="NOT CHECKED")); continue
    cl=d[d.otype.astype(str).str.contains("ClG",case=False,na=False)]
    if len(cl)==0: rows.append(dict(ra=r.ra,dec=r.dec,prog=r.get("prog",""),nearest_ClG_arcsec=np.nan,nearest_name="none within 600arcsec")); continue
    sep=sep_arcsec(float(r.ra),float(r.dec),cl.ra.values,cl.dec.values); j=np.argmin(sep)
    rows.append(dict(ra=r.ra,dec=r.dec,prog=r.get("prog",""),nearest_ClG_arcsec=float(sep[j]),nearest_name=str(cl.main_id.values[j])))
    print(r.ra,r.dec,"nearestClG",round(float(sep[j]),1),cl.main_id.values[j],flush=True)
pd.DataFrame(rows).to_csv(sys.argv[2],index=False)
print("saved",sys.argv[2],flush=True)
