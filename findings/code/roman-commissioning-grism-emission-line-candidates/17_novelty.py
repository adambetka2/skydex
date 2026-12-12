import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import requests, urllib.parse, csv, io, numpy as np, pandas as pd
H={"User-Agent":"astro-catalog-client/1.0"}
def tap(q):
    u="https://simbad.harvard.edu/simbad/sim-tap/sync?"+urllib.parse.urlencode({"request":"doQuery","lang":"ADQL","query":q,"format":"csv"})
    r=requests.get(u,headers=H,timeout=120)
    if r.status_code!=200: print("ERR",r.status_code); return []
    return list(csv.DictReader(io.StringIO(r.text)))
print("control NGC6543:",tap("SELECT main_id,ra,dec,otype FROM basic WHERE main_id='NGC 6543'"))
P=pd.read_csv("work/muse_grism/candidates_pass.csv")
S=pd.read_parquet("work/muse_grism/spec/sources.parquet")
rows=[]
for r in P.itertuples():
    res=tap("SELECT TOP 10 main_id,ra,dec,otype FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.6f,%.6f,0.00278))"%(r.ra,r.dec))
    # morphology from sources (nearest within 2")
    d=np.hypot((S.ra.values-r.ra)*np.cos(np.radians(r.dec)),S.dec.values-r.dec)*3600; j=np.argmin(d)
    rows.append(dict(cid=r.cid,ra=r.ra,dec=r.dec,m_f158=r.m_f158,lam=r.lam_max,max_sn=r.max_sn,simbad="; ".join("%s(%s)"%(x["main_id"],x["otype"]) for x in res),r50=float(S.r50_f158.values[j]) if d[j]<2 else np.nan,src_sep=float(d[j])))
    print(rows[-1])
pd.DataFrame(rows).to_csv("work/muse_grism/passers_novelty.csv",index=False)
