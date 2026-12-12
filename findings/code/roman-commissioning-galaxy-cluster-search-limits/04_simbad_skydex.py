import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, io, time, subprocess, warnings
warnings.simplefilter("ignore")
import pandas as pd, requests
# usage: 04_simbad_skydex.py <candidates_csv>
# Read-only SIMBAD TAP (Harvard + Strasbourg mirrors, POST doQuery as in code/dwarfgal/a03_known.py).
# Control first: cone on Abell 3128 must return rows. All-object cone, then flag cluster-like otypes.
UA={"User-Agent":"sky-research-client/1.0 (public-data research; read-only)"}
URLS=["https://simbad.harvard.edu/simbad/sim-tap/sync","https://simbad.cds.unistra.fr/simbad/sim-tap/sync"]
def tap(url,q):
    try:
        r=requests.post(url,data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),headers=UA,timeout=180)
        if r.status_code!=200 or r.text.lstrip().startswith("<"): return None, r.status_code
        return pd.read_csv(io.StringIO(r.text)), 200
    except Exception as e: return None, type(e).__name__
def cone(url,ra,dec,rad_arcsec):
    q="SELECT main_id, ra, dec, otype FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', %.6f, %.6f, %.6f)) = 1"%(ra,dec,rad_arcsec/3600)
    return tap(url,q)
log=[]; url_ok=None; df=None; st=None
for u in URLS:
    df,st=cone(u,52.725,-52.39,600)
    if df is not None and len(df)>0: url_ok=u; break
if url_ok:
    log.append(f"CONTROL OK via {url_ok}: Abell3128 cone 600arcsec returned {len(df)} rows; first: {df.main_id.iloc[0]} ({df.otype.iloc[0]})")
    cl=df[df.otype.astype(str).str.contains("ClG",case=False,na=False)]
    log.append(f"CONTROL cluster-like (ClG) rows: {len(cl)}")
else:
    log.append(f"CONTROL FAILED (SIMBAD NOT CHECKED): last status {st}")
print(log[-1] if log else "",flush=True)
results=[]
cand=None
if len(sys.argv)>1:
    cand=pd.read_csv(sys.argv[1])
    if "mode" in cand.columns: cand=cand[cand["mode"]=="real"]
    for i,r in cand.iterrows():
        if url_ok is None:
            results.append(dict(ra=r.ra,dec=r.dec,n_obj=-1,cluster_like="NOT CHECKED",names="")); continue
        d,st2=cone(url_ok,float(r.ra),float(r.dec),120); time.sleep(0.3)
        if d is None:
            results.append(dict(ra=r.ra,dec=r.dec,n_obj=-1,cluster_like="NOT CHECKED",names="")); log.append(f"{r.ra},{r.dec} NOT CHECKED status {st2}"); continue
        cl=d[d.otype.astype(str).str.contains("ClG|Cld|Pair|Gtow|Grp",case=False,na=False)]
        names=" | ".join(f"{a}({b})" for a,b in zip(cl.main_id,cl.otype))[:400]
        results.append(dict(ra=r.ra,dec=r.dec,n_obj=len(d),cluster_like=len(cl),names=names))
        print(r.ra,r.dec,"n",len(d),"ClG",len(cl),names[:120],flush=True)
    pd.DataFrame(results).to_csv("work/muse_clusters/results/simbad_matches.csv",index=False)
    cand.to_csv("work/muse_clusters/results/skydex_input.csv",index=False)
    cp=subprocess.run([".venv/bin/python","code/skydex/match.py","--csv","work/muse_clusters/results/skydex_input.csv","--ra-col","ra","--dec-col","dec","--radius","120","--out","work/muse_clusters/results/skydex_matches.csv"],capture_output=True,text=True)
    log.append("SKYDEX stdout head:\n"+"\n".join(cp.stdout.splitlines()[:20]))
open("work/muse_clusters/results/simbad_log.txt","w").write("\n".join(log))
print("done",flush=True)
