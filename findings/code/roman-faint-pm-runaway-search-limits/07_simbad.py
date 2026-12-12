import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("MKL_NUM_THREADS","1"); os.environ.setdefault("NUMEXPR_NUM_THREADS","1")
# SIMBAD cone checks (Harvard TAP) for top candidates with must-return control. Generic UA, sequential.
import csv, pathlib, requests
ROOT=pathlib.Path("the project root"); W=ROOT/"work/muse_runaway"; T=W/"tables"
UA={"User-Agent":"muse-runaway/1.0"}
EP="https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
def tap(q):
    r=requests.post(EP,data={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":q},headers=UA,timeout=90); r.raise_for_status(); return r.text
def fl(x):
    try: return float(x)
    except: return float('nan')
# control: KIC 8462852 cone must return (pm's control object, code/pm/52)
ctrl=tap("SELECT TOP 3 main_id, otype, ra, dec FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',301.564392,44.456875,0.0014))=1")
print("SIMBAD_CONTROL:\n",ctrl[:500]); (T/"simbad_control.txt").write_text(ctrl)
assert len(ctrl.strip().splitlines())>1, "control failed (empty)"
cand=[]
p=T/"candidates_ge250.csv"
if p.exists(): cand=list(csv.DictReader(open(p)))
if not cand and (T/"top_by_vtan.csv").exists(): cand=list(csv.DictReader(open(T/"top_by_vtan.csv")))[:15]
out=[]
for r in cand[:20]:
    ra,dec=fl(r['ra']),fl(r['dec'])
    if not (ra==ra): continue
    q=f"SELECT TOP 5 main_id, otype, ra, dec, pmra, pmdec, plx_value FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{ra:.6f},{dec:.6f},0.0014))=1"
    try: txt=tap(q)
    except Exception as e: txt=f"ERROR {e}"
    out.append(dict(name=r['name'],sample=r['sample'],ra=ra,dec=dec,simbad=txt.strip().replace(chr(10),' | ')[:600]))
with open(T/"simbad_checks.csv","w",newline='') as f:
    w=csv.DictWriter(f,fieldnames=["name","sample","ra","dec","simbad"]); w.writeheader(); w.writerows(out)
for o in out: print(o['name'], o['simbad'][:200])
