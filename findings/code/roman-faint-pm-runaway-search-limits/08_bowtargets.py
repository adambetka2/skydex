import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("MKL_NUM_THREADS","1"); os.environ.setdefault("NUMEXPR_NUM_THREADS","1")
# Create bow_targets.csv: primary >=250 candidates (class-ok) first; if none, top 5 class-ok by vtan as bow-shock checks (frozen RULES sec5: top candidates checked regardless).
import csv, pathlib
ROOT=pathlib.Path("the project root"); W=ROOT/"work/muse_runaway"; T=W/"tables"
def fl(x):
    try: return float(x)
    except: return float('nan')
rows=list(csv.DictReader(open(T/"consolidated_all.csv")))
progmap={"COSMOS_final":("1049","f158"),"COSMOS_pmstars":("1049","f158"),"EDFS":("1062","f106"),"Kepler772":("1087","f146"),"Kepler8342_nodist":("1087","f146")}
VETTED=("COSMOS_final","EDFS","Kepler772")
def ok(r):
    return r['sample'] in VETTED and r.get('dist_class_ok')=="True" and fl(r['vtan_recomp'])==fl(r['vtan_recomp'])
cand=[r for r in rows if ok(r) and fl(r['vtan_recomp'])*fl(r.get('vtan_bracket_factor') or 1)>=250]
cand=sorted(cand,key=lambda r:-fl(r['vtan_recomp']))
sel=cand[:8]
reason="primary>=250"
if not sel:
    sel=sorted([r for r in rows if ok(r)],key=lambda r:-fl(r['vtan_recomp']))[:5]; reason="top5 class-ok (no >=250; check anyway per RULES)"
with open(W/"bow_targets.csv","w",newline='') as f:
    w=csv.writer(f); w.writerow(["name","ra","dec","pmra","pmdec","prog","filt","sample","vtan_recomp","reason"])
    for r in sel:
        prog,filt=progmap.get(r['sample'],("1049","f158"))
        w.writerow([r['name'],r['ra'],r['dec'],r['pmra'],r['pmdec'],prog,filt,r['sample'],r['vtan_recomp'],reason])
print(reason, len(sel))
for r in sel: print(r['sample'],r['name'],r['vtan_recomp'])
