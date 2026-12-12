import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("MKL_NUM_THREADS","1"); os.environ.setdefault("NUMEXPR_NUM_THREADS","1")
import csv, hashlib, math, statistics, json, subprocess, pathlib
ROOT=pathlib.Path("the project root"); W=ROOT/"work/muse_runaway"; T=W/"tables"; T.mkdir(parents=True,exist_ok=True)
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for c in iter(lambda:f.read(1<<20),b''): h.update(c)
    return h.hexdigest()[:16]
def read(p):
    with open(p,newline='') as f: return list(csv.DictReader(f))
def fl(x):
    try: return float(x)
    except: return float('nan')
def mu_mag(a,b): return math.hypot(fl(a),fl(b)) if fl(a)==fl(a) and fl(b)==fl(b) else float('nan')
rows=[]; prov=[]
def add(sample,src,rec):
    rows.append(rec); prov.append((sample,src,len(rows)))
# COSMOS final 76
p=ROOT/"work/pm/cosmos/products/cosmos_candidates_final.csv"; prov.append((p,len(read(p)),sha(p)))
for r in read(p):
    rows.append(dict(sample="COSMOS_final",name=r['name'],ra=fl(r['ra']),dec=fl(r['dec']),pmra=r['pmra'],pmdec=r['pmdec'],mu=fl(r['pm']),mu_err=fl(r['pm_err']),
      dist_pc=fl(r['d_pc']),vtan_table=fl(r['vtan']),dist_note=r.get('dist_note',''),cls=r['cls'],known=r.get('known',''),status=r.get('status',''),source_file=str(p.relative_to(ROOT)),
      d_alt=float('nan'),vtan_alt=float('nan'),alt_note=""))
# COSMOS pm_stars 3812
p=ROOT/"work/pm/cosmos/products/cosmos_pm_stars.csv"; prov.append((p,len(read(p)),sha(p)))
for r in read(p):
    rows.append(dict(sample="COSMOS_pmstars",name=r['name'],ra=fl(r['ra_roman']),dec=fl(r['dec_roman']),pmra=r['pmra_cosdec'],pmdec=r['pmdec'],mu=fl(r['pm']),mu_err=fl(r['pm_err']),
      dist_pc=fl(r['d_ms_pc']),vtan_table=fl(r['vtan_ms']),dist_note="solar-sequence d_ms",cls=("WD" if r.get('cls_WD')=='True' else ("FAST" if r.get('cls_FAST')=='True' else ("UCD" if r.get('cls_UCD')=='True' else "MS"))),known=("gaia" if r.get('gaia_dr3') else ""),status="",source_file=str(p.relative_to(ROOT)),d_alt=float('nan'),vtan_alt=float('nan'),alt_note=""))
# EDFS 15
p=ROOT/"work/pm/edfs1062/products/edfs_candidates.csv"; prov.append((p,len(read(p)),sha(p)))
for r in read(p):
    rows.append(dict(sample="EDFS",name=r['name'],ra=fl(r['ra_roman']),dec=fl(r['dec_roman']),pmra=r['comb_pmx'],pmdec=r['comb_pmy'],mu=fl(r['comb_pm']),mu_err=fl(r['comb_err']),
      dist_pc=fl(r['dist_pc']),vtan_table=fl(r['vtan_kms']),dist_note=r.get('dist_assumption',''),cls=r['cls'],known=r.get('gaia_dr3',''),status=r['status'],source_file=str(p.relative_to(ROOT)),
      d_alt=fl(r['d_if_wd_pc']),vtan_alt=fl(r['vtan_if_wd_kms']),alt_note="if WD"))
# Kepler 772 list
p=ROOT/"work/pm/kepler_p1/products/kepler_candidates.csv"; prov.append((p,len(read(p)),sha(p)))
for r in read(p):
    rows.append(dict(sample="Kepler772",name=r['name'],ra=fl(r['rra']),dec=fl(r['rdec']),pmra=r['pmE'],pmdec=r['pmN'],mu=fl(r['mu']),mu_err="",
      dist_pc=fl(r['d_ms']),vtan_table=fl(r['v_ms']),dist_note="MS photometric (pm d_ms)",cls=r['class'],known="",status=r.get('status',''),source_file=str(p.relative_to(ROOT)),d_alt=float('nan'),vtan_alt=float('nan'),alt_note=""))
# Kepler confirmed 8342 (no per-row distances in this file)
p=ROOT/"work/pm/kepler_p1/products/kepler_confirmed_all.csv"; prov.append((p,len(read(p)),sha(p)))
for r in read(p):
    mu=mu_mag(r['pmE'],r['pmN'])
    dmin250=250/(4.74047*mu/1000) if mu==mu and mu>0 else float('nan')
    rows.append(dict(sample="Kepler8342_nodist",name="",ra=fl(r['rra']),dec=fl(r['rdec']),pmra=r['pmE'],pmdec=r['pmN'],mu=mu,mu_err="",
      dist_pc=float('nan'),vtan_table=float('nan'),dist_note=f"d_needed_for_250kms={dmin250:.0f}pc",cls=r['class'],known="",status="",source_file=str(p.relative_to(ROOT)),d_alt=float('nan'),vtan_alt=float('nan'),alt_note=""))
# Amendment A1 flags (RULES.md): class-appropriate distance?
for r in rows:
    r['dist_class_ok']="True"; r['vtan_bracket_factor']="1.0"
    if r['sample']=="COSMOS_pmstars" and r['cls'] in ("WD","FAST"):
        r['dist_class_ok']="False"; r['dist_note']+=" | A1: d_ms not class-appropriate"
    if r['sample']=="Kepler772" and ("white dwarf" in r['cls']):
        r['dist_class_ok']="False"; r['dist_note']+=" | A1: v_ms is MS-assumption upper bound (class derived from v_ms)"
    if r['sample']=="Kepler772" and r['cls']=="ultracool dwarf candidate":
        r['dist_class_ok']="False"; r['dist_note']+=" | A3: d_ms is MS-locus distance, not UCD-appropriate; v is upper bound"
    if r['sample']=="COSMOS_final" and r['cls']=="M dwarf or subdwarf":
        r['dist_class_ok']="False"; r['dist_note']+=" | A3: pm dist_note = upper limit if metal-poor; v is upper bound"
    if r['sample']=="Kepler772" and r['cls']=="halo subdwarf candidate":
        r['vtan_bracket_factor']="0.55"; r['dist_note']+=" | A1: subdwarf bracket x0.55 (1.3mag) reported alongside"
# recompute vtan check
for r in rows:
    if r['dist_pc']==r['dist_pc'] and r['mu']==r['mu']:
        r['vtan_recomp']=4.74047*(r['mu']/1000)*r['dist_pc']
    else: r['vtan_recomp']=float('nan')
    if r['d_alt']==r['d_alt'] and r['mu']==r['mu']:
        r['vtan_alt_recomp']=4.74047*(r['mu']/1000)*r['d_alt']
    else: r['vtan_alt_recomp']=r['vtan_alt']
# write consolidated (drop exact duplicate COSMOS_final rows also in pmstars? keep flagged by sample; dedup key for stats handled in script02)
fields=list(rows[0].keys())
with open(T/"consolidated_all.csv","w",newline='') as f:
    w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)
with open(W/"PROVENANCE.txt","w") as f:
    f.write("Copied read-only (no files moved; paths+sha256[:16]+rowcounts read 2026-12-12)\n")
    for item in prov:
        if len(item)==3: f.write(f"{item[0]} rows={item[1]} sha={item[2]}\n")
    f.write("Kepler full-tile kepler1087: no finished final candidate table used (see RULES sec1).\n")
# stats
def pct(v,q):
    v=sorted(x for x in v if x==x)
    if not v: return float('nan')
    i=min(len(v)-1,max(0,int(round(q*(len(v)-1))))); return v[i]
lines=[]
samples={}
for r in rows: samples.setdefault(r['sample'],[]).append(r)
lines.append(f"total consolidated rows {len(rows)}")
for s,rs in samples.items():
    vs=[r['vtan_recomp'] for r in rs]; mus=[r['mu'] for r in rs]
    nd=sum(1 for v in vs if v==v)
    lines.append(f"{s}: n={len(rs)} with_dist={nd} mu_med={pct(mus,0.5):.1f} mu_max={pct(mus,1.0):.1f} | vtan med={pct(vs,0.5):.1f} p90={pct(vs,0.9):.1f} p99={pct(vs,0.99):.1f} max={pct(vs,1.0):.1f} | >=100:{sum(v>=100 for v in vs if v==v)} >=200:{sum(v>=200 for v in vs if v==v)} >=250:{sum(v>=250 for v in vs if v==v)} >=400:{sum(v>=400 for v in vs if v==v)}")
    ok=[r['vtan_recomp'] for r in rs if r.get('dist_class_ok')=="True"]
    lines.append(f"  A1 class-appropriate only: n_dist={sum(1 for v in ok if v==v)} med={pct(ok,0.5):.1f} p99={pct(ok,0.99):.1f} max={pct(ok,1.0):.1f} >=200:{sum(v>=200 for v in ok if v==v)} >=250:{sum(v>=250 for v in ok if v==v)} >=400:{sum(v>=400 for v in ok if v==v)}")
# check recomputed vs table
diffs=[abs(r['vtan_recomp']-r['vtan_table']) for r in rows if r['vtan_recomp']==r['vtan_recomp'] and r['vtan_table']==r['vtan_table']]
lines.append(f"vtan recompute vs pm table: max_abs_diff={max(diffs) if diffs else 'NA':.2f} km/s (n={len(diffs)})")
# top lists
def top(rs,key,n=25):
    return sorted([r for r in rs if r.get(key)==r.get(key)],key=lambda r:-r[key])[:n]
with open(T/"top_by_vtan.csv","w",newline='') as f:
    w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
    seen=set()
    for r in top(rows,'vtan_recomp',60):
        w.writerow(r)
with open(T/"vtan_stats.txt","w") as f: f.write("\n".join(lines)+"\n")
print("\n".join(lines))
