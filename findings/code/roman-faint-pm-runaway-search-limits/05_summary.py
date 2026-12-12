import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("MKL_NUM_THREADS","1"); os.environ.setdefault("NUMEXPR_NUM_THREADS","1")
import csv, math, pathlib
ROOT=pathlib.Path("the project root"); W=ROOT/"work/muse_runaway"; T=W/"tables"
def fl(x):
    try: return float(x)
    except: return float('nan')
rows=list(csv.DictReader(open(T/"consolidated_all.csv")))
# dedup note: COSMOS_final rows overlap pm_stars; bulk stats use pm_stars+EDFS+Kepler772 as primary universe, finals flagged separately
prim=[r for r in rows if r['sample'] in ("COSMOS_pmstars","EDFS","Kepler772")]
prim_ok=[r for r in prim if r.get('dist_class_ok')=="True"]
for name,pool in [("primary_universe_A1classOK",prim_ok),("primary_universe_alldist",prim),("all_rows",rows)]:
    vs=sorted(fl(r['vtan_recomp']) for r in pool if fl(r['vtan_recomp'])==fl(r['vtan_recomp']))
    def pct(q): return vs[min(len(vs)-1,int(round(q*(len(vs)-1))))] if vs else float('nan')
    print(name, f"n_dist={len(vs)} med={pct(.5):.1f} p90={pct(.9):.1f} p99={pct(.99):.1f} max={pct(1):.1f} " +
          " ".join(f">={t}:{sum(v>=t for v in vs)}" for t in (100,200,250,400,600)))
# class-bracket failures among >=250 (A1: primary requires dist_class_ok and bracketed v>=250)
VETTED=("COSMOS_final","EDFS","Kepler772")
def primary_v250(r):
    if r['sample'] not in VETTED: return False
    if r.get('dist_class_ok')!="True": return False
    # A6: halo-subdwarf bracket range 0.50-0.63 (1-1.5 mag); claim only if v_low=0.50*v>=250
    bf=0.50 if r['cls']=="halo subdwarf candidate" else fl(r.get('vtan_bracket_factor') or 1)
    v=fl(r['vtan_recomp'])*bf
    if not (v>=250): return False
    alt=fl(r['vtan_alt_recomp'])
    if alt==alt and alt<250: return False
    return True
cand=[r for r in rows if primary_v250(r)]
cand_all=[r for r in rows if fl(r['vtan_recomp'])>=250]
print(f"A1-excluded from primary >=250 (class-inappropriate distances): {len(cand_all)-len(cand)} of {len(cand_all)}")
with open(T/"candidates_ge250.csv","w",newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(sorted(cand,key=lambda r:-fl(r['vtan_recomp'])))
print(f">=250 primary-class rows (all samples incl overlapping finals): {len(cand)}")
for r in sorted(cand,key=lambda r:-fl(r['vtan_recomp']))[:40]:
    alt=fl(r['vtan_alt_recomp'])
    print(f"{r['sample']:16s} {r['name'][:28]:28s} cls={r['cls'][:22]:22s} mu={fl(r['mu']):7.1f} d={fl(r['dist_pc']):8.0f} v={fl(r['vtan_recomp']):7.1f} v_alt={alt if alt==alt else float('nan'):.1f} known={r['known']} status={r['status']}")
# EDFS bracket detail
print("\nEDFS detail (primary vs if-WD):")
for r in [x for x in rows if x['sample']=="EDFS"]:
    print(r['name'], r['status'], r['cls'], f"mu={fl(r['mu']):.1f} d={fl(r['dist_pc']):.0f} v={fl(r['vtan_recomp']):.1f} v_ifWD={fl(r['vtan_alt_recomp']):.1f} d_ifWD={fl(r['d_alt']):.0f}")
# Kepler confirmed_all distance-needed summary for no-dist sample
kd=[r for r in rows if r['sample']=="Kepler8342_nodist"]
mus=sorted(fl(r['mu']) for r in kd if fl(r['mu'])==fl(r['mu']))
if mus:
    print(f"\nKepler8342 (no dist in file): n={len(mus)} mu med={mus[len(mus)//2]:.1f} p99={mus[int(.99*len(mus))]:.1f} max={mus[-1]:.1f}; d needed for 250km/s at mu_p99 = {250/(4.74047*mus[int(.99*len(mus))]/1000):.0f} pc")
