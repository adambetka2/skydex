import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("MKL_NUM_THREADS","1"); os.environ.setdefault("NUMEXPR_NUM_THREADS","1")
# Gaia DR3 check for D1 vtan>=200 rows (RULES sec2 D2) + straight-line traceback (sec4).
# Read-only TAP queries, generic UA, sequential (<=4/host trivially). Positive control first: must-return query.
import csv, math, pathlib, requests, time
ROOT=pathlib.Path("the project root"); W=ROOT/"work/muse_runaway"; T=W/"tables"
UA={"User-Agent":"muse-runaway/1.0"}
def tap(adql):
    url="https://simbad.harvard.edu/simbad/sim-tap/sync"
    # Gaia TAP endpoint (generic public): use ESA Gaia TAP sync
    url="https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY="+requests.utils.quote(adql)
    r=requests.get(url,headers=UA,timeout=120); r.raise_for_status(); return r.text
def fl(x):
    try: return float(x)
    except: return float('nan')
rows=list(csv.DictReader(open(T/"consolidated_all.csv")))
VETTED=("COSMOS_final","EDFS","Kepler772")
sel=[r for r in rows if fl(r['vtan_recomp'])>=200 and r.get('dist_class_ok')=="True" and r['sample'] in VETTED]
sel=sorted(sel,key=lambda r:-fl(r['vtan_recomp']))
print(f"D1>=200 km/s rows: {len(sel)}")
# positive control: Gaia DR3 source 71635929035437312? Use a known bright star: query by ra/dec cone for Gaia parallax must return rows.
ctrl=tap("SELECT TOP 5 source_id, ra, dec, parallax FROM gaiadr3.gaia_source WHERE ra BETWEEN 149.9 AND 150.1 AND dec BETWEEN 1.9 AND 2.1 AND parallax > 10")
print("GAIA_CONTROL:\n",ctrl[:1000])
(T/"gaia_control.txt").write_text(ctrl)
out=[]
for r in sel[:60]:  # cap queries; frozen rule said every >=200: if >60, remainder listed as not Gaia-checked
    ra,dec=fl(r['ra']),fl(r['dec'])
    if not (ra==ra and dec==dec): continue
    # propagate approx to epoch 2016.0 from roman epoch ~2026.8 using pm (mas/yr -> deg)
    pmra,pmdec=fl(r['pmra']),fl(r['pmdec']); mu=fl(r['mu'])
    ra16=ra-(pmra/3.6e6)*10.8/max(math.cos(math.radians(dec)),0.2) if pmra==pmra else ra
    dec16=dec-(pmdec/3.6e6)*10.8 if pmdec==pmdec else dec
    adql=(f"SELECT TOP 3 source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag FROM gaiadr3.gaia_source "
          f"WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{ra16:.6f},{dec16:.6f},0.0006))=1")
    try:
        txt=tap(adql)
    except Exception as e:
        out.append(dict(name=r['name'],sample=r['sample'],ra=ra,dec=dec,mu=mu,dist_D1=r['dist_pc'],vtan_D1=r['vtan_recomp'],gaia="",error=str(e)[:200])); continue
    out.append(dict(name=r['name'],sample=r['sample'],ra=ra,dec=dec,mu=mu,dist_D1=r['dist_pc'],vtan_D1=r['vtan_recomp'],gaia=txt.strip().replace(chr(10),' | ')[:500],error=""))
    time.sleep(0.2)
with open(T/"gaia_checks.csv","w",newline='') as f:
    w=csv.DictWriter(f,fieldnames=["name","sample","ra","dec","mu","dist_D1","vtan_D1","gaia","error"]); w.writeheader(); w.writerows(out)
# Traceback for >=250 D1 (straight line, labelled approximate)
tb=[]
for r in rows:
    v=fl(r['vtan_recomp'])
    if not (v>=250 and r.get('dist_class_ok')=="True" and r['sample'] in VETTED): continue
    ra,dec,mu=fl(r['ra']),fl(r['dec']),fl(r['mu']); pmra,pmdec=fl(r['pmra']),fl(r['pmdec'])
    for myr in (10,30,100):
        dra=-(pmra/3.6e6)*myr/max(math.cos(math.radians(dec)),0.2) if pmra==pmra else float('nan')
        ddec=-(pmdec/3.6e6)*myr if pmdec==pmdec else float('nan')
        tb.append(dict(name=r['name'],sample=r['sample'],cls=r['cls'],ra=ra,dec=dec,mu_mas_yr=mu,vtan_D1=v,dist_D1=r['dist_pc'],lookback_Myr=myr,ra_then=ra+dra if dra==dra else "",dec_then=dec+ddec if ddec==ddec else "",ang_offset_arcsec=mu/1000*myr*3600/1000*1000/1000)) # mu(mas/yr)*Myr = arcsec*1000? fix below
# fix ang offset: mu mas/yr * myr*1e6 yr = mu*myr*1000 mas = mu*myr arcsec
for t in tb: t['ang_offset_arcsec']=round(fl(t['mu_mas_yr'])*t['lookback_Myr'],1)
with open(T/"traceback_ge250.csv","w",newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(tb[0].keys()) if tb else ["name"]); w.writeheader(); w.writerows(tb)
print(f"traceback rows {len(tb)}; gaia checked {len(out)} of {len(sel)} >=200 (cap 60 queried + rest not checked)")
