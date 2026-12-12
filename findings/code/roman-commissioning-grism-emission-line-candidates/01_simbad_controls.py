import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import requests, csv, urllib.parse, time
H={"User-Agent":"astro-catalog-client/1.0"}
def tap(q):
    url="https://simbad.harvard.edu/simbad/sim-tap/sync?"+urllib.parse.urlencode({"request":"doQuery","lang":"ADQL","query":q,"format":"csv"})
    r=requests.get(url,headers=H,timeout=120); print("status",r.status_code, r.url[:120]); 
    if r.status_code!=200: print(r.text[:500]); return []
    lines=r.text.strip().splitlines()
    if len(lines)<2: return []
    import io
    return list(csv.DictReader(io.StringIO(r.text)))
# must-return control: NGC 6543 Cat's Eye PN
ctrl=tap("SELECT main_id, ra, dec, otype FROM basic WHERE main_id='NGC 6543'")
print("CONTROL NGC6543:",ctrl)
# field centres (from transients2 dispersed_index unique pointings, summarised)
fields=[
 ("1012/1015 DracoW",268.9,65.2),
 ("1048 DracoE",272.0,65.5),
 ("1042 DracoS",268.2,64.7),
 ("1033 PFAC/Draco",269.0,65.3),
 ("1088/1084 PFAC",264.3,73.05),
 ("1089 NGC1433",138.27,-69.64),
 ("1028 LMCnw",80.39,-69.65),
 ("1047 LMC?",80.28,-69.47),
 ("1047b",73.02,-67.27),
 ("1014/1017 south13",14.3,-70.4),
 ("1019 south177",177.6,-62.0),
 ("1061 field",52.8,-52.5),
 ("1013 NEPa",139.5,81.9),
 ("1013 Cygnus?",204.8,70.4),
]
# otypes in SIMBAD: PN = planetary nebula, HII = HII region, WR = Wolf-Rayet, AGN/QSO broad. Use otype LIKE patterns via 'otype' exact in basic? SIMBAD basic otype is hierarchical code.
rows=[]
for name,ra,dec in fields:
    # cone 0.6 deg, types of interest; also any bright emission objects will be filtered later
    q=f"""SELECT TOP 500 main_id, ra, dec, otype FROM basic
    WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.6))
    AND otype IN ('PN','HII','WR','Be*','Em*','QSO','Sy1','Sy2','LIN','Seyfert')"""
    try:
        res=tap(q); print(name, len(res))
        for r in res: print(" ",r); rows.append({"field":name,**r})
    except Exception as e: print(name,"FAIL",e)
    time.sleep(0.5)
with open("work/muse_grism/simbad_controls.csv","w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=["field","main_id","ra","dec","otype"])
    w.writeheader()
    for r in rows: w.writerow({k:r.get(k,"") for k in w.fieldnames})
print("total",len(rows))
