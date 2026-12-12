import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("MKL_NUM_THREADS","1"); os.environ.setdefault("NUMEXPR_NUM_THREADS","1")
# Bow-shock sector test v2 (RULES sec5 as amended A4/A5):
#  EDFS (1062): L3 coadd, brute-force region cells (298), containment per transients/27.
#  Kepler (1087): L2 single-exposure cal via pm footprint_det.csv nearest exp/det (pm 51 method), local download deleted after use.
# Latent test NOT performed -> all results labelled latent=NOT_CHECKED.
import csv, io, math, pathlib, re, requests
import numpy as np
ROOT=pathlib.Path("the project root"); W=ROOT/"work/muse_runaway"; T=W/"tables"; DL=W/"tmp_bow"; DL.mkdir(exist_ok=True)
B="https://stpubdata.s3.amazonaws.com/"; UA={"User-Agent":"muse-runaway/1.0"}
def fl(x):
    try: return float(x)
    except: return float('nan')
def sectors(img,x,y,pa_deg,pixscale=0.11):
    yy,xx=np.indices(img.shape); dx=(xx-x)*pixscale; dy=(y-yy)*pixscale
    r=np.hypot(dx,dy); ang=(np.degrees(np.arctan2(dx,dy)))%360
    bg=np.nanmedian(img[(r>=8)&(r<15)]) if np.any((r>=8)&(r<15)) else np.nan
    vals=[]
    for i in range(8):
        lo=(pa_deg-22.5+i*45)%360
        m=(r>=1.5)&(r<6)&(((ang-lo)%360)<45)
        vals.append(float(np.nanmedian(img[m])-bg) if m.sum()>10 else float('nan'))
    return vals,bg
def measure(img,x,y,pa,ps):
    vals,bg=sectors(np.asarray(img,float),x,y,pa,ps)
    ctrl=[]
    for dxp,dyp in [(300,-200),(-300,250),(450,350),(-450,-300),(200,450),(-200,-450),(500,0),(-500,100)]:
        cx,cy=x+dxp,y+dyp
        if 60<cx<img.shape[1]-60 and 60<cy<img.shape[0]-60:
            cv,_=sectors(np.asarray(img,float),cx,cy,pa,ps); ctrl.append(round(cv[0]-cv[4],5))
    fwd,back=vals[0],vals[4]; scat=float(np.nanstd(vals))
    return dict(bg=round(float(bg),4),fwd=round(fwd,4),back=round(back,4),perp1=round(vals[2],4),perp2=round(vals[6],4),
                sector_scatter=round(scat,4),fwd_minus_back_sigma=round((fwd-back)/scat,2) if scat==scat and scat>0 else "",
                control_fwd_minus_back=";".join(str(c) for c in ctrl),sectors=";".join(f"{v:.4f}" for v in vals))
def edfs_cell(ra,dec):
    prog,filt="1062","f106"; pat=re.compile(r"_(\d{3}[mp]\d{2})x(\d+)y(\d+)_"); cand={}
    for line in open(ROOT/"data/index/keys.tsv"):
        k=line.split("\t")[0]
        if f"/{prog}/L3/" in k and k.endswith("_asn.json") and f"_{filt}_" in k:
            m=pat.search(k)
            if m: cand.setdefault((m.group(1),int(m.group(2)),int(m.group(3))),k)
    def rra(a):
        m=re.match(r"(\d+)([mp])(\d+)",a); return int(m.group(1))+int(m.group(3))/100.0 if m else None
    cand={kk:v for kk,v in cand.items() if rra(kk[0]) is not None and abs(rra(kk[0])-ra)<3}
    best=None
    for kk,k in cand.items():
        try: w=requests.get(B+k,headers=UA,timeout=60).json()["skycell_wcs_info"]
        except Exception: continue
        a0,d0=np.radians(w["ra_center"]),np.radians(w["dec_center"]); a,d=np.radians(ra),np.radians(dec)
        cc=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)
        if cc<0.99: continue
        xi=np.degrees(np.cos(d)*np.sin(a-a0)/cc)*3600; eta=np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/cc)*3600
        half=0.5*w["nx"]*w["pixel_scale"]*3600; worst=1e9
        for sgn in (1,-1):
            t=np.radians(sgn*w["orientat"]); u=xi*np.cos(t)-eta*np.sin(t); v=xi*np.sin(t)+eta*np.cos(t); worst=min(worst,half-max(abs(u),abs(v)))
        if worst>0 and (best is None or worst<best[0]): best=(worst,k,w)
    return best
def main():
    targets=list(csv.DictReader(open(W/"bow_targets.csv"))); results=[]
    import sys
    if len(sys.argv)>1: targets=[t for t in targets if sys.argv[1] in t['name']]
    foot=None
    for t in targets:
        ra,dec,pmra,pmdec=fl(t['ra']),fl(t['dec']),fl(t['pmra']),fl(t['pmdec'])
        pa=(math.degrees(math.atan2(pmra,pmdec)))%360
        try:
            if t.get('prog')=="1062":
                found=edfs_cell(ra,dec)
                if not found: results.append(dict(name=t['name'],status="no L3 cell found (not checked)",pa_deg=round(pa,1))); continue
                _,asnkey,w=found; coadd=asnkey.replace("_asn.json","_coadd.asdf"); dest=DL/"cell.asdf"
                with requests.get(B+coadd,headers=UA,stream=True,timeout=300) as r:
                    r.raise_for_status()
                    with open(dest,'wb') as f:
                        for ch in r.iter_content(1<<20): f.write(ch)
                import asdf
                with asdf.open(dest) as af:
                    R=af["roman"]; img=np.asarray(R.data if hasattr(R,"data") else R["data"],float)
                    ps=w["pixel_scale"]*3600; sgn=0; x=y=None
                    try:
                        px,py=R["meta"]["wcs"].invert(np.array([ra]),np.array([dec]))
                        x,y=float(np.atleast_1d(px)[0]),float(np.atleast_1d(py)[0])
                    except Exception:
                        xi=math.degrees(math.cos(math.radians(dec))*math.sin(math.radians(ra-w["ra_center"])))*3600
                        eta=math.degrees(math.sin(math.radians(dec))*math.cos(math.radians(w["dec_center"]))-math.cos(math.radians(dec))*math.sin(math.radians(w["dec_center"]))*math.cos(math.radians(ra-w["ra_center"])))*3600
                        cands=[]
                        for s in (1,-1):
                            th=math.radians(s*w["orientat"]); u=xi*math.cos(th)-eta*math.sin(th); v=xi*math.sin(th)+eta*math.cos(th)
                            xx=img.shape[1]/2+u/ps; yy=img.shape[0]/2-v/ps
                            if 0<xx<img.shape[1] and 0<yy<img.shape[0]: cands.append((float(np.nanmedian(img[int(yy)-3:int(yy)+4,int(xx)-3:int(xx)+4])),xx,yy,s))
                        cands.sort(reverse=True); _,x,y,sgn=cands[0]
                    m=measure(img,x,y,pa,ps)
                    results.append(dict(name=t['name'],status=f"L3coadd {coadd} orient={sgn} latent=NOT_CHECKED",pa_deg=round(pa,1),**m))
                dest.unlink(missing_ok=True)
            elif t.get('prog')=="1087":
                if foot is None: foot=list(csv.DictReader(open(ROOT/"work/pm/kepler1087/footprint_det.csv")))
                best=None
                for r in foot:
                    cra=np.mean([fl(r[f"ra{i}"]) for i in (1,2,3,4)]); cdec=np.mean([fl(r[f"dec{i}"]) for i in (1,2,3,4)])
                    d=math.hypot((cra-ra)*math.cos(math.radians(dec)),cdec-dec)
                    if best is None or d<best[0]: best=(d,r)
                _,fr=best; key=f"roman/public/1087/L2/{fr['exp']}_wfi{int(fr['det']):02d}_f146_cal.asdf"
                dest=DL/"cal.asdf"
                with requests.get(B+key,headers=UA,stream=True,timeout=900) as r:
                    r.raise_for_status()
                    with open(dest,'wb') as f:
                        for ch in r.iter_content(1<<20): f.write(ch)
                import asdf
                with asdf.open(dest) as af:
                    R=af["roman"]; img=np.asarray(R["data"],float)
                    px,py=R["meta"]["wcs"].invert(np.array([ra]),np.array([dec]))
                    x,y=float(np.atleast_1d(px)[0]),float(np.atleast_1d(py)[0])
                    m=measure(img,x,y,pa,0.11)
                    results.append(dict(name=t['name'],status=f"L2cal {fr['exp']} det{fr['det']} xy=({x:.0f},{y:.0f}) latent=NOT_CHECKED",pa_deg=round(pa,1),**m))
                dest.unlink(missing_ok=True)
            else:
                results.append(dict(name=t['name'],status=f"prog {t.get('prog')} not implemented in v2 (not checked)",pa_deg=round(pa,1)))
        except Exception as e:
            results.append(dict(name=t['name'],status=f"FAILED {type(e).__name__}: {str(e)[:200]}",pa_deg=round(pa,1)))
    with open(T/"bowshock.csv","w",newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(results[0].keys())); w.writeheader(); w.writerows(results)
    for r in results: print(r)
if __name__=="__main__": main()
