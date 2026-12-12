import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("MKL_NUM_THREADS","1"); os.environ.setdefault("NUMEXPR_NUM_THREADS","1")
# Bow-shock sector test (RULES sec5) on Roman L3 coadds for top candidates listed in work/muse_runaway/bow_targets.csv
# (name,ra,dec,pmra,pmdec,prog,filt). Uses 27_skycell_coverage logic inline: fetch asn.json skycell_wcs_info for ref prog,
# find containing cell, download that cell's coadd.asdf (deleted after use), sector photometry with controls.
# Latent check: NOT performed by this script -> results labelled single-visit latent-not-checked per RULES sec5.
import csv, json, math, pathlib, re, requests, sys
import numpy as np
ROOT=pathlib.Path("the project root"); W=ROOT/"work/muse_runaway"; T=W/"tables"; DL=W/"tmp_bow"; DL.mkdir(exist_ok=True)
B="https://stpubdata.s3.amazonaws.com/"; UA={"User-Agent":"muse-runaway/1.0"}
def fl(x):
    try: return float(x)
    except: return float('nan')
def keys_for(prog):
    out=[]
    for line in open(ROOT/"data/index/keys.tsv"):
        parts=line.rstrip("\n").split("\t")
        if len(parts)>=1 and f"/{prog}/L3/" in parts[0] and parts[0].endswith("_asn.json"): out.append(parts[0])
    return out
def find_cell(ra,dec,prog,filt):
    pat=re.compile(r"_(\d{3}[mp]\d{2})x(\d+)y(\d+)_")
    cand={}
    for k in keys_for(prog):
        if filt and f"_{filt}_" not in k: continue
        m=pat.search(k)
        if m: cand.setdefault((m.group(1),int(m.group(2)),int(m.group(3))),k)
    # Predict-and-verify (code/transients/27_skycell_coverage.py method): sky cells are ~220 arcsec
    # (44k cells in prog 1087), so fetching all asn files is too slow. Fit centre vs (region,x,y) from a
    # few sample cells in the candidate's region, predict neighbouring cells, verify containment exactly.
    def region_ra(a):
        # region prefix encodes (RA deg, Dec sign+deg), e.g. 057m50 = RA~57, Dec~-50; 284p42 = RA~284, Dec~+42
        m=re.match(r"(\d+)([mp])(\d+)",a)
        if not m: return None
        return int(m.group(1))+int(m.group(3))/100.0
    regions=sorted({kk[0] for kk in cand if region_ra(kk[0]) is not None and abs(region_ra(kk[0])-ra)<3})
    def getw(k):
        try: return requests.get(B+k,headers=UA,timeout=60).json()["skycell_wcs_info"]
        except Exception: return None
    allw={}
    for reg in regions:
        cells=[kk for kk in cand if kk[0]==reg]
        xs=[kk[1] for kk in cells]; ys=[kk[2] for kk in cells]
        # sample up to 8 cells spanning x/y extremes
        sample=[]
        for kk in cells:
            if kk[1] in (min(xs),max(xs)) or kk[2] in (min(ys),max(ys)): sample.append(kk)
        sample=sample[:10]
        pts=[]
        for kk in sample:
            w=getw(cand[kk])
            if w: pts.append((kk,w)); allw[f"{kk[0]}|{kk[1]}|{kk[2]}"]=w
        if len(pts)<3: continue
        # linear fit ra_center, dec_center vs x,y (least squares via normal equations on centred vars)
        X=np.array([[1,p[0][1],p[0][2]] for p in pts],float); Yra=np.array([p[1]["ra_center"] for p in pts]); Ydec=np.array([p[1]["dec_center"] for p in pts])
        try:
            cra,*_=np.linalg.lstsq(X,Yra,rcond=None); cdec,*_=np.linalg.lstsq(X,Ydec,rcond=None)
        except Exception: continue
        # invert: find (x,y) predicting (ra,dec) using cra/cdec rows
        M=np.array([[cra[1],cra[2]],[cdec[1],cdec[2]]]); rhs=np.array([ra-cra[0],dec-cdec[0]])
        try: xy=np.linalg.solve(M,rhs)
        except Exception: continue
        for dx in (-2,-1,0,1,2):
            for dy in (-2,-1,0,1,2):
                kk=(reg,int(round(xy[0]))+dx,int(round(xy[1]))+dy)
                if kk in cand and f"{kk[0]}|{kk[1]}|{kk[2]}" not in allw:
                    w=getw(cand[kk])
                    if w: allw[f"{kk[0]}|{kk[1]}|{kk[2]}"]=w
    best=None
    for kk,w in allw.items():
        a,b,cc=kk.split("|"); k=cand.get((a,int(b),int(cc)))
        if k is None: continue
        a0,d0=np.radians(w["ra_center"]),np.radians(w["dec_center"]); a,d=np.radians(ra),np.radians(dec)
        cc=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)
        if cc<0.99: continue
        xi=np.degrees(np.cos(d)*np.sin(a-a0)/cc)*3600; eta=np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/cc)*3600
        half=0.5*w["nx"]*w["pixel_scale"]*3600
        worst=1e9
        for sgn in (1,-1):
            t=np.radians(sgn*w["orientat"]); u=xi*np.cos(t)-eta*np.sin(t); v=xi*np.sin(t)+eta*np.cos(t); worst=min(worst,half-max(abs(u),abs(v)))
        if worst>0 and (best is None or worst<best[0]): best=(worst,k,w)
    return best
def sectors(img,x,y,pa_deg,pixscale=0.11):
    # img 2d; returns median per 45deg sector in annulus 1.5-6 arcsec, bg annulus 8-15
    yy,xx=np.indices(img.shape); dx=(xx-x)*pixscale; dy=(y-yy)*pixscale  # dy up = north approx (image y down)
    r=np.hypot(dx,dy); ang=(np.degrees(np.arctan2(dx,dy)))%360  # 0=N, clockwise E
    bg=np.median(img[(r>=8)&(r<15)])
    vals=[]
    for i in range(8):
        lo=(pa_deg-22.5+i*45)%360; hi=lo+45
        m=(r>=1.5)&(r<6)&(((ang-lo)%360)<45)
        vals.append(float(np.median(img[m])-bg) if m.sum()>10 else float('nan'))
    return vals,bg
def main():
    targets=list(csv.DictReader(open(W/"bow_targets.csv")))
    results=[]
    for t in targets:
        ra,dec,pmra,pmdec=fl(t['ra']),fl(t['dec']),fl(t['pmra']),fl(t['pmdec'])
        prog=t.get('prog','1049'); filt=t.get('filt','f158')
        pa=(math.degrees(math.atan2(pmra,pmdec)))%360 if (pmra==pmra and pmdec==pmdec) else 0
        found=find_cell(ra,dec,prog,filt)
        if not found:
            results.append(dict(name=t['name'],status="no L3 cell found (not checked)",pa_deg=round(pa,1))); continue
        _,asnkey,w=found
        coadd=asnkey.replace("_asn.json","_coadd.asdf")
        dest=DL/"cell.asdf"
        with requests.get(B+coadd,headers=UA,stream=True,timeout=300) as r:
            r.raise_for_status()
            with open(dest,'wb') as f:
                for ch in r.iter_content(1<<20): f.write(ch)
        try:
            import asdf
            with asdf.open(dest) as af:
                tree=af.tree
                # L3 coadd structure varies; dump keys for provenance and try common paths
                keys=list(tree.keys())
                img=None
                def dig(d,depth=0):
                    if depth>6: return None
                    if isinstance(d,np.ndarray) and d.ndim==2 and d.size>10000: return d
                    if hasattr(d,"data") and isinstance(getattr(d,"data"),np.ndarray) and d.data.ndim==2: return d.data
                    if isinstance(d,dict):
                        for v in d.values():
                            z=dig(v,depth+1)
                            if z is not None: return z
                    return None
                img=None
                for path in ("roman/data","roman"):
                    try:
                        o=af[path]; img=o.data if hasattr(o,"data") else dig(o)
                        if img is not None: break
                    except Exception: pass
                if img is None: img=dig(tree)
                if img is None: raise RuntimeError(f"no 2d array keys={keys}")
                wcsinfo=w
                # pixel pos from skycell_wcs_info (x0/y0 origin convention of 27_ script is projection-based; use gwcs if present else tangent approx)
                # Tangent approx: offset arcsec / pixel_scale from centre, rotated by orientat (best of two signs recorded)
                a0,d0=wcsinfo["ra_center"],wcsinfo["dec_center"]
                xi=math.degrees(math.cos(math.radians(dec))*math.sin(math.radians(ra-a0)))*3600
                eta=math.degrees(math.sin(math.radians(dec))*math.cos(math.radians(d0))-math.cos(math.radians(dec))*math.sin(math.radians(d0))*math.cos(math.radians(ra-a0)))*3600
                ps=wcsinfo["pixel_scale"]*3600
                # try both orientations; choose the one landing on a bright pixel (star should be there)
                cands=[]
                for sgn in (1,-1):
                    th=math.radians(sgn*wcsinfo["orientat"]); u=xi*math.cos(th)-eta*math.sin(th); v=xi*math.sin(th)+eta*math.cos(th)
                    x=img.shape[1]/2+u/ps; y=img.shape[0]/2-v/ps
                    if 0<x<img.shape[1] and 0<y<img.shape[0]: cands.append((float(np.median(img[int(y)-3:int(y)+4,int(x)-3:int(x)+4])),x,y,sgn))
                if not cands: raise RuntimeError("star outside image under both orientations")
                cands.sort(reverse=True); _,x,y,sgn=cands[0]
                vals,bg=sectors(np.asarray(img,float),x,y,pa,ps)
                # control positions: deterministic offsets in same cutout, same PA (RULES sec5 negative controls)
                ctrl=[]
                for dxp,dyp in [(300,-200),(-300,250),(450,350),(-450,-300),(200,450),(-200,-450),(500,0),(-500,100)]:
                    cx,cy=x+dxp,y+dyp
                    if 60<cx<img.shape[1]-60 and 60<cy<img.shape[0]-60:
                        cv,_=sectors(np.asarray(img,float),cx,cy,pa,ps); ctrl.append(round(cv[0]-cv[4],5))
                fwd=vals[0]; back=vals[4]; perp=[vals[2],vals[6]]
                scat=float(np.nanstd(vals)) if len(vals)>2 else float('nan')
                results.append(dict(name=t['name'],status=f"L3 {coadd} orient_sign={sgn} latent=NOT_CHECKED(single-visit)",pa_deg=round(pa,1),bg=round(bg,4),fwd=round(fwd,4),back=round(back,4),perp1=round(perp[0],4),perp2=round(perp[1],4),sector_scatter=round(scat,4),fwd_minus_back_sigma=round((fwd-back)/scat,2) if scat==scat and scat>0 else "",control_fwd_minus_back=";".join(str(c) for c in ctrl),sectors=";".join(f"{v:.4f}" for v in vals)))
        except Exception as e:
            results.append(dict(name=t['name'],status=f"FAILED {type(e).__name__}: {e}",pa_deg=round(pa,1)))
        finally:
            try: dest.unlink()
            except: pass
    with open(T/"bowshock.csv","w",newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(results[0].keys()) if results else ["name"]); w.writeheader(); w.writerows(results)
    for r in results: print(r)
if __name__=="__main__": main()
