import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
# Copy (adapted output dir) of code/highz/01_fetch_l3cat.py logic, for extension
# programs not in the highz cache (e.g. 1061 Abell 3128 positive control).
# usage: 07_fetch_l3cat.py <prog> [nthreads<=4]
import sys, io, re, collections, warnings, numpy as np, pandas as pd, requests
import pyarrow as pa, pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
warnings.simplefilter("ignore"); pa.set_cpu_count(1); pa.set_io_thread_count(1)
prog=sys.argv[1]; nth=min(int(sys.argv[2]) if len(sys.argv)>2 else 2,4)
B="https://stpubdata.s3.amazonaws.com/"; UA={"User-Agent":"sky-research-client/1.0 (public-data research; read-only)"}
F64=["ra","dec"]
F32=["x_centroid","y_centroid","segment_area","semimajor","semiminor","fwhm","ellipticity","kron_radius","nn_distance","det_significance","sharpness","fluxfrac_radius_50","aper01_flux","aper01_flux_err","aper02_flux","aper02_flux_err","aper04_flux","aper04_flux_err","aper08_flux","aper08_flux_err","psf_flux","psf_flux_err","kron_flux","kron_flux_err","psf_gof"]
OTHER=["is_extended","warning_flags","image_flags","psf_flags"]
out=f"work/muse_clusters/catraw/{prog}"; os.makedirs(out,exist_ok=True)
groups=collections.defaultdict(list)
pat=re.compile(r"/r(\d{5})_p_v(\d{14})_(\d{3}[mp]\d{2}x\d+y\d+)_(f\d{3})_cat\.parquet$")
for l in open("data/index/keys.tsv"):
    if not l.startswith("roman/public/%s/L4/r"%prog): continue
    k=l.split("\t")[0]; m=pat.search(k)
    if m: groups[m.group(3)].append((k,m.group(2),m.group(4)))
cells=sorted(groups); print(prog,len(groups),"cells",flush=True)
sess=requests.Session(); sess.headers.update(UA)
def fetch(k):
    for a in range(6):
        try:
            r=sess.get(B+k,timeout=300); r.raise_for_status(); return r.content
        except Exception as e: err=e
    raise err
metarows=[]; mpath=f"{out}/meta_0.csv"
if os.path.exists(mpath): metarows=pd.read_csv(mpath,dtype=str).to_dict("records")
with ThreadPoolExecutor(nth) as ex:
    for ic,cell in enumerate(cells):
        dest=f"{out}/{cell}.parquet"
        if os.path.exists(dest): continue
        items=groups[cell]; raws=list(ex.map(lambda it: fetch(it[0]),items)); parts=[]
        for (k,visit,filt),raw in zip(items,raws):
            t=pq.read_table(io.BytesIO(raw)); md={a.decode():b.decode() for a,b in (t.schema.metadata or {}).items() if a.startswith(b"roman.meta") and len(b)<300}
            names=set(t.schema.names); d={}
            for c in F64: d[c]=t.column(c).to_numpy(zero_copy_only=False).astype("f8")
            for c in F32: d[c]=t.column(c).to_numpy(zero_copy_only=False).astype("f4") if c in names else np.full(t.num_rows,np.nan,"f4")
            for c in OTHER: d[c]=t.column(c).to_numpy(zero_copy_only=False) if c in names else np.zeros(t.num_rows,"i4")
            d=pd.DataFrame(d); d["visit"]=visit; d["filt"]=filt; parts.append(d)
            metarows.append(dict(cell=cell,visit=visit,filt=filt,nsrc=t.num_rows,exptime=md.get("roman.meta.coadd_info.exposure_time"),t_first=md.get("roman.meta.coadd_info.time_first"),t_last=md.get("roman.meta.coadd_info.time_last"),t_mean=md.get("roman.meta.coadd_info.time_mean"),pointings=md.get("roman.meta.resample.pointings"),ra_ref=md.get("roman.meta.wcsinfo.x_ref"),dec_ref=md.get("roman.meta.wcsinfo.y_ref"),key=k))
        D=pd.concat(parts,ignore_index=True); D["visit"]=D.visit.astype("category"); D["filt"]=D.filt.astype("category")
        D.to_parquet(dest+".tmp",index=False); os.replace(dest+".tmp",dest); pd.DataFrame(metarows).to_csv(mpath,index=False)
        if ic%10==0: print(ic,cell,len(items),len(D),flush=True)
print("done",flush=True)
