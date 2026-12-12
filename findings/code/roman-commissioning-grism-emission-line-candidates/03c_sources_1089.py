import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import io, numpy as np, pandas as pd, requests, pyarrow.parquet as pq
# Sources for 1089 NGC1433 field from the single F158 imaging exposure of the grism visit (bucket L4, per-detector cats).
EXP="r0108905039001001001_0001"; B="https://stpubdata.s3.amazonaws.com/roman/public/1089/L4/"
S=requests.Session(); S.headers["User-Agent"]="astro-catalog-client/1.0"; parts=[]
for det in range(1,19):
    k="%s_wfi%02d_f158_cat.parquet"%(EXP,det)
    r=S.get(B+k,headers=S.headers,timeout=300); print(k,r.status_code,len(r.content))
    if r.status_code==200: parts.append(pq.read_table(io.BytesIO(r.content)).to_pandas())
C=pd.concat(parts,ignore_index=True); print("rows",len(C))
C=C[np.isfinite(C.ra_psf.values)&np.isfinite(C.dec_psf.values)].reset_index(drop=True)
f=C.psf_flux.values; mag=31.4-2.5*np.log10(np.where(f>0,f,np.nan))
out=pd.DataFrame(dict(ra=C.ra_psf.values,dec=C.dec_psf.values,m_f106=np.nan,m_f129=np.nan,m_f158=mag,m_f184=np.nan,r50_f158=np.nan))
ext=C.is_extended.values if "is_extended" in C else np.zeros(len(C),bool)
out["star"]=(~ext)&(out.m_f158>16.5)&(out.m_f158<20.5)
if "psf_flags" in C: out["star"]&=((C.psf_flags.fillna(1).values==0))
out=out[out.m_f158<24.5].reset_index(drop=True)
out.to_parquet("work/muse_grism/spec/sources_1089.parquet",index=False)
print("sources",len(out),"stars",int(out.star.sum()),"ra %.2f..%.2f dec %.2f..%.2f"%(out.ra.min(),out.ra.max(),out.dec.min(),out.dec.max()))
