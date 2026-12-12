import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import glob, numpy as np, pandas as pd
# Bright-end candidate list for PFAC grism search: sources.parquet with F158 18-22.5 and all other bands finite,
# restricted to positions covered by >=8 cached grism frames (coverage computed in 40_coverage over cached exposures only).
# usage: 04_select_pfac.py <min_frames> -> spec/objects_cand_pfac.csv (kind=cand)
minf=int(__import__("sys").argv[1]) if len(__import__("sys").argv)>1 else 8
S=pd.read_parquet("work/muse_grism/spec/sources.parquet")
S=S[(S.m_f158>=18.0)&(S.m_f158<=22.5)&np.isfinite(S.m_f106)&np.isfinite(S.m_f129)&np.isfinite(S.m_f184)].copy()
S["cid"]=["pfac_%06d"%i for i in range(len(S))]
S[["cid","ra","dec","m_f106","m_f129","m_f158","m_f184"]].assign(kind="cand").to_csv("work/muse_grism/spec/objects_cand_allbright.csv",index=False)
cached=sorted(glob.glob("work/muse_grism/spec/frames/*_grism.npz"))
exps=[x.split("/")[-1][:-4] for x in cached]
pd.DataFrame(dict(exposure=exps)).to_csv("work/muse_grism/spec/cached_grism_exposures.csv",index=False)
# coverage over cached exposures only: reuse dispersed index subset
d=pd.read_csv("work/transients2/spec/dispersed_index.csv"); d=d[d.exposure.isin(exps)]
d.to_csv("work/muse_grism/spec/dispersed_index_cached.csv",index=False)
print("bright sources",len(S),"cached grism det-exposures",len(exps))
print("run: python code/muse_grism/40_coverage.py (with dispersed_index_cached) then keep cid with >=%d frames"%minf)
