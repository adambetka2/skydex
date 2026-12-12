import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import sys, pandas as pd
# usage: 04b_filter_cov.py <objects.csv> <coverage.csv> <min_frames> <out_objects.csv> <out_coverage.csv>
O=pd.read_csv(sys.argv[1]); C=pd.read_csv(sys.argv[2]); n=int(sys.argv[3])
cnt=C[C.element=="GRISM"].groupby("cid").size(); keep=cnt[cnt>=n].index
O[O.cid.isin(keep)].to_csv(sys.argv[4],index=False); C[C.cid.isin(keep)].to_csv(sys.argv[5],index=False)
print("kept",len(keep),"of",len(O),"with >=%d grism frames"%n)
