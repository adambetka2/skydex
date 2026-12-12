import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import glob, numpy as np, pandas as pd
# Apply frozen RULES S4 cuts to candidate search table + report control counts (S5). No new cuts.
cand=pd.read_csv("work/muse_grism/candidates_pfac.csv")
stk=pd.concat([pd.read_csv(f) for f in glob.glob("work/muse_grism/spec/stack_GRISM_cand*.csv")],ignore_index=True)
m=cand.merge(stk[["cid","fnu_ratio_med","fnu_ratio_blue","fnu_ratio_red","sigma_med_1e17","blank_sn_sd","blank_n_gt4","blank_n"]],on="cid",how="left")
def passes(d):
    return d[(d.max_sn>=6.0)&(d.cmag_at>21.0)&(d.fnu_ratio_med>=0.6)&(d.fnu_ratio_med<=1.7)&(d.h1_sn>=2.5)&(d.h2_sn>=2.5)&(d.n_frames>=8)&(d.max_sn>d.blank_max_max)]
P=passes(m); P.to_csv("work/muse_grism/candidates_pass.csv",index=False)
print("candidate sample stacked:",len(m)," pass S4:",len(P))
print(P.sort_values("max_sn",ascending=False).to_string(index=False) if len(P) else "none")
print("anti-line (min_sn<=-6):",int((m.min_sn<=-6).sum()),"of",len(m))
print("max_sn>=6 (before other cuts):",int((m.max_sn>=6).sum()))
for name,cond in [("cmag>21",m.cmag_at>21),("fnu in [0.6,1.7]",(m.fnu_ratio_med>=0.6)&(m.fnu_ratio_med<=1.7)),("h1&h2>=2.5",(m.h1_sn>=2.5)&(m.h2_sn>=2.5)),("max>blankmax",m.max_sn>m.blank_max_max),("n>=8",m.n_frames>=8)]:
    print(" among max_sn>=6 fail",name,":",int(((m.max_sn>=6)&~cond).sum()))
# controls at same cuts (from control_clean_check + stack csv)
ctrl=pd.read_csv("work/muse_grism/spec/stack_GRISM_desigal_vstar_gal_tdwarf_target.csv")
cc=pd.read_csv("work/muse_grism/control_clean_check.csv") if os.path.exists("work/muse_grism/control_clean_check.csv") else None
if cc is not None:
    mm=cc.merge(ctrl[["cid","fnu_ratio_med"]],on="cid",how="left")
    mm=mm.rename(columns={"cmag":"cmag_at","h1":"h1_sn","h2":"h2_sn","lam":"lam_max"})
    # blank_max_max not in cc; recompute pass without it, reported separately
    p2=mm[(mm.max_sn>=6)&(mm.cmag_at>21)&(mm.fnu_ratio_med>=0.6)&(mm.fnu_ratio_med<=1.7)&(mm.h1_sn>=2.5)&(mm.h2_sn>=2.5)&(mm.n>=8)]
    print("controls passing S4-minus-blankmax:",len(p2)); print(p2.sort_values("max_sn",ascending=False).to_string(index=False))
    print("controls anti-line min_sn<=-6: n/a (cc lacks min); from control_eval:", int((pd.read_csv('work/muse_grism/control_eval.csv').min_sn<=-6).sum()) if os.path.exists('work/muse_grism/control_eval.csv') else 'na')
m.to_csv("work/muse_grism/candidates_all_merged.csv",index=False)
