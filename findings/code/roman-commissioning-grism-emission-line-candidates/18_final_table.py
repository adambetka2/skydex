import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import glob, numpy as np, pandas as pd
P=pd.read_csv("work/muse_grism/candidates_pass.csv")
N=pd.read_csv("work/muse_grism/passers_novelty.csv").set_index("cid")
X=pd.read_csv("work/muse_grism/pixel_check.csv").set_index("cid")
rows=[]
for r in P.itertuples():
    # dates from ext files
    starts=[]
    for f in glob.glob("work/muse_grism/spec/ext/GRISM/%s__*.npz"%r.cid):
        z=np.load(f,allow_pickle=False); starts.append(str(z["start"])[:10])
    rows.append(dict(cid=r.cid,ra=r.ra,dec=r.dec,m_f158=r.m_f158,n_frames=r.n_frames,lam_nm=r.lam_max,line_flux_1e17=r.line_flux_1e17,max_sn=r.max_sn,
                     sigma_1e17=r.sigma_1e17_at,h1_sn=r.h1_sn,h2_sn=r.h2_sn,cmag=r.cmag_at,fnu_ratio=r.fnu_ratio_med,r50_arcsec=float(N.loc[r.cid,"r50"]) if r.cid in N.index else np.nan,
                     simbad=(str(N.loc[r.cid,"simbad"]) if (r.cid in N.index and isinstance(N.loc[r.cid,"simbad"],str)) else ""),cross_center_px=float(str(X.loc[r.cid,"peak_cross_txt"]).split("=")[1]) if r.cid in X.index else np.nan,
                     dates=";".join(sorted(set(starts)))))
R=pd.DataFrame(rows)
def verdict(r):
    if abs(r.cross_center_px)>=15: return "REJECT pixel: peak at cross offset %.0f px (neighbour trace)"%r.cross_center_px
    if isinstance(r.simbad,str) and r.simbad.strip(): return "KNOWN in SIMBAD (%s) - control, not new"%r.simbad
    if r.cid=="pfac_011820": return "control-sample object gal_033351 (not new)"
    if r.cid=="pfac_011833": return "control-sample object vstar_033379 (not new)"
    if r.cid=="pfac_036296": return "Skydex match 3.4 arcsec (roman-pfac-t-dwarf-candidates table) - not new"
    return "pass"
R["verdict"]=R.apply(verdict,axis=1)
R=R.sort_values("max_sn",ascending=False)
R.to_csv("work/muse_grism/final_passers_table.csv",index=False)
print(R.to_string(index=False))
print("\nnew passers:",int((R.verdict=="pass").sum()))
# control full-S4 pass count (incl blank_max_max) recomputed from stacks
print("\ncontrol stacks full-S4:")
ctrl=pd.read_csv("work/muse_grism/spec/stack_GRISM_desigal_vstar_gal_tdwarf_target.csv")
cc=pd.read_csv("work/muse_grism/control_clean_check.csv")
mm=cc.merge(ctrl[["cid","fnu_ratio_med","blank_n_gt4"]],on="cid",how="left")
# blank_max_max per control from eval file
ev=pd.read_csv("work/muse_grism/control_eval.csv")[["cid","blank_max_max","blank_max_med"]]
mm=mm.merge(ev,on="cid",how="left")
p=mm[(mm.max_sn>=6)&(mm.cmag>21)&(mm.fnu_ratio_med>=0.6)&(mm.fnu_ratio_med<=1.7)&(mm.h1>=2.5)&(mm.h2>=2.5)&(mm.n>=8)&(mm.max_sn>mm.blank_max_max)]
print("controls passing FULL S4 (incl blankmax):",len(p)); print(p[["cid","kind","max_sn","lam","blank_max_max"]].to_string(index=False))
