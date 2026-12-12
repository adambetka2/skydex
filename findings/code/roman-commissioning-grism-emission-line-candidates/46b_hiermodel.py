import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
import glob, json, numpy as np, pandas as pd
# Hierarchical geometry model (2026-12-12, after diagnosis in 12_diag_a/13_local_test/14_hier_test):
# global robust surface in (u,v) per detector (kind chosen per quantity by LOO per-exposure-offset MAD among x/lin/deg2)
# + per-exposure median-residual offset for a and t_ref (from that exposure's tightened clean stars, >=4 required).
# b,k,sig,logK: pooled deg1 surfaces (as in 46_fieldmodel). Usable (grism): n>=40 tightened stars, LOO MAD a<=8, t_ref<=8, sig_centre<=3.2, k in [0.9,1.2].
W="work/muse_grism/spec/"
def design(u,v,kind):
    if kind=="const": return np.ones_like(u)[:,None]
    if kind=="x": return np.c_[np.ones_like(u),u]
    if kind=="lin": return np.c_[np.ones_like(u),u,v]
    return np.c_[np.ones_like(u),u,v,u*u,u*v,v*v]
def robustfit(A,y):
    ok=np.isfinite(y); c=np.zeros(A.shape[1]); r=y.copy()
    for it in range(5):
        if ok.sum()<A.shape[1]+3: break
        c,*_=np.linalg.lstsq(A[ok],y[ok],rcond=None); r=y-A@c; sd=1.4826*np.median(np.abs(r[ok]-np.median(r[ok]))); ok=np.isfinite(y)&(np.abs(r)<3*max(sd,1e-6))
    return c,ok,r
def loo_mad(g,y,A,c,ok,r):
    res=[]
    for exp,idx in g.groupby("exposure").groups.items():
        idx=np.array(list(idx)); o=ok[idx]
        if o.sum()<5: continue
        for j in idx:
            others=r[idx][o]; others=others[others!=r[j]] if (others!=r[j]).sum()>=4 else others
            res.append(y[j]-(A[j]@c+np.median(others)))
    res=np.array(res); return float(1.4826*np.median(np.abs(res-np.median(res)))) if len(res)>10 else np.inf, len(res)
G=pd.concat([pd.read_csv(f) for f in glob.glob(W+"geom/*.csv")],ignore_index=True)
G=G[(G.clean)&(G.m_f158<20.0)&(G.wrms<0.20)&(G.scat<0.5)].copy()
G["det"]=G.exposure.str.extract(r"_wfi(\d\d)_")[0].astype(int); G["el"]=G.exposure.str.split("_").str[-1].str.upper(); G["prog"]=G.exposure.str[1:6].astype(int); G["logK"]=np.log(G.K.clip(lower=1e-9))
out={}; rows=[]
for (el,prog,det),g in G.groupby(["el","prog","det"]):
    g=g.reset_index(drop=True); u=(g.x0.values-2044)/2044; v=(g.y0.values-2044)/2044; m=dict(kind={})
    stats={}
    for name in ("a","t_ref"):
        y=g[name].values; best=None
        for kind in ("x","lin","deg2"):
            A=design(u,v,kind); c,ok,r=robustfit(A,y); mad,nn=loo_mad(g,y,A,c,ok,r)
            if best is None or mad<best[0]: best=(mad,kind,c,ok,r,nn)
        mad,kind,c,ok,r,nn=best; m[name]=dict(coef=[float(x) for x in c],kind=kind); stats[name]=(mad,float(np.sqrt(np.mean(r[ok]**2))),int(ok.sum()))
        # per-exposure offsets (median residual of ok stars, >=4)
        offs={}
        for exp,idx in g.groupby("exposure").groups.items():
            idx=np.array(list(idx)); o=ok[idx]
            if o.sum()>=4: offs[exp]=float(np.median(r[idx][o]))
        m[name+"_off"]=offs
    for name in ("b","k","sig","logK"):
        A=design(u,v,"lin"); c,ok,r=robustfit(A,g[name].values); m[name]=dict(coef=[float(x) for x in c],kind="lin")
    kcen=m["k"]["coef"][0]; sigcen=m["sig"]["coef"][0]
    usable = bool(len(g)>=40 and stats["a"][0]<=8 and stats["t_ref"][0]<=8 and sigcen<=3.2 and 0.9<=kcen<=1.2)
    m["usable"]=usable; m["n_stars"]=int(len(g))
    key="%s_%d_%02d"%(el,prog,det); out[key]=m
    rows.append(dict(element=el,program=prog,detector=det,n=len(g),a_kind=m["a"]["kind"],a_loo_mad=round(stats["a"][0],2),a_rms=round(stats["a"][1],2),t_kind=m["t_ref"]["kind"],t_loo_mad=round(stats["t_ref"][0],2),t_rms=round(stats["t_ref"][1],2),k_centre=round(kcen,4),sig_centre=round(sigcen,2),n_exp=len(m["a_off"]),usable=usable))
    print(key,"n",len(g),"a",m["a"]["kind"],"mad %.2f"%stats["a"][0],"t",m["t_ref"]["kind"],"mad %.2f"%stats["t_ref"][0],"usable",usable,flush=True)
json.dump(out,open(W+"hiermodel.json","w"),indent=1)
R=pd.DataFrame(rows); R.to_csv(W+"hiermodel_summary.csv",index=False); print(R.to_string(index=False))
