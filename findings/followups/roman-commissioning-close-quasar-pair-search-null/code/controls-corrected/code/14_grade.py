"""Grades (rules section 6) and control statistics (section 7) from the output of 07_select.py.
usage: 14_grade.py <seldir> [--minsep 0.15] [--exclude F01,F02] [--dropobj id1,id2] [--extra objects.csv]
--dropobj: objects removed before anything is counted. --extra: csv with pid, filtA for objects that are not in parents.csv
(the galaxy control of the follow-up, ids starting with G; they get the class "G" and enter no grade and no star/faint control).
Writes in <seldir>: parent_companions.csv (every confirmed companion of a parent, with grade), candidates.csv
(grade 1 and 2), rates_matched.csv (parents against S/N-matched controls), chance.csv, g1like_vs_controls.csv,
g1like_field_matched.csv (the same against the controls of the same field), g1like_by_field.csv (per field, before any exclusion: companions passing the grade-1 measurement criteria around
parents and around the controls of the same field).
--exclude (amendment A8): fields left out of the grades, the rates and the control samples; with it the script also
writes g1like_vs_controls_allfields.csv, the same comparison with no field left out."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import *
import sel
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import poisson
os.chdir(ROOT)
seldir = sys.argv[1]
MINSEP = float(sys.argv[sys.argv.index("--minsep") + 1]) if "--minsep" in sys.argv else 0.15
obj = pd.read_parquet(seldir + "/objects.parquet"); C = pd.read_parquet(seldir + "/companions.parquet")
PA = pd.read_csv(WORK + "/parents.csv", low_memory=False).set_index("pid")
fa = PA.filtA.to_dict()
if "--dropobj" in sys.argv:
    _d = set(sys.argv[sys.argv.index("--dropobj") + 1].split(",")); obj = obj[~obj.oid.isin(_d)].copy(); C = C[~C.oid.isin(_d)].copy()
if "--extra" in sys.argv:
    fa.update(pd.read_csv(sys.argv[sys.argv.index("--extra") + 1]).set_index("pid").filtA.to_dict())
fieldA = PA.groupby("field").filtA.agg(lambda s: s.value_counts().index[0]).to_dict()
obj["isA"] = [(fa.get(o) == f) if k == "P" else (fieldA.get(fl) == f) for k, o, f, fl in zip(obj.kind, obj.oid, obj.filt, obj.field)]
obj["cls"] = obj.kind
isP = obj.kind == "P"
obj.loc[isP, "cls"] = ["P_" + PA.tier.get(o, "K") if PA.searched.get(o, True) else "P_C75only" for o in obj.oid[isP]]
obj.loc[isP & ~obj.oid.isin(PA.index), "cls"] = "K"
obj.loc[isP & ~obj.oid.isin(PA.index) & obj.oid.str.startswith("G"), "cls"] = "G"
C = C.merge(obj[["kind", "oid", "filt", "cls", "sn_med", "mag_med", "isA", "ndate", "field"]].rename(columns={"field": "ofield"}), on=["kind", "oid", "filt"], how="left")
EXCL = set(sys.argv[sys.argv.index("--exclude") + 1].split(",")) if "--exclude" in sys.argv else set()
SNF = [20, 30, 50, 70, 100, 150, 300, 600, np.inf]


def g1like_table(o, ca, fn=None, by_field=False):
    """companions passing the grade-1 measurement criteria (confirmed in filter A, seen in filter B, q(A) >= 0.10, |colour difference| <= 0.5 mag,
    separation in range; no parent-catalogue condition): parents against controls matched in filter and S/N (8 bins), or, with by_field,
    against the controls of the same field, filter and S/N class (3 bins: 20-50, 50-150, > 150). Cells with fewer than 10 controls are not
    used, and the parents in them are left out of both the observed and the expected count."""
    out = []
    o = o.copy(); ca = ca.copy()
    if by_field:
        o["b"] = np.digitize(o.sn_med, [20, 50, 150, np.inf]) - 1; ca["b"] = np.digitize(ca.sn_med, [20, 50, 150, np.inf]) - 1; o["fk"] = o.field; ca["fk"] = ca.ofield
    else:
        o["fk"] = "all"; ca["fk"] = "all"
    for cls in ("P_T1", "P_T2", "P_C75only"):
        for a, b_ in [(MINSEP, 0.6), (0.6, 1.2), (1.2, 2.5), (2.5, 5.0), (MINSEP, 5.0)]:
            op = o[o.cls == cls]; oc = o[o.kind.isin(["S", "F"])]
            cc = ca[ca.g1like & (ca.sep >= a) & (ca.sep < b_ + 1e-9)]
            ncell = oc.groupby(["fk", "filt", "b"]).size().to_dict(); kcell = cc[cc.kind.isin(["S", "F"])].groupby(["fk", "filt", "b"]).size().to_dict()
            pcell = cc[cc.cls == cls].groupby(["fk", "filt", "b"]).size().to_dict()
            nexp = 0.0; var = 0.0; nobs = 0; npar = 0
            for key, gp in op.groupby(["fk", "filt", "b"]):
                ncb = ncell.get(key, 0)
                if ncb < 10: continue
                k = kcell.get(key, 0)
                nexp += len(gp) * k / ncb; var += (len(gp) / ncb) ** 2 * k; npar += len(gp)
                nobs += pcell.get(key, 0)
            out.append(dict(cls=cls, sep_lo=a, sep_hi=b_, n_parents=npar, obs_g1like=nobs, exp_from_controls=nexp, exp_err=np.sqrt(var),
                            p_poisson=float(poisson.sf(nobs - 1, nexp)) if nexp > 0 else np.nan))
    T = pd.DataFrame(out)
    if fn: T.to_csv(fn, index=False)
    return T


def prep(obj, C):
    o = obj[obj.isA].copy(); o["b"] = np.digitize(o.sn_med, SNF) - 1; o = o[o.b >= 0]
    ca = C[C.confirmed & C.isA].copy(); ca["b"] = np.digitize(ca.sn_med, SNF) - 1
    ca["g1like"] = ca.twofilter & (ca.q >= 0.10) & (ca.dcol.abs() <= 0.5) & (ca.sep >= MINSEP) & (ca.sep <= 5.0)
    return o, ca


# per field, before any exclusion
o_, ca_ = prep(obj, C); bf = []
for f, g in o_.groupby("field"):
    cf = ca_[(ca_.ofield == f) & ca_.g1like]; r = dict(field=f)
    for cls in ("P_T1", "P_T2", "S", "F"):
        r["n_" + cls] = int((g.cls == cls).sum()); r["g1like_" + cls] = int((cf.cls == cls).sum())
    bf.append(r)
BF = pd.DataFrame(bf); BF["rate_parents"] = (BF.g1like_P_T1 + BF.g1like_P_T2) / (BF.n_P_T1 + BF.n_P_T2).clip(lower=1); BF["rate_controls"] = (BF.g1like_S + BF.g1like_F) / (BF.n_S + BF.n_F).clip(lower=1)
BF["excluded"] = BF.field.isin(EXCL); BF.to_csv(seldir + "/g1like_by_field.csv", index=False)
if EXCL:
    g1like_table(o_, ca_, seldir + "/g1like_vs_controls_allfields.csv"); g1like_table(o_, ca_, seldir + "/g1like_field_matched_allfields.csv", by_field=True)
    print("fields excluded (A8):", sorted(EXCL), " objects removed:", int(obj.field.isin(EXCL).sum()))
    obj = obj[~obj.field.isin(EXCL)].copy(); C = C[~C.ofield.isin(EXCL)].copy()
ch = lambda a: 2 * np.sin(np.radians(a / 3600) / 2)

# ---------------------------------------------------------------- per-parent companions and grades
Cp = C[(C.kind == "P") & C.confirmed & (C.cls != "G")].copy()
# one row per physical companion: prefer the filter-A row; a filter-B row is kept only if no A row lies within 0.08 arcsec
rows = []
for oid, g in Cp.groupby("oid"):
    a = g[g.role == "A"]; b = g[g.role == "B"]
    for r in a.itertuples():
        rows.append(r._asdict())
    for r in b.itertuples():
        if not len(a) or (np.hypot(a.dE - r.dE, a.dN - r.dN) > 0.08).all():
            rows.append(r._asdict())
G = pd.DataFrame(rows)
if len(G):
    G["qA"] = np.where(G.role == "A", G.q, G.q_o)
    G["ra_p"] = G.oid.map(PA.ra); G["dec_p"] = G.oid.map(PA.dec); G["field"] = G.oid.map(PA.field)
    ko = obj[obj.kind == "P"].drop_duplicates("oid").set_index("oid")      # known-pair members that are not parents: position from the cutout table
    for c_, s_ in (("ra_p", "ra"), ("dec_p", "dec"), ("field", "field")):
        G[c_] = G[c_].where(G[c_].notna(), G.oid.map(ko[s_]))
    G["tier"] = G.oid.map(PA.tier); G["cats"] = G.oid.map(PA.cats); G["z"] = G.oid.map(PA.z); G["z_src"] = G.oid.map(PA.z_src); G["searched"] = G.oid.map(PA.searched)
    # measured primary position = catalogue position is good to the identification radius only; companion position from the offset
    G["ra_c"] = G.ra_p + G.dE / 3600 / np.cos(np.radians(G.dec_p)); G["dec_c"] = G.dec_p + G.dN / 3600
    # Gaia test of each component (Gaia positions moved to 2026.85)
    G["gaia1_pmsig"] = np.nan; G["gaia2_pmsig"] = np.nan; G["gaia2_G"] = np.nan; G["gaia1_G"] = np.nan; G["gaia1_ipdfmp"] = np.nan; G["gaia1_ruwe"] = np.nan; G["gaia2_sep"] = np.nan
    for f, g in G.groupby("field"):
        fn = WORK + "/cat/%s_gaia.csv" % f
        if not os.path.exists(fn) or os.path.getsize(fn) < 5: continue
        ga = pd.read_csv(fn); dt = 2026.85 - 2016.0
        gra = ga.RA_ICRS + (ga.pmRA.fillna(0) * dt / 3.6e6) / np.cos(np.radians(ga.DE_ICRS)); gde = ga.DE_ICRS + ga.pmDE.fillna(0) * dt / 3.6e6
        tr = cKDTree(unit(gra.values, gde.values))
        sig = np.fmax(np.hypot(ga.pmRA / ga.e_pmRA, ga.pmDE / ga.e_pmDE).values, (ga.Plx / ga.e_Plx).values)
        # the parent position is the Roman counterpart only to within rid; search Gaia around catalogue position and around the companion
        d1, i1 = tr.query(unit(g.ra_p.values, g.dec_p.values)); d2, i2 = tr.query(unit(g.ra_c.values, g.dec_c.values))
        ok1 = d1 <= ch(0.3); ok2 = (d2 <= ch(0.25)) & (i2 != np.where(ok1, i1, -1))
        G.loc[g.index[ok1], "gaia1_pmsig"] = sig[i1[ok1]]; G.loc[g.index[ok1], "gaia1_G"] = ga.Gmag.values[i1[ok1]]
        G.loc[g.index[ok1], "gaia1_ipdfmp"] = ga.IPDfmp.values[i1[ok1]]; G.loc[g.index[ok1], "gaia1_ruwe"] = ga.RUWE.values[i1[ok1]]
        G.loc[g.index[ok2], "gaia2_pmsig"] = sig[i2[ok2]]; G.loc[g.index[ok2], "gaia2_G"] = ga.Gmag.values[i2[ok2]]; G.loc[g.index[ok2], "gaia2_sep"] = np.degrees(2 * np.arcsin(d2[ok2] / 2)) * 3600
    # known lens / pair catalogues within 3 arcsec of the parent
    K = pd.read_csv(WORK + "/known/known_in_footprint.csv")
    d, i = cKDTree(unit(K.ra.values, K.dec.values)).query(unit(G.ra_p.values, G.dec_p.values)); okk = d <= ch(3.0)
    G["known"] = np.where(okk, (K.src.values[i] + ":" + K.name.astype(str).values[i]), "")
    G["known_lens"] = okk & np.isin(K.src.values[i], ["lenscat", "simbad"])
    star = (G.gaia1_pmsig >= 5) | (G.gaia2_pmsig >= 5)
    base = G.searched.fillna(False).astype(bool) & (G.sep >= MINSEP) & (G.sep <= 5.0) & (G.qA >= 0.10) & ~star & ~G.known_lens
    comparable = G.dcol.abs() <= 0.5; semi = (G.dcol.abs() > 0.5) & (G.dcol.abs() <= 1.0)
    g1 = base & (G.tier == "T1") & G.twofilter & comparable
    g2 = base & ~g1 & ((G.twofilter & (comparable | semi)) | G.singlefilter)
    # single-filter objects have no colour: they can only be grade 2; a T2 parent can only be grade 2
    G["grade"] = np.where(g1, 1, np.where(g2, 2, 0))
    why = []
    for r in G.itertuples():
        w = []
        if not bool(r.searched) if r.searched == r.searched else True: w.append("C75-only or control object")
        if r.sep < MINSEP or r.sep > 5.0: w.append("separation outside range")
        if not (r.qA >= 0.10): w.append("q(A) < 0.10 or not measured in A")
        if (r.gaia1_pmsig >= 5): w.append("primary has Gaia motion")
        if (r.gaia2_pmsig >= 5): w.append("companion has Gaia motion")
        if r.known_lens: w.append("catalogued lens")
        if not r.twofilter and not r.singlefilter: w.append("not seen in the second filter although it has usable exposures")
        if r.twofilter and abs(r.dcol) > 1.0: w.append("colour differs by more than 1 mag")
        why.append("; ".join(w))
    G["why_not"] = why
    G = G.sort_values(["grade", "sep"], ascending=[False, True])
    G.to_csv(seldir + "/parent_companions.csv", index=False)
    G[G.grade > 0].to_csv(seldir + "/candidates.csv", index=False)
    print("confirmed companions of parents:", len(G), " by class:", G.cls.value_counts().to_dict())
    print("grades:", G.grade.value_counts().to_dict())
    print("reasons for grade 0:", G[G.grade == 0].why_not.value_counts().head(12).to_dict())
else:
    print("no confirmed companion of any parent")

# ---------------------------------------------------------------- companion rates against S/N-matched controls
o, ca = prep(obj, C)
out = []
for qmin in (0.10, 0.03):
    for cls in ("P_T1", "P_T2", "P_C75only", "P_T1+P_T2"):
        cl = cls.split("+")
        for filt in sorted(o.filt.unique()):
            op = o[o.cls.isin(cl) & (o.filt == filt)]; oc = o[o.kind.isin(["S", "F"]) & (o.filt == filt)]
            if len(op) < 20: continue
            for a, b_ in zip(sel.SEPBINS[:-1], sel.SEPBINS[1:]):
                cc = ca[(ca.q >= qmin) & (ca.sep >= a) & (ca.sep < b_) & (ca.filt == filt)]
                nobs = int(cc.cls.isin(cl).sum()); nexp = 0.0; var = 0.0; nctl = 0; nused = 0
                for b in range(len(SNF) - 1):
                    npb = int((op.b == b).sum()); ncb = int((oc.b == b).sum())
                    if npb == 0: continue
                    if ncb < 10: continue
                    k = int((cc.kind.isin(["S", "F"]) & (cc.b == b)).sum())
                    nexp += npb * k / ncb; var += (npb / ncb) ** 2 * k; nctl += k; nused += npb
                nobs_used = int((cc.cls.isin(cl) & cc.b.isin([b for b in range(len(SNF) - 1) if (oc.b == b).sum() >= 10])).sum())
                excess = nobs_used - nexp
                pval = float(poisson.sf(nobs_used - 1, nexp)) if nexp > 0 else (1.0 if nobs_used == 0 else 0.0)
                out.append(dict(qmin=qmin, cls=cls, filt=filt, sep_lo=a, sep_hi=b_, n_parents=nused, n_controls=len(oc), obs=nobs_used, exp_from_controls=nexp, exp_err=np.sqrt(var),
                                n_control_companions=nctl, excess=excess, excess_err=np.sqrt(max(nobs_used, 1) + var), p_poisson=pval))
R = pd.DataFrame(out); R.to_csv(seldir + "/rates_matched.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
if len(R):
    print(R[(R.qmin == 0.10) & (R.cls == "P_T1+P_T2")].round(3).to_string(index=False))
    tot = R[(R.cls == "P_T1+P_T2")].groupby(["qmin", "sep_lo", "sep_hi"]).agg(n_parents=("n_parents", "sum"), obs=("obs", "sum"), exp=("exp_from_controls", "sum"),
                                                                              var=("exp_err", lambda s: (s ** 2).sum())).reset_index()
    tot["exp_err"] = np.sqrt(tot["var"]); tot["excess"] = tot.obs - tot.exp
    tot["p_poisson"] = [float(poisson.sf(n - 1, e)) if e > 0 else np.nan for n, e in zip(tot.obs, tot.exp)]
    tot.drop(columns="var").to_csv(seldir + "/rates_matched_total.csv", index=False)
    print("all filters, T1+T2 parents against S/N-matched controls:"); print(tot.drop(columns="var").round(3).to_string(index=False))
# ---------------------------------------------------------------- chance projections from the 2.5-5 arcsec ring
out = []
for cls in ("P_T1", "P_T2", "S", "F"):
    oo = o[o.cls == cls]
    for snlo in (20, 60):
        ids = set(oo.oid[oo.sn_med >= snlo]); n = len(ids)
        cc = ca[(ca.cls == cls) & ca.oid.isin(ids) & (ca.q >= 0.10)]
        ring = int(((cc.sep >= 2.5) & (cc.sep < 5.0)).sum()); dens = ring / (np.pi * (5.0 ** 2 - 2.5 ** 2)) / max(n, 1)
        for a, b_ in zip(sel.SEPBINS[:-2], sel.SEPBINS[1:-1]):
            nin = int(((cc.sep >= a) & (cc.sep < b_)).sum()); e = dens * np.pi * (b_ ** 2 - a ** 2) * n
            out.append(dict(cls=cls, snmin=snlo, n_obj=n, ring_2p5_5=ring, sep_lo=a, sep_hi=b_, obs=nin, chance_from_ring=e))
pd.DataFrame(out).to_csv(seldir + "/chance.csv", index=False)
print(pd.DataFrame(out).round(3).to_string(index=False))
# ---------------------------------------------------------------- how often does a control object pass the grade-1 measurement criteria?
G1 = g1like_table(o, ca, seldir + "/g1like_vs_controls.csv")
G1f = g1like_table(o, ca, seldir + "/g1like_field_matched.csv", by_field=True)
print("the same against the controls of the same field, filter and S/N class:"); print(G1f.round(3).to_string(index=False))
print("objects passing the grade-1 measurement criteria, parents against S/N-matched controls:"); print(G1.round(3).to_string(index=False))
cs = ca[ca.g1like & ca.kind.isin(["S", "F"])]
print("controls passing them: S %d of %d, F %d of %d" % ((cs.kind == "S").sum(), (o.kind == "S").sum(), (cs.kind == "F").sum(), (o.kind == "F").sum()))
