"""Parents against controls, with both sides restricted to objects that can yield a passing companion (follow-up
amendment FA1), and against the inactive-galaxy control (follow-up rule F2).
A companion passes the grade-1 measurement criteria only if its primary has >= 2 usable filter-A exposures and >= 1 usable
filter-B exposure. 14_grade.py counted every object with one usable filter-A exposure on both sides; parents have the
needed exposures far more often than the controls, so its expectation from controls was too low. This script reports the
published form and the corrected ("eligible") form side by side.
usage: 24_compare.py <seldir> [--minsep 0.274] [--exclude F01,F13,F27] [--extra galaxies.csv] [--pl4 parents_l4.csv] [--out dir]
Writes <seldir>/compare/: eligibility.csv, g1like_SF.csv, rates_allq_SF.csv and, with --extra, g1like_G.csv, rates_allq_G.csv,
galaxy_reading.json."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import *
import sel
import pandas as pd
from scipy.stats import poisson
os.chdir(ROOT)
seldir = sys.argv[1]; arg = lambda k, d: (sys.argv[sys.argv.index(k) + 1] if k in sys.argv else d)
MINSEP = float(arg("--minsep", 0.274)); EXCL = set(arg("--exclude", "").split(",")) - {""}
OUT = arg("--out", seldir + "/compare"); os.makedirs(OUT, exist_ok=True)
obj = pd.read_parquet(seldir + "/objects.parquet"); C = pd.read_parquet(seldir + "/companions.parquet")
PA = pd.read_csv(WORK + "/parents.csv", low_memory=False).set_index("pid")
fa = PA.filtA.to_dict(); fb = PA.filtB.to_dict()
GX = None
if "--extra" in sys.argv:
    GX = pd.read_csv(arg("--extra", "")).set_index("pid"); fa.update(GX.filtA.to_dict()); fb.update(GX.filtB.to_dict())
fieldA = PA.groupby("field").filtA.agg(lambda s: s.value_counts().index[0]).to_dict()
fieldB = PA.groupby("field").filtB.agg(lambda s: s.value_counts().index[0] if s.notna().any() else None).to_dict()
obj = obj[~obj.field.isin(EXCL)].copy()
obj["A"] = [(fa.get(o) if k == "P" else fieldA.get(fl)) for k, o, fl in zip(obj.kind, obj.oid, obj.field)]
obj["B"] = [(fb.get(o) if k == "P" else fieldB.get(fl)) for k, o, fl in zip(obj.kind, obj.oid, obj.field)]
obj["cls"] = obj.kind; isP = obj.kind == "P"
obj.loc[isP, "cls"] = ["P_" + str(PA.tier.get(o, "K")) if PA.searched.get(o, True) else "P_C75only" for o in obj.oid[isP]]
obj.loc[isP & ~obj.oid.isin(PA.index), "cls"] = "K"
obj.loc[isP & ~obj.oid.isin(PA.index) & obj.oid.str.startswith("G"), "cls"] = "G"
a = obj[obj.filt == obj.A].copy()
b = obj[obj.filt == obj.B][["kind", "oid", "n_use"]].rename(columns={"n_use": "nB"})
a = a.merge(b, on=["kind", "oid"], how="left"); a["nB"] = a.nB.fillna(0).astype(int); a = a.rename(columns={"n_use": "nA"})
a = a[a.sn_med >= 20].copy()
a["b8"] = np.digitize(a.sn_med, [20, 30, 50, 70, 100, 150, 300, 600, np.inf]) - 1; a["b3"] = np.digitize(a.sn_med, [20, 50, 150, np.inf]) - 1
a["ea"] = a.nA.clip(upper=4); a["eb"] = a.nB.clip(upper=3); a["all"] = "all"
a["elig"] = (a.nA >= 2) & (a.nB >= 1); a["eligA"] = a.nA >= 2
if "--pl4" in sys.argv:
    PL = pd.concat([pd.read_csv(f) for f in arg("--pl4", "").split(",")]); a["l4_extended"] = a.oid.map(PL[PL.l4_found].set_index("pid").l4_extended)
else:
    a["l4_extended"] = np.nan
c = C[C.confirmed].merge(a[["kind", "oid", "filt", "cls", "field", "sn_med", "nA", "nB", "b8", "b3", "ea", "eb", "all", "elig", "eligA", "l4_extended"]], on=["kind", "oid", "filt"], how="inner")
c["g1like"] = c.twofilter & (c.q >= 0.10) & (c.dcol.abs() <= 0.5) & (c.sep >= MINSEP) & (c.sep <= 5.0)
BINS = [(MINSEP, 0.6), (0.6, 1.2), (1.2, 2.5), (2.5, 5.0), (MINSEP, 1.2), (MINSEP, 5.0)]
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)

# ---------------------------------------------------------------- how often can an object yield a passing companion?
E = a.groupby("cls").agg(n=("oid", "size"), two_A=("eligA", "mean"), one_B=("nB", lambda s: (s >= 1).mean()), eligible=("elig", "mean"), median_nA=("nA", "median"), median_nB=("nB", "median")).reset_index()
E.round(4).to_csv(OUT + "/eligibility.csv", index=False); print(E.round(3).to_string(index=False))


def compare(o, cc, pmask, cmask, keys, bins, label, mincell=10, **extra):
    """observed companions of the objects in pmask against the expectation from the objects in cmask, cell by cell."""
    out = []
    op = o[pmask(o)]; oc = o[cmask(o)]
    ncell = oc.groupby(keys).size().to_dict()
    for lo, hi in bins:
        s = cc[(cc.sep >= lo) & (cc.sep < hi + 1e-9)]
        kcell = s[cmask(s)].groupby(keys).size().to_dict(); pcell = s[pmask(s)].groupby(keys).size().to_dict()
        nexp = var = 0.0; nobs = npar = nctl = kctl = 0
        for key, gp in op.groupby(keys):
            n = ncell.get(key, 0)
            if n < mincell: continue
            k = kcell.get(key, 0); nexp += len(gp) * k / n; var += (len(gp) / n) ** 2 * k; npar += len(gp); nobs += pcell.get(key, 0); nctl += n; kctl += k
        err = float(np.sqrt(var))
        out.append(dict(comparison=label, sep_lo=lo, sep_hi=hi, n_parents=npar, obs=nobs, exp_from_controls=nexp, exp_err=err, n_controls=nctl, control_companions=kctl,
                        p_poisson=float(poisson.sf(nobs - 1, nexp)) if nexp > 0 else np.nan, sigma=(nobs - nexp) / np.sqrt(max(nobs, 1) + var), **extra))
    return out


SF = lambda t: t.kind.isin(["S", "F"])
rows = []
for cls in (["P_T1"], ["P_T2"], ["P_T1", "P_T2"]):
    nm = "+".join(cls); par = lambda t, cls=cls: t.cls.isin(cls)
    g = c[c.g1like]
    rows += compare(a, g, par, SF, ["filt", "b8"], BINS, "pooled, as published (every object)", cls=nm)
    rows += compare(a[a.elig], g, par, SF, ["filt", "b8"], BINS, "pooled, eligible objects only", cls=nm)
    rows += compare(a, g, par, SF, ["field", "filt", "b3"], BINS, "same field, as published (every object)", cls=nm)
    rows += compare(a[a.elig], g, par, SF, ["field", "filt", "b3"], BINS, "same field, eligible objects only", cls=nm)
    rows += compare(a[a.elig], g, par, SF, ["filt", "b3", "ea", "eb"], BINS, "pooled, eligible, matched in number of usable exposures", cls=nm)
T = pd.DataFrame(rows); T.round(4).to_csv(OUT + "/g1like_SF.csv", index=False)
print(T[T.cls == "P_T1"].round(2).to_string(index=False))
# which control objects carry the passing companions: stars with Gaia motion (S) or faint unresolved sources (F), eligible objects only
ck = []
for lo, hi in BINS:
    for k in ("S", "F"):
        ck.append(dict(sep_lo=lo, sep_hi=hi, kind=k, n_eligible=int(((a.kind == k) & a.elig).sum()), companions=int(((g.kind == k) & g.elig & (g.sep >= lo) & (g.sep < hi + 1e-9)).sum())))
CK = pd.DataFrame(ck); CK["per_1000"] = 1000 * CK.companions / CK.n_eligible.clip(lower=1); CK.round(3).to_csv(OUT + "/control_companions_by_kind.csv", index=False); print(CK.round(2).to_string(index=False))
pe = a[a.cls.isin(["P_T1"]) & a.elig]; print("eligible strong parents: %d; their passing companions per 1000 by bin:" % len(pe), {"%.2f-%.2f" % (lo, hi): round(1000 * ((g.cls == "P_T1") & g.elig & (g.sep >= lo) & (g.sep < hi + 1e-9)).sum() / max(len(pe), 1), 2) for lo, hi in BINS})
# per field: passing companions per control object, per every object (the form used for amendment A8) and per eligible object
gg = g[(g.sep >= MINSEP) & (g.sep <= 5.0)]; bf = []
for fld, x in a.groupby("field"):
    ctl = x[x.kind.isin(["S", "F"])]; par = x[x.cls.isin(["P_T1", "P_T2"])]; k = gg[(gg.field == fld) & gg.kind.isin(["S", "F"])]; kp = gg[(gg.field == fld) & gg.cls.isin(["P_T1", "P_T2"])]
    bf.append(dict(field=fld, controls=len(ctl), controls_eligible=int(ctl.elig.sum()), control_companions=len(k), per_control=len(k) / max(len(ctl), 1), per_eligible_control=len(k) / max(int(ctl.elig.sum()), 1) if ctl.elig.sum() else np.nan,
                   parents=len(par), parents_eligible=int(par.elig.sum()), parent_companions=len(kp), per_eligible_parent=len(kp) / max(int(par.elig.sum()), 1) if par.elig.sum() else np.nan))
pd.DataFrame(bf).round(4).to_csv(OUT + "/g1like_by_field_eligible.csv", index=False)
# all confirmed companions with q >= 0.10 in filter A, whatever the colour (needs two usable filter-A exposures only)
SB = list(zip(sel.SEPBINS[:-1], sel.SEPBINS[1:])); rows = []
ca = c[(c.q >= 0.10) & (c.filt == c.merge(a[["kind", "oid", "A"]].drop_duplicates(), on=["kind", "oid"], how="left").A.values)]
for cls in (["P_T1"], ["P_T1", "P_T2"]):
    nm = "+".join(cls); par = lambda t, cls=cls: t.cls.isin(cls)
    rows += compare(a, ca, par, SF, ["filt", "b8"], SB, "pooled, as published (every object)", cls=nm)
    rows += compare(a[a.eligA], ca, par, SF, ["filt", "b8"], SB, "pooled, objects with two usable filter-A exposures", cls=nm)
    rows += compare(a[a.eligA], ca, par, SF, ["field", "filt", "b3"], SB, "same field, objects with two usable filter-A exposures", cls=nm)
R = pd.DataFrame(rows); R.round(4).to_csv(OUT + "/rates_allq_SF.csv", index=False)
print(R[R.cls == "P_T1+P_T2"].round(2).to_string(index=False))

# ---------------------------------------------------------------- the galaxy control (rule F2)
if GX is not None and (a.cls == "G").any():
    gf = sorted(set(a.field[a.cls == "G"])); ag = a[a.field.isin(gf) & a.elig]; cg = c[c.field.isin(gf)]
    Gm = lambda t: t.cls == "G"
    rows = []
    for nm, par in (("P_T1", lambda t: t.cls == "P_T1"), ("P_T1+P_T2", lambda t: t.cls.isin(["P_T1", "P_T2"])),
                    ("P_T1, extended in L4", lambda t: (t.cls == "P_T1") & (t.l4_extended == True)), ("P_T1, not extended in L4", lambda t: (t.cls == "P_T1") & (t.l4_extended == False))):
        rows += compare(ag, cg[cg.g1like], par, Gm, ["field", "filt", "b3"], BINS, "galaxy control", cls=nm)
        rows += compare(ag, cg[cg.g1like], par, SF, ["field", "filt", "b3"], BINS, "star and faint-source control, same fields", cls=nm)
        rows += compare(ag, cg[cg.g1like], par, Gm, ["filt", "b3"], BINS, "galaxy control, fields pooled", cls=nm)
    TG = pd.DataFrame(rows); TG.round(4).to_csv(OUT + "/g1like_G.csv", index=False); print("fields with galaxies:", gf); print(TG.round(2).to_string(index=False))
    rows = []
    ae = a[a.field.isin(gf) & a.eligA]; cga = ca[ca.field.isin(gf)]
    for nm, par in (("P_T1", lambda t: t.cls == "P_T1"), ("P_T1+P_T2", lambda t: t.cls.isin(["P_T1", "P_T2"]))):
        rows += compare(ae, cga, par, Gm, ["field", "filt", "b3"], SB, "galaxy control", cls=nm)
        rows += compare(ae, cga, par, SF, ["field", "filt", "b3"], SB, "star and faint-source control, same fields", cls=nm)
    RG = pd.DataFrame(rows); RG.round(4).to_csv(OUT + "/rates_allq_G.csv", index=False); print(RG[RG.cls == "P_T1"].round(2).to_string(index=False))
    # the reading fixed in rule F2, for the 2.5-5 arcsec bin and T1 parents
    w = lambda lab: TG[(TG.cls == "P_T1") & (TG.comparison == lab) & np.isclose(TG.sep_lo, 2.5)].iloc[0]
    g_, s_ = w("galaxy control"), w("star and faint-source control, same fields")
    within = abs(g_.obs - g_.exp_from_controls) <= 2 * np.sqrt(max(g_.obs, 1) + g_.exp_err ** 2)
    # galaxy expectation against star expectation, for the parents that are in both sets of cells: difference in units of the combined error
    dz = (g_.exp_from_controls / max(g_.n_parents, 1) - s_.exp_from_controls / max(s_.n_parents, 1)) / np.sqrt((g_.exp_err / max(g_.n_parents, 1)) ** 2 + (s_.exp_err / max(s_.n_parents, 1)) ** 2) if g_.n_parents and s_.n_parents else np.nan
    above = (g_.obs - g_.exp_from_controls) > 2 * np.sqrt(max(g_.obs, 1) + g_.exp_err ** 2)
    reading = "not attributed" if above else ("attributed to galaxy neighbours" if within and dz > 2 else "undecided")
    ng = a[(a.cls == "G")]; out = dict(fields=gf, galaxies_measured=int(len(ng)), galaxies_eligible=int(ng.elig.sum()), parents_T1_eligible=int(((ag.cls == "P_T1")).sum()),
                                       obs=int(g_.obs), exp_galaxies=float(g_.exp_from_controls), exp_galaxies_err=float(g_.exp_err), n_parents_galaxy_cells=int(g_.n_parents),
                                       exp_stars=float(s_.exp_from_controls), exp_stars_err=float(s_.exp_err), n_parents_star_cells=int(s_.n_parents),
                                       galaxy_minus_star_rate_sigma=float(dz), parents_within_2sigma_of_galaxies=bool(within), parents_above_galaxies_by_2sigma=bool(above), reading=reading)
    json.dump(out, open(OUT + "/galaxy_reading.json", "w"), indent=1); print(json.dumps(out, indent=1))
