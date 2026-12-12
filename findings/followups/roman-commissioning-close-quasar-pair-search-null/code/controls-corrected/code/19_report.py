"""Collect every number quoted in the report and the draft entry into one file, and draw the two figures.
usage: 19_report.py <seldir> <injdir>
Reads the outputs of 07_select, 14_grade, 15_inject_summary, 16_checks, 18_controls, 13_reverse and the harvest logs.
Writes <seldir>/report/: summary.json, fields.csv, fig_rates.png, fig_efficiency.png, plot_series.json."""
import os, sys, glob, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import *
import sel
import pandas as pd
from scipy.stats import poisson
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
os.chdir(ROOT)
seldir, injdir = sys.argv[1], sys.argv[2]
OUT = seldir + "/report"; os.makedirs(OUT, exist_ok=True)
S = {}
# ---------------------------------------------------------------- fields, harvest, parents
F = pd.read_csv(WORK + "/fields.csv"); PA = pd.read_csv(WORK + "/parents.csv", low_memory=False)
J = pd.concat([pd.read_csv(WORK + "/jobs_F19.csv", low_memory=False), pd.read_csv(WORK + "/jobs_rest.csv", low_memory=False)], ignore_index=True)
done = set()
for f in glob.glob(WORK + "/cut_F19/done_*.txt") + glob.glob(WORK + "/cut_rest/done_*.txt") + glob.glob(WORK + "/cut_new[12]/done_*.txt"):   # cut_new*: follow-up harvest (rule F1)
    done |= set(open(f).read().split())
J["gk"] = J.exp.astype(str) + "_" + J.det.astype(str); J["done"] = J.gk.isin(done)
obj = pd.read_parquet(seldir + "/objects.parquet")
PAi = PA.set_index("pid"); fa = PAi.filtA.to_dict()
fieldA = PA.groupby("field").filtA.agg(lambda s: s.value_counts().index[0]).to_dict()
obj["isA"] = [(fa.get(o) == f) if k == "P" else (fieldA.get(fl) == f) for k, o, f, fl in zip(obj.kind, obj.oid, obj.filt, obj.field)]
obj["cls"] = obj.kind; isP = obj.kind == "P"
obj.loc[isP, "cls"] = ["P_" + str(PAi.tier.get(o, "K")) if PAi.searched.get(o, True) else "P_C75only" for o in obj.oid[isP]]
obj.loc[isP & ~obj.oid.isin(PAi.index), "cls"] = "K"
BF = pd.read_csv(seldir + "/g1like_by_field.csv"); EXCL = set(BF.field[BF.excluded])      # fields left out by amendment A8 (14_grade.py --exclude)
readf = set(J.field[J.done])          # fields in which the search harvest read at least one detector-exposure; parents of other
#                                       fields that were fetched only as positive controls (jobs_pc.csv) are not counted as searched
oAll = obj[obj.isA & (obj.n_use >= 2)]; S["parents_measured_only_as_positive_controls"] = sorted(oAll.oid[(oAll.kind == "P") & ~oAll.field.isin(readf)])
oAll = oAll[oAll.field.isin(readf)]; oA = oAll[~oAll.field.isin(EXCL)]
rows = []
for f in F.itertuples():
    j = J[J.field == f.name]; g = j.drop_duplicates("gk"); p = PA[(PA.field == f.name) & PA.searched]
    a = j[j.role == "A"].groupby("pid").done.all() if len(j) else pd.Series(dtype=bool)
    o = oAll[oAll.field == f.name]
    rows.append(dict(field=f.name, ra=f.ra, dec=f.dec, programs=f.progs, filters=f.filts, n_exposures=f.nexp, dates="%s to %s" % (f.d0, f.d1),
                     parents_in_rules=len(p), parents_T1=int((p.tier == "T1").sum()), detector_exposures_needed=len(g), detector_exposures_read=int(g.done.sum()) if len(g) else 0,
                     parents_all_filterA_read=int(a.sum()), parents_measured=int(o.cls.isin(["P_T1", "P_T2"]).sum()), parents_T1_measured=int((o.cls == "P_T1").sum()),
                     control_stars_measured=int((o.kind == "S").sum()), control_faint_measured=int((o.kind == "F").sum()),
                     state="complete" if len(g) and g.done.all() else "not read" if not len(g) or g.done.sum() == 0 else "partly read", left_out_A8=f.name in EXCL))
FT = pd.DataFrame(rows).merge(BF.drop(columns="excluded").rename(columns={"rate_parents": "g1like_per_parent", "rate_controls": "g1like_per_control"}), on="field", how="left")
FT.to_csv(OUT + "/fields.csv", index=False)
S["fields_left_out_A8"] = sorted(EXCL); S["parents_measured_in_fields_left_out"] = int(oAll.cls.isin(["P_T1", "P_T2"]).sum() - oA.cls.isin(["P_T1", "P_T2"]).sum())
S["fields_in_result"] = sorted(set(oA.field[oA.cls.isin(["P_T1", "P_T2"])])); S["g1like_by_field"] = BF.round(4).to_dict("records")
S["fields_with_parents"] = int((FT.parents_in_rules > 0).sum()); S["fields_total"] = int(len(FT))
S["fields_complete"] = int((FT.state == "complete").sum()); S["fields_partly_read"] = sorted(FT.field[FT.state == "partly read"]); S["fields_not_read"] = sorted(FT.field[(FT.state == "not read") & (FT.parents_in_rules > 0)])
S["fields_without_parents"] = sorted(FT.field[FT.parents_in_rules == 0])
S["detector_exposures_needed"] = int(FT.detector_exposures_needed.sum()); S["detector_exposures_read"] = int(FT.detector_exposures_read.sum())
S["parents_in_footprints"] = int(len(PA)); S["parents_in_rules"] = int(PA.searched.sum())
S["parents_T1"] = int(((PA.tier == "T1") & PA.searched).sum()); S["parents_T2"] = int(((PA.tier == "T2") & PA.searched).sum())
S["parents_not_read"] = int(FT.parents_in_rules[FT.state == "not read"].sum())
cats = {}
for c in PA.cats[PA.searched]:
    for k in str(c).split("|"): cats[k] = cats.get(k, 0) + 1
S["parents_by_catalogue"] = dict(sorted(cats.items(), key=lambda kv: -kv[1]))
S["parents_with_redshift"] = int((PA.z[PA.searched] > 0).sum())
S["parents_measured"] = int(oA.cls.isin(["P_T1", "P_T2"]).sum()); S["parents_T1_measured"] = int((oA.cls == "P_T1").sum()); S["parents_T2_measured"] = int((oA.cls == "P_T2").sum())
S["parents_measured_sn60"] = int((oA.cls.isin(["P_T1", "P_T2"]) & (oA.sn_med >= 60)).sum())
S["parents_measured_by_filterA"] = {k: int(v) for k, v in oA[oA.cls.isin(["P_T1", "P_T2"])].filt.value_counts().items()}
pb = obj[(obj.cls.isin(["P_T1", "P_T2"])) & ~obj.isA & (obj.n_use >= 1)]
S["parents_with_second_filter"] = int(pb.oid.isin(set(oA.oid)).sum() if len(pb) else 0)
S["control_stars_measured"] = int((oA.kind == "S").sum()); S["control_faint_measured"] = int((oA.kind == "F").sum())
MA = pd.read_parquet(seldir + "/meas_all.parquet", columns=["kind", "usable", "filt", "field"]); MA = MA[~MA.field.isin(EXCL)]
S["cutouts_measured"] = {k: int(v) for k, v in MA.kind.value_counts().items()}; S["cutouts_usable"] = {k: int(v) for k, v in MA[MA.usable].kind.value_counts().items()}
S["filters_measured"] = {k: int(v) for k, v in MA[MA.usable].filt.value_counts().items()}
S["psf_systematic_term"] = json.load(open(WORK + "/sys.json"))
# ---------------------------------------------------------------- companion rates
R = pd.read_csv(seldir + "/rates_matched_total.csv"); r = R[R.qmin == 0.1]
S["rates_q0.10_T1T2_vs_matched_controls"] = [dict(sep_lo=t.sep_lo, sep_hi=t.sep_hi, n_parents=int(t.n_parents), observed=int(t.obs), expected=round(t.exp, 2), expected_err=round(t.exp_err, 2),
                                                  p_poisson=float(t.p_poisson)) for t in r.itertuples()]
RR = pd.read_csv(seldir + "/rates.csv"); S["rates_raw"] = RR.to_dict("records")
G1 = pd.read_csv(seldir + "/g1like_vs_controls.csv"); S["grade1_like_vs_controls"] = G1.round(3).to_dict("records")
for k, fn in (("grade1_like_field_matched", "g1like_field_matched.csv"), ("grade1_like_vs_controls_allfields", "g1like_vs_controls_allfields.csv"), ("grade1_like_field_matched_allfields", "g1like_field_matched_allfields.csv")):
    if os.path.exists(seldir + "/" + fn): S[k] = pd.read_csv(seldir + "/" + fn).round(3).to_dict("records")
PC = pd.read_csv(seldir + "/parent_companions.csv")
S["confirmed_companions_of_parents"] = int(len(PC)); S["grades"] = {str(k): int(v) for k, v in PC.grade.value_counts().items()}
g2 = PC[PC.grade == 2]
S["grade2_single_filter"] = int(g2.singlefilter.sum()); S["grade2_two_filter"] = int(g2.twofilter.sum()); S["grade2_by_tier"] = {k: int(v) for k, v in g2.tier.value_counts().items()}
S["grade2_by_sepbin"] = [int(((g2.sep >= a) & (g2.sep < b)).sum()) for a, b in zip(sel.SEPBINS[:-1], sel.SEPBINS[1:])]
S["grade1_companions"] = int((PC.grade == 1).sum()); S["grade1_objects"] = int(PC.oid[PC.grade == 1].nunique())
S["grade1"] = PC[PC.grade == 1][["oid", "field", "filt", "sep", "pa", "qA", "dcol", "cats", "z"]].round(3).to_dict("records")
if os.path.exists(seldir + "/checks/verdicts.csv"):
    V = pd.read_csv(seldir + "/checks/verdicts.csv")
    S["grade1_outcomes"] = {k: int(v) for k, v in V.outcome.str.split(":").str[0].str.split("(").str[0].str.strip().value_counts().items()}
    S["grade1_both_components_agn_evidence"] = int(V.both_have_agn_evidence.sum()); S["grade1_skydex_matches"] = int((V.skydex_n > 0).sum())
if os.path.exists(seldir + "/positive_controls.csv"):
    P = pd.read_csv(seldir + "/positive_controls.csv"); inr = P[(P.expected_sep <= 5.5) | P.expected_sep.isna()]
    S["positive_controls_listed"] = int(len(P)); S["positive_controls_wider_than_5.5"] = int((P.expected_sep > 5.5).sum())
    S["positive_controls_in_range_or_unknown_sep"] = inr[["table", "name", "field", "oid", "expected_sep", "status"] + [c for c in ("rec_sep", "rec_q", "rec_filt", "rec_ndet", "grade", "why_not") if c in inr]].to_dict("records")
# ---------------------------------------------------------------- overlap with the strong-lens search made on the same release (its tables are read, nothing is written there)
LD = [os.path.join(ROOT, "work/lens"), os.path.join(ROOT, "skydex/lens")]
if any(os.path.isdir(d) for d in LD):
    Cg = pd.read_csv(seldir + "/candidates.csv"); mine = [("grade%d %s" % (g, o), a, b) for g, o, a, b in zip(Cg.grade, Cg.oid, Cg.ra_p, Cg.dec_p)]
    if os.path.exists(seldir + "/positive_controls.csv"):
        Pc = pd.read_csv(seldir + "/positive_controls.csv"); mine += [("control %s" % nm, a, b) for nm, a, b in zip(Pc.name, Pc.ra, Pc.dec)]
    hits = []; ntab = 0
    for f in sorted(sum([glob.glob(d + "/**/*.csv", recursive=True) for d in LD], [])):
        try: T = pd.read_csv(f, low_memory=False)
        except Exception: continue
        rc = [c for c in T.columns if c.lower() in ("ra", "ra_deg", "raj2000")]; dc = [c for c in T.columns if c.lower() in ("dec", "dec_deg", "dej2000")]
        if not rc or not dc or not len(T): continue
        ra = pd.to_numeric(T[rc[0]], errors="coerce").values; de = pd.to_numeric(T[dc[0]], errors="coerce").values; ntab += 1
        for nm, a, b in mine:
            d = np.hypot((ra - a) * np.cos(np.radians(b)), de - b) * 3600
            if np.nanmin(d) < 5:
                i = int(np.nanargmin(d)); t = T.iloc[i]
                hits.append(dict(mine=nm, lens_file=os.path.relpath(f, ROOT), dist=round(float(d[i]), 2), lens_grade=str(t["final"]) if "final" in T.columns else "", lens_code=str(t["code"]) if "code" in T.columns else ""))
    pd.DataFrame(hits, columns=["mine", "lens_file", "dist", "lens_grade", "lens_code"]).drop_duplicates().to_csv(seldir + "/lens_overlap.csv", index=False)
    S["lens_tables_searched"] = ntab; S["lens_overlap_grade1"] = sorted({h["mine"] for h in hits if h["mine"].startswith("grade1")})
    S["lens_overlap_grade2_within_0.5"] = sorted({h["mine"].split()[1] for h in hits if h["mine"].startswith("grade2") and h["dist"] <= 0.5})
# ---------------------------------------------------------------- Skydex index: findings about quasar pairs or dual AGN, and whether any lies in a field used here
if os.path.exists(os.path.join(ROOT, "work/skydex_index/findings.csv")):
    SK = pd.read_csv(os.path.join(ROOT, "work/skydex_index/findings.csv")); txt = SK[["id", "name", "kind"]].astype(str).agg(" | ".join, axis=1)
    h = SK[txt.str.contains(r"dual[ -]agn|quasar[ -]pair|binary quasar|double quasar|dual quasar|close quasar|offset agn", case=False, regex=True)]
    inside = []
    for sr in h.itertuples():
        if sr.ra_deg == sr.ra_deg:
            dsk = sep_arcsec(F.ra.values, F.dec.values, sr.ra_deg, sr.dec_deg) / 3600
            if (dsk < F.rad_exp.values + 0.5).any(): inside.append(sr.id)
    S["skydex_version"] = open(os.path.join(ROOT, "work/skydex_index/VERSION.txt")).readline().strip(); S["skydex_findings"] = int(len(SK))
    S["skydex_pair_findings"] = list(h.id); S["skydex_pair_findings_in_fields"] = inside
# ---------------------------------------------------------------- injections, reverse search
L = json.load(open(injdir + "/limit.json")); S["injections"] = L
S["reverse"] = json.load(open(WORK + "/rev/summary.json"))
TH = json.load(open(seldir + "/thresholds.json")); S["threshold_keys"] = len(TH) if isinstance(TH, dict) else None
json.dump(S, open(OUT + "/summary.json", "w"), indent=1, default=lambda x: None if x != x else float(x))

# ---------------------------------------------------------------- figures (reference palette, fixed order; text in ink colours)
BLUE, ORANGE, AQUA, INK, MUTED, GRID = "#257de0", "#f47230", "#00b894", "#1f2328", "#5b6470", "#e3e6ea"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
fig, ax = plt.subplots(figsize=(7.2, 4.2)); x = np.arange(len(r)); w = 0.18
yo = 1000 * r.obs.values / r.n_parents.values; eo = 1000 * np.sqrt(np.maximum(r.obs.values, 1)) / r.n_parents.values
ye = 1000 * r.exp.values / r.n_parents.values; ee = 1000 * r.exp_err.values / r.n_parents.values
ax.errorbar(x - w / 2, yo, eo, fmt="o", color=BLUE, ms=7, lw=2, label="around quasar / AGN parents (%d objects)" % r.n_parents.max())
ax.errorbar(x + w / 2, ye, ee, fmt="s", color=ORANGE, ms=6, lw=2, label="expected from control stars of the same S/N")
ax.set_xticks(x); ax.set_xticklabels(["%g-%g" % (a, b) for a, b in zip(r.sep_lo, r.sep_hi)])
ax.set_xlabel("Separation (arcsec)"); ax.set_ylabel("Confirmed companions per 1000 primaries (flux ratio >= 0.1)")
ax.set_yscale("symlog", linthresh=1.0); ax.set_ylim(0, None); ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True); ax.legend(loc="upper left")
ax.set_title("All confirmed companions, before any colour or two-filter requirement", fontsize=10, loc="left")
fig.tight_layout(); fig.savefig(OUT + "/fig_rates.png", dpi=130); plt.close(fig)

E = pd.read_csv(injdir + "/efficiency.csv"); E = E[(E.filt == "all") & (E.sn_lo == 60) & (E.sn_hi == 1e9)]
ser = [("model", 0.3, "On the parents, flux ratio 0.3 to 1", BLUE, "o"), ("model", 0.1, "On the parents, flux ratio 0.1 to 0.3", ORANGE, "s"), ("model_on_stars", 0.3, "On control stars, flux ratio 0.3 to 1", AQUA, "^")]
fig, ax = plt.subplots(figsize=(7.2, 4.2)); PS = []
for mode, q, lab, col, mk in ser:
    e = E[(E["mode"] == mode) & (E.q_lo == q) & (E.n >= 8)]
    if not len(e): continue
    xc = np.sqrt(e.sep_lo * e.sep_hi).values; p = e.eff.values; er = np.sqrt(np.maximum(p * (1 - p), 0.25 / e.n.values) / e.n.values)
    ax.errorbar(xc, p, er, fmt=mk + "-", color=col, ms=6, lw=2, label=lab)
    PS.append(dict(label=lab + " (primary S/N >= 60)", color=col, style="line+points", points=[[round(float(a), 4), round(float(b), 3), round(float(c), 3)] for a, b, c in zip(xc, p, er)]))
ax.axhline(0.5, color=MUTED, lw=1, ls=":"); ax.set_xscale("log"); ax.set_xticks([0.05, 0.1, 0.2, 0.5, 1, 2, 5]); ax.set_xticklabels(["0.05", "0.1", "0.2", "0.5", "1", "2", "5"])
ax.set_xlabel("Separation of the injected companion (arcsec)"); ax.set_ylabel("Fraction recovered (confirmed in two exposures)")
ax.set_ylim(-0.03, 1.05); ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True); ax.legend(loc="lower right")
ax.set_title("Artificial companions added to real images, primary S/N >= 60", fontsize=10, loc="left")
fig.tight_layout(); fig.savefig(OUT + "/fig_efficiency.png", dpi=130); plt.close(fig)
lim = L.get("limit50_arcsec_q0.3_sn60_all")
json.dump(dict(mode="scatter", x_label="Separation of the injected companion (arcsec)", y_label="Fraction recovered (confirmed in two exposures)", x_log=True, y_ref=0.5,
               highlight_x=[round(lim, 3)] if lim else [], series=PS), open(OUT + "/plot_series.json", "w"), indent=1)
print(json.dumps({k: v for k, v in S.items() if k not in ("rates_raw", "grade1", "positive_controls_in_range_or_unknown_sep", "psf_systematic_term")}, indent=1, default=str)[:6000])
