"""Every number of the follow-up in one file, each read from a table made by the scripts (nothing typed in).
usage: 26_followup_summary.py   -> work/qsopair/fu/summary.json
Parts that have not been run are recorded as "NOT DONE"."""
import os, sys, json, glob
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import *
import pandas as pd
os.chdir(ROOT)
SEL = WORK + "/sel"; SEL2 = WORK + "/sel2"; S = {}
ex = os.path.exists


def row(T, comparison, lo, hi, cls="P_T1"):
    r = T[(T.comparison == comparison) & (np.abs(T.sep_lo - lo) < 1e-3) & (np.abs(T.sep_hi - hi) < 1e-3) & (T.cls == cls)]
    if not len(r): return None
    r = r.iloc[0]
    return dict(obs=int(r.obs), exp=float(r.exp_from_controls), err=float(r.exp_err), n_parents=int(r.n_parents), n_controls=int(r.n_controls),
                control_companions=int(r.control_companions), sigma=float(r.sigma), p=float(r.p_poisson))


def upper(r):
    """95 per cent upper limit on companions beyond the control expectation, as computed for the published entry."""
    return r["obs"] - r["exp"] + 1.645 * float(np.hypot(np.sqrt(max(r["obs"], 1)), r["err"]))


def comparison_block(seldir):
    out = {}
    G = pd.read_csv(seldir + "/compare/g1like_SF.csv"); R = pd.read_csv(seldir + "/compare/rates_allq_SF.csv"); E = pd.read_csv(seldir + "/compare/eligibility.csv")
    out["eligibility"] = E.round(4).to_dict("records")
    bins = [(0.274, 0.6), (0.6, 1.2), (1.2, 2.5), (2.5, 5.0), (0.274, 1.2), (0.274, 5.0)]
    for cls in ("P_T1", "P_T2", "P_T1+P_T2"):
        for comp, key in (("same field, as published (every object)", "same_field_published"), ("same field, eligible objects only", "same_field_eligible"),
                          ("pooled, as published (every object)", "pooled_published"), ("pooled, eligible objects only", "pooled_eligible"),
                          ("pooled, eligible, matched in number of usable exposures", "pooled_eligible_exposure_matched")):
            out["%s|%s" % (cls, key)] = {"%.2f-%.2f" % b: row(G, comp, b[0], b[1], cls) for b in bins}
    t = out["P_T1|same_field_eligible"]["0.27-5.00"]; out["upper_limit_T1_same_field_eligible"] = dict(n=upper(t), frac_of_eligible_parents=upper(t) / t["n_parents"], n_parents=t["n_parents"])
    t = out["P_T1|pooled_eligible"]["0.27-5.00"]; out["upper_limit_T1_pooled_eligible"] = dict(n=upper(t), frac_of_eligible_parents=upper(t) / t["n_parents"], n_parents=t["n_parents"])
    t = out["P_T1|same_field_published"]["0.27-5.00"]; out["upper_limit_T1_same_field_published"] = dict(n=upper(t), n_parents=t["n_parents"])
    sb = sorted(set(zip(R.sep_lo.round(3), R.sep_hi.round(3))))
    for cls in ("P_T1", "P_T1+P_T2"):
        for comp, key in (("pooled, as published (every object)", "pooled_published"), ("pooled, objects with two usable filter-A exposures", "pooled_twoA"),
                          ("same field, objects with two usable filter-A exposures", "same_field_twoA")):
            out["allq|%s|%s" % (cls, key)] = {"%.2f-%.2f" % b: row(R, comp, b[0], b[1], cls) for b in sb}
    return out


S["published_sample"] = comparison_block(SEL)
S["published_summary"] = {k: v for k, v in json.load(open(SEL + "/report/summary.json")).items() if k in (
    "parents_measured", "parents_T1_measured", "parents_T2_measured", "parents_measured_sn60", "parents_with_second_filter", "fields_in_result", "fields_not_read",
    "fields_partly_read", "parents_not_read", "fields_left_out_A8", "grade1_companions", "grade1_objects", "grade1_outcomes", "grades", "detector_exposures_needed", "detector_exposures_read")}
# ---- amendment A8 with rates per eligible control (looked at after the fact; A8 itself is not re-decided)
if ex(SEL + "/compare_allfields/g1like_by_field_eligible.csv"):
    BFe = pd.read_csv(SEL + "/compare_allfields/g1like_by_field_eligible.csv"); BFe = BFe[BFe.controls_eligible > 0].sort_values("per_eligible_control", ascending=False)
    S["a8_per_eligible_control"] = dict(fields_above_0p10=BFe[BFe.per_eligible_control > 0.10][["field", "controls_eligible", "control_companions", "per_eligible_control", "per_control"]].round(4).to_dict("records"),
                                        highest_other=BFe[BFe.per_eligible_control <= 0.10][["field", "controls_eligible", "control_companions", "per_eligible_control"]].round(4).head(1).to_dict("records"))
# ---- the updated sample (new fields, galaxy control)
if ex(SEL2 + "/compare/g1like_SF.csv"):
    S["updated_sample"] = comparison_block(SEL2)
    if ex(SEL2 + "/report/summary.json"):
        U = json.load(open(SEL2 + "/report/summary.json"))
        S["updated_summary"] = {k: v for k, v in U.items() if k in S["published_summary"] or k in ("parents_measured_by_filterA", "fields_complete", "g1like_by_field", "grade2_single_filter", "grade2_two_filter",
                                                                                                 "control_stars_measured", "control_faint_measured", "cutouts_measured", "cutouts_usable", "parents_measured_in_fields_left_out")}
    if ex(SEL2 + "/compare/galaxy_reading.json"):
        S["galaxy_control"] = json.load(open(SEL2 + "/compare/galaxy_reading.json"))
        S["galaxy_control"]["g1like"] = pd.read_csv(SEL2 + "/compare/g1like_G.csv").round(4).to_dict("records")
        S["galaxy_control"]["allq"] = pd.read_csv(SEL2 + "/compare/rates_allq_G.csv").round(4).to_dict("records")
    else:
        S["galaxy_control"] = "NOT DONE"
else:
    S["updated_sample"] = "NOT DONE"; S["galaxy_control"] = "NOT DONE"
if ex(WORK + "/gal/galaxies.csv"):
    G = pd.read_csv(WORK + "/gal/galaxies.csv")
    S["galaxy_sample"] = dict(n=int(len(G)), by_field={k: int(v) for k, v in G.field.value_counts().items()}, parents_matched=int(G.parent.nunique()),
                              median_abs_dm=float((G.m_psf - G.m_psf_parent).abs().median()), median_dist_arcsec=float(G.dist_parent.median()),
                              with_photoz=int(G.z_gal.notna().sum()), median_z_gal=float(G.z_gal.median()), median_z_parent_cosmos=float(G.z_parent[G.field == "F19"].median()),
                              median_m_psf=float(G.m_psf.median()), median_m_kron=float(G.m_kron.median()))
# ---- injection test outside COSMOS
for nm, d in (("injection_F19", WORK + "/inj_F19"), ("injection_F35", WORK + "/inj_F35")):
    S[nm] = json.load(open(d + "/limit.json")) if ex(d + "/limit.json") else "NOT DONE"
# ---- open cases
OC = SEL + "/open_cases"
if ex(OC + "/summary.csv"):
    T = pd.read_csv(OC + "/summary.csv"); CV = pd.read_csv(OC + "/coverage.csv"); R = pd.read_csv(OC + "/redshifts.csv"); CVo = CV[~CV.tag.str.startswith("CONTROL")]
    g = T[T.gaia_at_companion]
    S["open_cases"] = dict(n=int(len(T)), redshift_at_companion=int(T.redshift_at_companion.notna().sum()), redshift_at_primary=int(T.redshift_at_primary.notna().sum()),
                           tags_with_redshift_at_primary=sorted(T.tag[T.redshift_at_primary.notna()]),
                           other_redshifts_within_6arcsec=R[R.component.isna() | (R.component == "")][["tag", "table", "d_primary", "d_companion", "z", "cls"]].round(4).to_dict("records"),
                           coverage={t: dict(asked=int(len(x)), answered=int(x.answered.sum()), with_rows_within_3arcmin=int((x.rows_3arcmin > 0).sum()), with_redshifts_within_3arcmin=int((x.rows_with_redshift > 0).sum()))
                                     for t, x in CVo.groupby("table")},
                           control_query=CV[CV.tag.str.startswith("CONTROL")][["tag", "table", "note"]].to_dict("records"),
                           gaia_at_companion=int(len(g)), gaia_rows=g[["tag", "gaia_G", "gaia_pm_sigma", "gaia_plx_sigma", "nearest_gaia_to_companion_arcsec"]].round(3).to_dict("records"),
                           gaia_star_5sigma=sorted(g.tag[(g.gaia_pm_sigma >= 5) | (g.gaia_plx_sigma >= 5)]), gaia_3to5sigma=sorted(g.tag[((g.gaia_pm_sigma >= 3) | (g.gaia_plx_sigma >= 3)) & ~((g.gaia_pm_sigma >= 5) | (g.gaia_plx_sigma >= 5))]),
                           desi_dr2=open(OC + "/desi_dr2_check.txt").read().strip() if ex(OC + "/desi_dr2_check.txt") else "NOT CHECKED",
                           F42_00075=dict(summary=T[T.tag == "g1_F42_00075"].iloc[0].dropna().to_dict(), coverage=CV[CV.tag == "g1_F42_00075"][["table", "rows_3arcmin", "rows_with_redshift", "note"]].fillna("").to_dict("records")))
    if ex(OC + "/latent_summary.csv"):
        Lt = pd.read_csv(OC + "/latent_summary.csv"); Lr = pd.read_csv(OC + "/latent.csv"); one = Lt[Lt.n_dates < 2]
        S["latent"] = dict(n=int(len(Lt)), detected_on_two_dates=int((Lt.n_dates >= 2).sum()), single_date_tested=int((one.predecessors_checked > 0).sum()), latent_possible=sorted(one.tag[one.result.str.startswith("latent image possible")]),
                           not_tested=sorted(one.tag[one.predecessors_checked == 0]), predecessor_catalogues_checked=int(one.predecessors_checked.sum()), predecessors_not_checked=int(one.predecessors_not_checked.sum()),
                           brightest_ab_within_6px=float(one.brightest_ab_within_6px.min()), brightest_ab_within_6px_tag=str(one.tag[one.brightest_ab_within_6px.idxmin()]),
                           F42_00075=Lt[Lt.tag == "g1_F42_00075"].iloc[0].dropna().to_dict(), F42_00075_pixels=Lr[Lr.tag == "g1_F42_00075"][["exp", "filt", "x", "y"]].drop_duplicates().to_dict("records"))
    else:
        S["latent"] = "NOT DONE"
    if ex(OC + "/variability_summary.json"):
        S["variability"] = json.load(open(OC + "/variability_summary.json"))
        Vr = pd.read_csv(OC + "/variability.csv"); S["variability"]["rows"] = Vr[Vr.n_dates >= 2].round(3).to_dict("records") if "n_dates" in Vr else []
    else:
        S["variability"] = "NOT DONE"
json.dump(S, open(WORK + "/fu/summary.json", "w"), indent=1, default=lambda x: None if x != x else (x.item() if hasattr(x, "item") else str(x)))
P = S["published_sample"]
print("published sample, strong parents, similar-colour companions (obs / expected):")
for k in ("same_field_published", "same_field_eligible", "pooled_published", "pooled_eligible", "pooled_eligible_exposure_matched"):
    print("  %-34s" % k, "  ".join("%s: %d / %.1f+-%.1f" % (b, v["obs"], v["exp"], v["err"]) for b, v in P["P_T1|" + k].items() if v))
print("upper limits:", json.dumps({k: v for k, v in P.items() if k.startswith("upper")}))
print("parts:", {k: ("NOT DONE" if v == "NOT DONE" else "ok") for k, v in S.items()})
