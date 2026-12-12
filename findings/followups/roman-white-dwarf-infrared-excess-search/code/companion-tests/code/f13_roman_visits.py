"""Rule T9: does the Roman flux of the lead object differ between exposures or visits beyond the calibration scatter?  -> work/wd/fu/roman_visits.json, roman_visits.csv"""
import sys; sys.path.insert(0, "code/wd/fu")
from fumodel import *
import pickle
from scipy.stats import chi2 as chi2d
I = 3230; st = pickle.load(open("work/wd/excess_state.pkl", "rb")); searched = set(st["objs"].keys()); P = pd.read_parquet("work/wd/phot_exposure.parquet"); P = P[(P.prog == 1009) & P.valid & P.iwd.isin(searched)].copy()
P["e"] = np.sqrt(P.psf_flux_err ** 2 + (0.921 * P.zp_err.fillna(0) * P.psf_flux) ** 2 + (0.018 * P.psf_flux) ** 2); P["t"] = pd.to_datetime(P.start)
def stats(q):
    w = 1 / q.e ** 2; m = (w * q.psf_flux).sum() / w.sum(); c = float((((q.psf_flux - m) / q.e) ** 2).sum()); v = q.groupby("visit").apply(lambda x: pd.Series(dict(f=(x.psf_flux / x.e ** 2).sum() / (1 / x.e ** 2).sum(), e=1 / np.sqrt((1 / x.e ** 2).sum()), t=x.t.min(), n=len(x))), include_groups=False)
    cv = float((((v.f - m) / v.e) ** 2).sum()); return dict(n=len(q), mean=float(m), chi2=c, dof=len(q) - 1, rsd_frac=float(1.4826 * np.median(np.abs(q.psf_flux - q.psf_flux.median())) / m), n_visits=len(v), chi2_visits=cv, visit_flux=[float(x) for x in v.f], visit_err=[float(x) for x in v.e], visit_start=[str(x)[:19] for x in v.t], span_min=float((q.t.max() - q.t.min()).total_seconds() / 60))
rows = []
for (i, f), q in P.groupby(["iwd", "filt"]):
    if len(q) >= 8: rows.append(dict(iwd=i, filt=f, **stats(q)))
T = pd.DataFrame(rows); T["red"] = T.chi2 / T.dof; T["red_visits"] = T.chi2_visits / (T.n_visits - 1).clip(lower=1); T.to_csv(FU + "/roman_visits.csv", index=False)
tg = T[T.iwd == I]; cmp_ = T[T.iwd != I]; ph = json.load(open(FU + "/phot_%d.json" % I)); S = ph["roman_only"]["wd_scale"]; d, e, gaia, w = roman_data(I); av = float(np.nan_to_num(w.get("meanAV", 0.0)))
per = []
for r in tg.itertuples():
    c = cmp_[cmp_.filt == r.filt]; wdm = S * wdflux(ph["T_spec"], ph["logg"], av, r.filt); k = d[r.filt] / r.mean      # factor from the exposure scale to the ensemble scale of the entry
    per.append(dict(filt=r.filt, n=r.n, chi2=r.chi2, dof=r.dof, red=r.red, chi2_visits=r.chi2_visits, comparison_n=len(c), comparison_red_median=float(c.red.median()) if len(c) else None, comparison_red_p95=float(c.red.quantile(0.95)) if len(c) else None, above_p95=bool(len(c) and r.red > c.red.quantile(0.95)),
                    comparison_red_visits_p95=float(c.red_visits.quantile(0.95)) if len(c) else None, rsd_frac=r.rsd_frac, span_min=r.span_min, visit_start=r.visit_start, visit_flux_njy=[x * k for x in r.visit_flux], visit_err_njy=[x * k for x in r.visit_err], excess_per_visit=[x * k / wdm - 1 for x in r.visit_flux], excess_err=[x * k / wdm for x in r.visit_err]))
c2 = float(tg.chi2.sum()); dof = int(tg.dof.sum()); cv = float(tg.chi2_visits.sum()); dv = int((tg.n_visits - 1).sum()); res = dict(iwd=I, comparison_white_dwarfs=int(cmp_.iwd.nunique()), sum_chi2=c2, sum_dof=dof, p=float(chi2d.sf(c2, dof)), sum_chi2_visits=cv, dof_visits=dv, p_visits=float(chi2d.sf(cv, dv)),
           n_filters_above_p95=int(sum(x["above_p95"] for x in per)), per_filter=per, time_span_all_filters_hours=float((P[P.iwd == I].t.max() - P[P.iwd == I].t.min()).total_seconds() / 3600), filter_order=list(P[P.iwd == I].sort_values("t").filt.drop_duplicates()))
res["verdict"] = "variable beyond the calibration scatter" if res["p"] < 0.001 and res["n_filters_above_p95"] > 0 else "not variable beyond the calibration scatter"
json.dump(res, open(FU + "/roman_visits.json", "w"), indent=1); print(json.dumps({k: v for k, v in res.items() if k != "per_filter"})); print(pd.DataFrame(per)[["filt", "n", "chi2", "red", "chi2_visits", "comparison_n", "comparison_red_median", "comparison_red_p95", "above_p95", "rsd_frac", "span_min"]].round(3).to_string())
for x in per: print(x["filt"], "excess per visit:", " ".join("%+.3f+-%.3f" % (a, b) for a, b in zip(x["excess_per_visit"], x["excess_err"])))
