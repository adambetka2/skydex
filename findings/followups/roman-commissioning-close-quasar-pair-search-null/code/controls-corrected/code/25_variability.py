"""Follow-up rule F4, variability part: date-to-date changes of both components from the all-exposure two-PSF fits
(cand/var_<id>/phot.csv, made by 10_dossier.py --filters <filters with two dates> --maxexp <3 per filter and date, at most 120>).
A date counts in a filter if it has >= 2 usable exposures. Flux of a date = mean over its exposures; error = the larger of the
formal error of the mean and the exposure scatter / sqrt(n), with s_filter x flux added in quadrature (sys.json).
"variable": brightest minus faintest date >= 5 sigma and >= 0.10 mag. "independently variable": both components variable in
the same filter and, between the companion's two extreme dates, the logarithmic changes of the two differ by >= 3 sigma or have
opposite sign. The components classed as stars in the published table are the control of the test.
usage: 25_variability.py <seldir>   -> <seldir>/open_cases/variability.csv, variability_dates.csv, variability_summary.json"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qlib import *
import pandas as pd
os.chdir(ROOT)
seldir = sys.argv[1]; OUT = seldir + "/open_cases"; os.makedirs(OUT, exist_ok=True)
SYS = json.load(open(WORK + "/sys.json")); T = pd.read_csv(WORK + "/fu/variability_targets.csv"); V = pd.read_csv(seldir + "/checks/verdicts.csv").set_index("tag")
rows = []; drows = []
for t in T[T.maxexp > 0].itertuples():
    fn = WORK + "/cand/%s/phot.csv" % t.vtag
    oc = V.outcome[t.tag]
    starc = {"rejected: star (companion)": [2], "rejected: star (primary)": [1], "rejected: star (both components)": [1, 2]}.get(oc, [])
    if not os.path.exists(fn):
        rows.append(dict(tag=t.tag, group=t.group, filt="", note="NOT MEASURED: no all-exposure fit")); continue
    P = pd.read_csv(fn); g = P[P.ok & P.f1.notna() & (P.nbad_core == 0)] if "f1" in P else P.iloc[:0]
    for filt, q in g.groupby("filt"):
        s = SYS.get(filt, SYS["default"]); D = []
        for date, x in q.groupby("date"):
            if len(x) < 2: continue
            d = dict(tag=t.tag, filt=filt, date=date, n=len(x))
            for k in ("1", "2"):
                f = x["f" + k].mean(); e = max(np.sqrt((x["e" + k] ** 2).sum()) / len(x), x["f" + k].std() / np.sqrt(len(x)))
                d["f" + k] = f; d["e" + k] = float(np.hypot(e, s * abs(f))); d["estat" + k] = e
            D.append(d)
        drows += D
        r = dict(tag=t.tag, group=t.group, outcome=oc, star_components=",".join(map(str, starc)), filt=filt, n_dates=len(D), dates=" ".join(d["date"] for d in D), note="")
        if len(D) < 2:
            r["note"] = "fewer than two dates with two usable exposures"; rows.append(r); continue
        Dd = pd.DataFrame(D)
        for k in ("1", "2"):
            hi = Dd.loc[Dd["f" + k].idxmax()]; lo = Dd.loc[Dd["f" + k].idxmin()]
            sig = (hi["f" + k] - lo["f" + k]) / np.hypot(hi["e" + k], lo["e" + k]); dm = 2.5 * np.log10(hi["f" + k] / lo["f" + k]) if lo["f" + k] > 0 else np.inf
            r.update({"dmag" + k: float(dm), "sigma" + k: float(sig), "variable" + k: bool(sig >= 5 and dm >= 0.10), "date_hi" + k: hi.date, "date_lo" + k: lo.date,
                      "mag" + k: float(31.4 - 2.5 * np.log10(max(Dd["f" + k].mean(), 1e-3)))})
        # logarithmic change of both components between the companion's extreme dates
        a = Dd[Dd.date == r["date_hi2"]].iloc[0]; b = Dd[Dd.date == r["date_lo2"]].iloc[0]
        if min(a.f1, b.f1, a.f2, b.f2) > 0:
            l1 = np.log(a.f1 / b.f1); l2 = np.log(a.f2 / b.f2); e12 = np.sqrt((a.e1 / a.f1) ** 2 + (b.e1 / b.f1) ** 2 + (a.e2 / a.f2) ** 2 + (b.e2 / b.f2) ** 2)
            r.update(dln1=float(l1), dln2=float(l2), diff_sigma=float(abs(l1 - l2) / e12))
            r["independent"] = bool(r["variable1"] and r["variable2"] and (r["diff_sigma"] >= 3 or l1 * l2 < 0))
        else:
            r["independent"] = False
        rows.append(r)
R = pd.DataFrame(rows); R.to_csv(OUT + "/variability.csv", index=False); pd.DataFrame(drows).to_csv(OUT + "/variability_dates.csv", index=False)
M = R[R.n_dates >= 2] if "n_dates" in R else R.iloc[:0]
st = M[M.group == "star"]; nst = 0; vst = 0
for r in st.itertuples():
    for k in str(r.star_components).split(","):
        if k in ("1", "2"):
            nst += 1; vst += int(getattr(r, "variable" + k))
op = M[M.group == "open"]
S = dict(objects_with_fit=int(R[R.filt != ""].tag.nunique()), objects_tested=int(M.tag.nunique()), open_objects_tested=int(op.tag.nunique()), star_objects_tested=int(st.tag.nunique()),
         star_component_filter_tests=nst, star_component_filter_tests_variable=vst,
         open_primary_variable=sorted(set(op.tag[op.variable1 == True])), open_companion_variable=sorted(set(op.tag[op.variable2 == True])),
         open_both_independently_variable=sorted(set(op.tag[op.independent == True])), not_measured=sorted(set(R.tag[R.filt == ""])),
         open_not_testable=sorted(set(T.tag[(T.maxexp == 0) & (T.group == "open")]) | (set(R.tag[R.group == "open"]) - set(op.tag))))
json.dump(S, open(OUT + "/variability_summary.json", "w"), indent=1)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
print(M[["tag", "group", "star_components", "filt", "n_dates", "mag1", "dmag1", "sigma1", "variable1", "mag2", "dmag2", "sigma2", "variable2", "diff_sigma", "independent"]].round(2).to_string(index=False))
print(json.dumps(S, indent=1))
