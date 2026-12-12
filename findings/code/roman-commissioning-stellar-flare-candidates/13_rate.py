#!/usr/bin/env python
"""Flare rates, effective star-hours and the expected number of flares from a published rate.

Inputs : work/flare/results/injections_all.parquet (05_efficiency.py), the star tables of every finished set,
         the transit search's target tables (population labels), flare_catalogue.csv (11_physics.py).
Outputs: work/flare/results/effective_star_hours.csv, rate_summary.txt

Efficiency model: recovered fraction of injected template flares in bins of (peak / per-exposure scatter, t_half),
pooled over the detectors of one data set and date.  For a star with scatter sigma and a flare of fractional peak
A, the efficiency is the mean over the t_half bins of the stated range (log-uniform), at peak/scatter = A / sigma.
Effective star-hours(A) = sum over stars of (series length) x efficiency.

Published rate (fetched 2026-12-12 from arXiv:1202.1902, Davenport et al. 2012, ApJ 748, 58, DOI
10.1088/0004-637X/748/1/58; text saved in work/flare/ext/lit/davenport2012.txt): "Flares in the J-band are predicted
to be detected most frequently in spectral types from M4 to M6, with rates of ~ 2 x 10^-2 hr^-1", for an
amplitude Delta J = 0.01 mag (their Fig. 17); and their Table 2 observed fractions of 2MASS calibration epochs
in a flare (JH: M0-M1 6.5e-5, M2-M3 3.2e-5, M4-M6 2.4e-4).
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, glob, json
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(__file__))
import flib as L

ROOT = L.ROOT; RES = L.RES_DIR
SB = np.array([0.5, 1, 2, 3, 5, 8, 12, 20, 50, 1e4])
TB = np.array([1, 2, 4, 8, 15, 30, 60, 120, 240.0])
RATE_PUB = 2e-2            # per hour, Delta J >= 0.01 mag, M4-M6 (Davenport et al. 2012, quoted above)
A_PUB = 10 ** (0.4 * 0.01) - 1
GROUPS = {"foreground dwarfs toward the LMC (colour- or Gaia-selected)": ("lmc", ("fg_colour", "fg_gaia")),
          "field dwarfs toward M13 (colour- or Gaia-selected)": ("m13", ("field_colour", "field_gaia")),
          "M13 main-sequence members": ("m13", ("m13_ms",)),
          "LMC field, unclassified (mostly LMC members)": ("lmc", ("lmc_or_unknown",)),
          "program 1092 field stars": ("s1092", ("field",)),
          "all light curves toward the LMC": ("lmc", None), "all light curves toward M13": ("m13", None), "all light curves of the program 1092 field": ("s1092", None)}
out = []
def say(*x):
    s = " ".join(str(v) for v in x); print(s); out.append(s)


def pois(n, cl=0.6827):
    a = 1 - cl
    return (0.0 if n == 0 else stats.chi2.ppf(a / 2, 2 * n) / 2), stats.chi2.ppf(1 - a / 2, 2 * n + 2) / 2


def main():
    inj = pd.read_parquet(os.path.join(RES, "injections_all.parquet"))
    inj["snr"] = inj.A_inj / inj.sigma0; inj["thm"] = inj.th_s_inj / 60.0
    eff = {}
    for (ds, date), g in inj.groupby(["ds", "date"]):
        pv = g.groupby([pd.cut(g.snr, SB), pd.cut(g.thm, TB)], observed=False).rec.agg(["mean", "count"])
        m = pv["mean"].unstack().values; n = pv["count"].unstack().values
        m = np.where(n >= 5, m, np.nan)
        eff[(ds, int(date))] = m
    targets = {ds: pd.read_parquet(os.path.join(ROOT, "work", "exoplanet", "targets", f"{ds}.parquet"), columns=["det", "date", "sid", "pop"]) for ds in ("lmc", "m13", "s1092")}
    AMP = [A_PUB, 0.02, 0.03, 0.05, 0.1, 0.2, 0.5, 1.0]
    TR = {"t_half 2-8 min": (1, 3), "t_half 8-30 min": (3, 5), "t_half 30-120 min": (5, 7)}
    rows = []
    for f in sorted(glob.glob(os.path.join(L.SEARCH_DIR, "*", "*.done"))):
        j = json.load(open(f)); ds, det, date = j["ds"], j["det"], int(j["date"])
        st = pd.read_parquet(f.replace(".done", "_stars.parquet")); st = st[st.qual]
        t = targets[ds]; t = t[(t.det == det) & (t.date == date)][["sid", "pop"]]
        st = st.merge(t, on="sid", how="left"); st["pop"] = st["pop"].fillna("not in target table")
        E = eff.get((ds, date))
        for pop, g in st.groupby("pop"):
            r = dict(ds=ds, det=det, date=date, pop=pop, n=len(g), span_h=j["span_h"], star_hours=len(g) * j["span_h"])
            for A in AMP:
                k = np.clip(np.searchsorted(SB, A / g.sigma.values) - 1, -1, len(SB) - 2)
                for lab, (a, b) in TR.items():
                    e = np.nanmean(E[:, a:b], axis=1) if E is not None else np.full(len(SB) - 1, np.nan)
                    ee = np.where(k >= 0, e[np.clip(k, 0, None)], 0.0)
                    r[f"effh_A{A:.4f}_{lab}"] = float(np.nansum(ee) * j["span_h"])
            rows.append(r)
    sh = pd.DataFrame(rows)
    sh.to_csv(os.path.join(RES, "effective_star_hours_by_set.csv"), index=False)
    cat = pd.read_csv(os.path.join(RES, "flare_catalogue.csv")) if os.path.exists(os.path.join(RES, "flare_catalogue.csv")) else pd.DataFrame(columns=["ds", "pop", "status"])
    ver = cat[cat.status.astype(str).str.startswith("flare candidate")] if len(cat) else cat
    summ = []
    say(f"published rate used: {RATE_PUB} per hour for Delta J >= 0.01 mag (fractional peak {A_PUB:.4f}) on M4-M6 dwarfs (Davenport et al. 2012, arXiv:1202.1902)")
    say("candidates counted: real-mode survivors that pass the pixel tests P1-P5 (status 'flare candidate')\n")
    for lab, (ds, popl) in GROUPS.items():
        g = sh[(sh.ds == ds) & (sh["pop"].isin(popl) if popl else True)]
        if not len(g): continue
        T = g.star_hours.sum(); n = int(((ver.ds == ds) & (ver["pop"].isin(popl) if popl else True)).sum()) if len(ver) else 0
        lo, hi = pois(n); lo95, hi95 = pois(n, 0.95)
        say(f"== {lab}: {int(g.n.sum())} light curves, {T:.5g} star-hours, verified flare candidates {n}")
        say(f"   raw rate {n / T:.3g} per star-hour (68 % Poisson {lo / T:.3g} to {hi / T:.3g}; 95 % {lo95 / T:.3g} to {hi95 / T:.3g}); one-sided 95 % upper limit {stats.chi2.ppf(0.95, 2 * n + 2) / 2 / T:.3g}")
        r = dict(group=lab, light_curves=int(g.n.sum()), star_hours=T, n_verified=n, rate=n / T, rate_lo68=lo / T, rate_hi68=hi / T, rate_ul95=stats.chi2.ppf(0.95, 2 * n + 2) / 2 / T)
        for c in [c for c in g.columns if c.startswith("effh_")]:
            r[c] = g[c].sum()
        for tl in TR:
            say("   effective star-hours, " + tl + ": " + ", ".join(f"A={A:.3g}: {g[f'effh_A{A:.4f}_{tl}'].sum():.4g}" for A in AMP))
        e1 = g[f"effh_A{A_PUB:.4f}_t_half 2-8 min"].sum()
        if "dwarfs" not in lab:          # the published rate refers to M dwarfs; no expected number for the other groups
            r["n_expected_low"] = np.nan; r["n_expected_high"] = np.nan; summ.append(r); continue
        say(f"   expected number at the published rate if every star were an M4-M6 dwarf: between {RATE_PUB * e1:.3g} "
            f"(= {RATE_PUB} x {e1:.4g} effective star-hours for flares exactly at Delta J = 0.01 mag, t_half 2-8 min) and {RATE_PUB * T:.4g} (= {RATE_PUB} x {T:.5g} star-hours, if every such flare were detectable)")
        r["n_expected_low"] = RATE_PUB * e1; r["n_expected_high"] = RATE_PUB * T
        summ.append(r)
    pd.DataFrame(summ).to_csv(os.path.join(RES, "effective_star_hours.csv"), index=False)
    open(os.path.join(RES, "rate_summary.txt"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
