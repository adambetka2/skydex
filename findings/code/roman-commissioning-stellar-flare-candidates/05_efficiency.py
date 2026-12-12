#!/usr/bin/env python
"""Injection and recovery: fraction of injected template flares that pass every cut (F0-F7; the simultaneity veto
F8 is not applied to injections) and are found at the injected time.

Usage: 05_efficiency.py
Outputs in work/flare/results/: injections_all.parquet, eff_<ds>_d<date>_amp_thalf.csv, eff_<ds>_d<date>_snr_thalf.csv,
eff_ed50_by_mag.csv, eff_cut_losses.csv, efficiency.txt, efficiency.png
"""
import os, sys, glob
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import flib as L

RES = L.RES_DIR; os.makedirs(RES, exist_ok=True)
C = L.load_cuts()
out = []
def say(*x):
    s = " ".join(str(v) for v in x); print(s); out.append(s)

fs = sorted(glob.glob(os.path.join(L.SEARCH_DIR, "*", "*_inj.parquet")))
d = pd.concat([pd.read_parquet(f) for f in fs], ignore_index=True)
d["qual"] = True
for c in ("fit_ok",):
    d[c] = d[c].fillna(False).astype(bool) if c in d else False
d["S"] = d.S_inj
d["sig_ratio"] = d.sig_ratio_i
e, names = L.apply_cuts(d, C, cluster=False)
e["matched"] = (np.abs(e.tp - e.tpk_idx_inj) <= np.maximum(3.0, e.th_cad_inj)).fillna(False)
e["rec"] = e.pass_F0_7 & e.matched
e["th_min_inj"] = e.th_s_inj / 60.0
e["ED_s_inj"] = L.TMPL_INT * e.A_inj * e.th_s_inj
e["snr_inj"] = e.A_inj / e.sigma0
e.to_parquet(os.path.join(RES, "injections_all.parquet"))
say(f"injections: {len(e)} in {len(fs)} sets; cuts: S_trig {C['S_trig']}, dchi2_min {C['dchi2_min']}")
AB = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]
TB = [1, 2, 4, 8, 15, 30, 60, 120, 240]
SB = [0.5, 1, 2, 3, 5, 8, 12, 20, 50, 1e4]
for (ds, date), g in e.groupby(["ds", "date"]):
    say(f"\n===== {ds} date {date}: {len(g)} injections, overall recovered fraction {g.rec.mean():.3f}")
    for col, bins, tag, lab in (("A_inj", AB, "amp", "peak amplitude (fraction of stellar flux)"), ("snr_inj", SB, "snr", "peak / per-exposure scatter")):
        pv = g.groupby([pd.cut(g[col], bins), pd.cut(g.th_min_inj, TB)], observed=False).rec.mean().unstack()
        pv.to_csv(os.path.join(RES, f"eff_{ds}_d{date}_{tag}_thalf.csv"))
        say(f"recovered fraction; rows {lab}, columns t_half (min)"); say(pv.round(2).to_string())
    # which cut loses injections that triggered at the right time
    tr = g[(g.S_inj >= C["S_trig"]) & g.matched]
    say(f"of {len(tr)} injections triggered (S >= S_trig) at the injected time, fraction passing each cut individually:")
    say("  " + "  ".join(f"{n[3:]} {tr[n].mean():.2f}" for n in names if n != "ok_F8"))
# equivalent duration at 50 % recovery versus magnitude (date with the best sampling per data set is listed separately)
rows = []
EDB = np.geomspace(1, 3e5, 28)
for (ds, date), g in e.groupby(["ds", "date"]):
    for m0 in np.arange(16.0, 26.0, 1.0):
        s = g[(g.mag0 >= m0) & (g.mag0 < m0 + 1.0)]
        if len(s) < 300: continue
        for tlo, thi in ((1, 240), (2, 10), (10, 60), (60, 240)):
            ss = s[(s.th_min_inj >= tlo) & (s.th_min_inj < thi)]
            if len(ss) < 150: continue
            f = ss.groupby(pd.cut(ss.ED_s_inj, EDB), observed=False).rec.agg(["mean", "count"])
            x = np.sqrt(EDB[:-1] * EDB[1:]); y = f["mean"].values; n = f["count"].values
            ok = n >= 8
            ed50 = np.nan; ed90max = np.nan
            xs, ys = x[ok], y[ok]
            for i in range(1, len(xs)):
                if ys[i - 1] < 0.5 <= ys[i]:
                    ed50 = float(np.exp(np.interp(0.5, [ys[i - 1], ys[i]], [np.log(xs[i - 1]), np.log(xs[i])]))); break
            rows.append(dict(ds=ds, date=date, mag_lo=m0, mag_hi=m0 + 1, th_lo_min=tlo, th_hi_min=thi, n=len(ss), sigma_med=float(ss.sigma0.median()),
                             ED50_s=ed50, plateau=float(np.nanmax(ys)) if len(ys) else np.nan))
ed = pd.DataFrame(rows); ed.to_csv(os.path.join(RES, "eff_ed50_by_mag.csv"), index=False)
say("\nequivalent duration (s) at 50 % recovery by magnitude (blank = never reaches 50 %); plateau = highest recovered fraction in any ED bin")
say(ed.round(3).to_string(index=False))
open(os.path.join(RES, "efficiency.txt"), "w").write("\n".join(out) + "\n")
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    keys = sorted(e.groupby(["ds", "date"]).groups)
    fig, axs = plt.subplots(1, len(keys), figsize=(4.6 * len(keys), 4.0), squeeze=False)
    for ax, (ds, date) in zip(axs[0], keys):
        g = e[(e.ds == ds) & (e.date == date)]
        pv = g.groupby([pd.cut(g.snr_inj, SB), pd.cut(g.th_min_inj, TB)], observed=False).rec.mean().unstack()
        im = ax.imshow(pv.values, origin="lower", aspect="auto", vmin=0, vmax=1, cmap="viridis")
        ax.set_xticks(range(len(TB) - 1)); ax.set_xticklabels([f"{TB[i]}-{TB[i + 1]}" for i in range(len(TB) - 1)], rotation=60, fontsize=7)
        ax.set_yticks(range(len(SB) - 1)); ax.set_yticklabels([f"{SB[i]:g}-{SB[i + 1]:g}" if SB[i + 1] < 1e3 else f">{SB[i]:g}" for i in range(len(SB) - 1)], fontsize=7)
        for (i, j), v in np.ndenumerate(pv.values):
            if np.isfinite(v): ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6, color="w" if v < 0.6 else "k")
        ax.set_title(f"{ds} date {date}", fontsize=9); ax.set_xlabel("t_half (min)"); ax.set_ylabel("peak / per-exposure scatter")
    fig.suptitle("Recovered fraction of injected template flares (all cuts)", fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(RES, "efficiency.png"), dpi=110)
except Exception as ex:
    print("figure failed", ex)
