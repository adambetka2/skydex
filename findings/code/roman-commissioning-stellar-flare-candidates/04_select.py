#!/usr/bin/env python
"""Apply the frozen cuts to every mode of every set; write cut-flow tables (real against each control at every
cut, per dataset and date) and the survivor lists.

Usage: 04_select.py [--modes real,inv,rev,invrev,scr]
Outputs in work/flare/results/: cutflow.csv, cutflow.txt, survivors_<mode>.csv, star_hours.csv, evaluated_<mode>.parquet
"""
import os, sys, glob, json, argparse
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import flib as L

RES = L.RES_DIR; os.makedirs(RES, exist_ok=True)
LAB = {"ok_F0": "F0 star quality (pre-trigger S>=6.5)", "ok_F1": "F1 trigger", "ok_F2": "F2 fit dchi2, amplitude", "ok_F3": "F3 resolved (>=3 consecutive, not one point)",
       "ok_F4": "F4 flare-shaped (beats reversed and symmetric)", "ok_F5": "F5 contained, baseline both sides", "ok_F6": "F6 quiet star",
       "ok_F7": "F7 second aperture", "ok_F8": "F8 simultaneity veto"}


def load_mode(mode):
    fs = sorted(glob.glob(os.path.join(L.SEARCH_DIR, "*", f"*_{mode}.parquet")))
    fs = [f for f in fs if os.path.exists(f.replace(f"_{mode}.parquet", ".done"))]          # finished sets only
    d = [pd.read_parquet(f) for f in fs]
    d = [x for x in d if len(x)]
    return pd.concat(d, ignore_index=True) if d else pd.DataFrame()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--modes", default=",".join(L.MODES)); a = ap.parse_args()
    C = L.load_cuts()
    out = []
    def say(*x):
        s = " ".join(str(v) for v in x); print(s); out.append(s)
    say("cuts:", json.dumps({k: v for k, v in C.items() if not k.startswith("_")}))
    # star-hours
    rows = []
    for f in sorted(glob.glob(os.path.join(L.SEARCH_DIR, "*", "*.done"))):
        j = json.load(open(f)); rows.append(j)
    sh = pd.DataFrame(rows)
    if len(sh):
        sh["star_hours"] = sh.nqual * sh.span_h
        g = sh.groupby(["ds", "date"]).agg(sets=("det", "count"), nstar=("nstar", "sum"), nqual=("nqual", "sum"), span_h=("span_h", "median"), star_hours=("star_hours", "sum")).reset_index()
        g.to_csv(os.path.join(RES, "star_hours.csv"), index=False)
        say("\nlight curves and star-hours searched (F0 quality stars):"); say(g.to_string(index=False))
        say(f"total: {int(g.nqual.sum())} light curves, {g.star_hours.sum():.4g} star-hours")
    flows = []
    for mode in a.modes.split(","):
        d = load_mode(mode)
        if not len(d): continue
        d, names = L.apply_cuts(d, C)
        d.to_parquet(os.path.join(RES, f"evaluated_{mode}.parquet"))
        for (ds, date), gdf in d.groupby(["ds", "date"]):
            cum = np.ones(len(gdf), bool)
            for n in names:
                cum &= gdf[n].values
                flows.append(dict(ds=ds, date=int(date), mode=mode, cut=LAB[n], n=int(cum.sum())))
        s = d[d.pass_all].sort_values(["ds", "date", "det", "sid"])
        s.to_csv(os.path.join(RES, f"survivors_{mode}.csv"), index=False)
        # events passing every cut but one (shows which cut decides)
        loo = {}
        for n in names:
            oth = np.ones(len(d), bool)
            for m in names:
                if m != n: oth &= d[m].values
            loo[n] = int((oth & ~d[n].values).sum())
        say(f"mode {mode}: events failing only one cut: " + ", ".join(f"{k[3:]}: {v}" for k, v in loo.items()))
    # the same selection under the frozen rule set (amendment 3: absolute opposite-sign test), for comparison
    C3 = dict(C, opp_frac=0.0); cmp_rows = []
    for mode in a.modes.split(","):
        d = load_mode(mode)
        if not len(d): continue
        d3, _ = L.apply_cuts(d, C3); d4, _ = L.apply_cuts(d, C)
        d3[d3.pass_all].to_csv(os.path.join(RES, f"survivors_frozen_{mode}.csv"), index=False)
        for (ds, date), g3 in d3.groupby(["ds", "date"]):
            g4 = d4[(d4.ds == ds) & (d4.date == date)]
            cmp_rows.append(dict(ds=ds, date=int(date), mode=mode, frozen_amendment3=int(g3.pass_all.sum()), amended_amendment4=int(g4.pass_all.sum())))
    cmpd = pd.DataFrame(cmp_rows); cmpd.to_csv(os.path.join(RES, "survivors_frozen_vs_amended.csv"), index=False)
    if len(cmpd):
        say("\nsurvivors under the frozen rules (amendment 3) / the amended rules (amendment 4, made after unblinding):")
        pv = cmpd.assign(v=cmpd.frozen_amendment3.astype(str) + " / " + cmpd.amended_amendment4.astype(str)).pivot(index=["ds", "date"], columns="mode", values="v")
        say(pv[[m for m in L.MODES if m in pv.columns]].to_string())
        t = cmpd.groupby("mode")[["frozen_amendment3", "amended_amendment4"]].sum(); say(t.reindex([m for m in L.MODES if m in t.index]).to_string())
    fl = pd.DataFrame(flows)
    fl.to_csv(os.path.join(RES, "cutflow.csv"), index=False)
    if len(fl):
        for (ds, date), gdf in fl.groupby(["ds", "date"]):
            pv = gdf.pivot(index="cut", columns="mode", values="n").reindex([LAB[k] for k in LAB])
            pv = pv[[m for m in L.MODES if m in pv.columns]]
            say(f"\n===== {ds} date {date}: events passing each cut cumulatively (real against controls)"); say(pv.to_string())
        tot = fl.groupby(["cut", "mode"]).n.sum().unstack().reindex([LAB[k] for k in LAB])
        tot = tot[[m for m in L.MODES if m in tot.columns]]
        say("\n===== all sets"); say(tot.to_string())
    open(os.path.join(RES, "cutflow.txt"), "w").write("\n".join(out) + "\n")
