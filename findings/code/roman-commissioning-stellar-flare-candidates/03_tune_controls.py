#!/usr/bin/env python
"""Threshold check on CONTROL modes only (inv, invrev, scr) of detector wfi01 (LMC and M13, both dates).
Reads no real-mode and no time-reversed-mode file.  Prints the control cut flow for the provisional thresholds and
the number of control survivors as a function of (S_trig, dchi2_min).

Usage: 03_tune_controls.py  -> work/flare/tune_controls_<UTC>.txt
"""
import os, sys, time, glob
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import flib as L

CTRL = ("inv", "invrev", "scr")
C = L.load_cuts()
out = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

say("control-only threshold check,", time.strftime("%Y-%m-%dT%H:%MZ", time.gmtime()))
say("provisional cuts:", {k: v for k, v in C.items() if not k.startswith("_")})
tabs = {}
for ds in ("lmc", "m13"):
    for date in (0, 1):
        for mode in CTRL:
            f = os.path.join(L.SEARCH_DIR, ds, f"wfi01_d{date}_{mode}.parquet")
            if not os.path.exists(f): say("missing", f); continue
            d = pd.read_parquet(f)
            if not len(d): continue
            d, names = L.apply_cuts(d, C)
            tabs[(ds, date, mode)] = d
            cum = np.ones(len(d), bool); row = []
            for n in names:
                cum &= d[n].values; row.append(int(cum.sum()))
            say(f"{ds} d{date} {mode:7s} evaluated {len(d):6d} | cumulative " + " ".join(f"{n[3:]}:{v}" for n, v in zip(names, row)))
say("\ncontrol survivors (all cuts) on wfi01 versus (S_trig, dchi2_min); columns: lmc d0, lmc d1, m13 d0, m13 d1, each inv/invrev/scr")
for St in (6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 10.0):
    for dc in (40, 60, 80, 100):
        C2 = dict(C, S_trig=St, dchi2_min=dc)
        cells = []
        for ds in ("lmc", "m13"):
            for date in (0, 1):
                v = []
                for mode in CTRL:
                    d = tabs.get((ds, date, mode))
                    v.append("-" if d is None else str(int(L.apply_cuts(d, C2)[0].pass_all.sum())))
                cells.append("/".join(v))
        say(f"S_trig {St:4.1f} dchi2 {dc:3d}: " + "   ".join(cells))
say("\nscaled shape cut F4 (dchi2_rev >= max(9, fr*dchi2), dchi2_sym >= max(4, fs*dchi2)) at the provisional S_trig, dchi2_min; same columns")
for fr, fs in ((0.0, 0.0), (0.1, 0.05), (0.15, 0.08), (0.2, 0.1), (0.25, 0.12)):
    C2 = dict(C, dchi2_rev_frac=fr, dchi2_sym_frac=fs)
    cells = []
    for ds in ("lmc", "m13"):
        for date in (0, 1):
            v = []
            for mode in CTRL:
                d = tabs.get((ds, date, mode))
                v.append("-" if d is None else str(int(L.apply_cuts(d, C2)[0].pass_all.sum())))
            cells.append("/".join(v))
    say(f"fr {fr:4.2f} fs {fs:4.2f}: " + "   ".join(cells))
# which cut removes the control survivors that pass everything else (leave-one-out), provisional thresholds
say("\nleave-one-out: control events passing all cuts but one (provisional thresholds), summed over the wfi01 control tables")
tot = {}
for key, d in tabs.items():
    names = [f"ok_F{i}" for i in range(9)]
    for n in names:
        oth = np.ones(len(d), bool)
        for m in names:
            if m != n: oth &= d[m].values
        tot[n] = tot.get(n, 0) + int(oth.sum())
say(tot)
# distribution of the survivors' key quantities (controls only)
for key, d in tabs.items():
    s = d[d.pass_all]
    if len(s):
        say(f"\n{key}: control survivors"); say(s[["sid", "mag", "S", "dchi2", "a", "th", "tp", "n_run", "dchi2_rev", "dchi2_sym", "sig_ratio", "S_opp_else", "ap_snr", "ap_ratio"]].round(2).to_string())
fn = os.path.join(L.WORK, "tune_controls_" + time.strftime("%Y%m%dT%H%MZ", time.gmtime()) + ".txt")
open(fn, "w").write("\n".join(out) + "\n"); print("wrote", fn)
