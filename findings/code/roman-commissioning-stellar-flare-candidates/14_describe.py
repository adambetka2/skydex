#!/usr/bin/env python
"""Descriptive, POST-HOC statistics for the survivors of every mode (not cuts; written after unblinding).

 rise_cad    cadences from the last point below 20 % of the peak to the first point at or above 80 % of it, on the
             3-point running median of the baseline-subtracted light curve in the mode's frame
 decay_cad   cadences from the peak to the first point below 50 % of it
 n_ctrl_ge_<mode>  number of survivors of that control mode, in the same data set and date, with dchi2 at least as
             large as this event's (how the event ranks against the controls)
 xdet_n      number of survivors of the same mode on OTHER detectors of the same date whose peak is within +-3
             exposures (a simultaneity check across detectors; the registered veto F8 works within a detector)

Usage: 14_describe.py  -> <results>/described_<mode>.csv, describe.txt
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import flib as L
RES = L.RES_DIR
out = []
def say(*x):
    s = " ".join(str(v) for v in x); print(s); out.append(s)

_lc = {}
def lcfile(ds, det, date):
    k = (ds, det, int(date))
    if k not in _lc:
        _lc.clear(); _lc[k] = dict(np.load(os.path.join(L.SEARCH_DIR, ds, f"{det}_d{int(date)}_lc.npz")))
    return _lc[k]


def shape(c):
    Z = lcfile(c.ds, c.det, c.date); j = np.flatnonzero(Z["sid"] == c.sid)
    if not len(j): return np.nan, np.nan, np.nan
    y = L.to_mode(Z["r"][j[0]].astype("f8"), c["mode"], Z["perm"])
    ne = len(y); i = np.arange(ne)
    base = (c.b0 + c.b1 * (i - c.tp)) * c.sigma if np.isfinite(c.b0) else 0.0
    # the fitted baseline is b0 + b1 (t - mean t of window); using tp instead of the window mean shifts the level by b1 x offset,
    # small against the peak for every survivor; recentre on the 12 points before the fitted onset
    d = y - base
    on = int(max(0, np.floor(c.tp - c.th) - 1)); pre = d[max(0, on - 12):on]
    if np.isfinite(pre).sum() >= 4: d = d - np.nanmedian(pre)
    v = np.isfinite(d); iv = i[v]; dv = d[v]
    if len(dv) < 10: return np.nan, np.nan, np.nan
    sm = np.median(np.stack([np.r_[dv[0], dv[:-1]], dv, np.r_[dv[1:], dv[-1]]]), axis=0)
    w = np.flatnonzero((iv >= c.tp - 3) & (iv <= c.tp + max(3, c.th)))
    if not len(w): return np.nan, np.nan, np.nan
    k = w[int(np.argmax(sm[w]))]; P = sm[k]
    if P <= 0: return np.nan, np.nan, np.nan
    b = k
    while b > 0 and sm[b] >= 0.2 * P: b -= 1
    a = b
    while a < k and sm[a] < 0.8 * P: a += 1
    e = k
    while e < len(sm) - 1 and sm[e] >= 0.5 * P: e += 1
    return float(iv[a] - iv[b]), float(iv[e] - iv[k]), float(P)


def main():
    S = {}
    for m in L.MODES:
        f = os.path.join(RES, f"classified_{m}.csv")
        if os.path.exists(f) and os.path.getsize(f) > 5: S[m] = pd.read_csv(f)
    for m, s in S.items():
        if not len(s): continue
        r = [shape(c) for _, c in s.iterrows()]
        s["rise_cad"] = [x[0] for x in r]; s["decay_cad"] = [x[1] for x in r]; s["peak_frac_smooth"] = [x[2] for x in r]
        for cm in ("inv", "rev", "invrev", "scr"):
            q = S.get(cm)
            s[f"n_ctrl_ge_{cm}"] = [int(((q.ds == c.ds) & (q.date == c.date) & (q.dchi2 >= c.dchi2)).sum()) if q is not None and len(q) else 0 for _, c in s.iterrows()]
        s["xdet_n"] = [int(((s.ds == c.ds) & (s.date == c.date) & (s.det != c.det) & (np.abs(s.tp_orig - c.tp_orig) <= 3)).sum()) if np.isfinite(c.tp_orig) else 0 for _, c in s.iterrows()]
        s.to_csv(os.path.join(RES, f"described_{m}.csv"), index=False)
        say(f"\n== mode {m}: {len(s)} survivors")
        say(s.sort_values("dchi2", ascending=False)[["name", "mag", "class", "S", "dchi2", "a", "th", "tp_orig", "n_run", "rise_cad", "decay_cad", "peak_frac_smooth", "n_ctrl_ge_inv", "n_ctrl_ge_rev", "n_ctrl_ge_invrev", "n_ctrl_ge_scr", "xdet_n"]].round(3).to_string(index=False))
    open(os.path.join(RES, "describe.txt"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
