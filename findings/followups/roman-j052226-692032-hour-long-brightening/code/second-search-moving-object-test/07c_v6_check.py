#!/usr/bin/env python
"""Vetting test V6 (moving object), amendment of 2026-12-12 (see cuts.json history): re-test of survivors that
fail only the half-shift part of V6 (the centroid of the mean difference image moves between the first and the
second half of the in-event exposures).

Why: the difference images use reference frames whose sub-pixel position agrees within 0.15 pixel.  A residual
displacement d between a frame and its reference leaves the star's own dipole, which moves the centroid of the
positive difference by about d x (star flux / event flux): 0.1 pixel becomes 1 pixel for a 10 percent event.
When d changes with time across the event the frozen test reads it as motion.  07b_halfshift_diag.py shows this
for the positive control: a neighbour 8 pixels away, which has no event, is displaced by the same amount.

The catalogue PSF centroid of the star is measured in every exposure without any reference frame.  If the excess
light really moved by s between the halves, that centroid would move by s x f / (1 + f), f = mean in-event
excess / star flux.  Rule:
  - shift-and-stack part of V6 failed                      -> fail (unchanged)
  - half-shift percentile <= 97.5                          -> pass (unchanged)
  - otherwise: catalogue centroid shift between the halves >= 3 sigma on either axis -> fail;
               below 3 sigma on both axes while the shift predicted from the half shift is >= 3 sigma -> pass
               ("half shift not seen in the catalogue centroid");  else undetermined.
Needs no pixels.   07c_v6_check.py --label E --list work/lmcshort/results/vetlist_E.csv [--sign 1]
Output: work/lmcshort/results/v6_check_{label}.csv"""
import os, sys, argparse, importlib, warnings
import numpy as np, pandas as pd
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lcsearch import *
ap = argparse.ArgumentParser(); ap.add_argument("--label", required=True); ap.add_argument("--list", required=True); ap.add_argument("--sign", type=int, default=1)
a = ap.parse_args()
RES = os.path.join(WORK, "results"); VET = os.path.join(WORK, "vet"); SEARCH = os.path.join(WORK, "search")
V = pd.read_csv(os.path.join(VET, f"vet_summary_{a.label}.csv")); L = pd.read_csv(a.list)
rows = []
for v in V.itertuples():
    if not hasattr(v, "half_shift_pix") or not np.isfinite(getattr(v, "half_shift_pix", np.nan)):
        rows.append(dict(det=v.det, date=v.date, sid=v.sid, V6_amended=None, V6_note="no half-shift measurement")); continue
    ev = L[(L.det == v.det) & (L.date == v.date) & (L.sid == v.sid)].iloc[0]
    S = load_set(v.det, int(v.date), names=("dx", "dy")); ref = S["ref"]; ne = len(S["t"]); ti = np.arange(ne, dtype="f8")
    ep = pd.read_csv(os.path.join(SEARCH, f"{v.det}_d{int(v.date)}_epochs.csv")); okexp = ~ep.bad.values
    st = pd.read_parquet(os.path.join(SEARCH, f"{v.det}_d{int(v.date)}_stars.parquet"), columns=["sid", "fstar"]); fstar = float(st.fstar[st.sid == v.sid].iloc[0])
    row = int(ref[ref.sid == v.sid].index[0])
    sh = pspl_excess(ti, ev.i0, ev.tE, ev.u0) / (pspl_A(ev.u0) - 1); inev = sh >= 0.5; base = sh < 0.1
    o = dict(det=v.det, date=int(v.date), sid=int(v.sid), half_shift_pix=v.half_shift_pix, half_shift_percentile=v.half_shift_percentile)
    f = abs(v.dF_diff_nJy) * float(sh[inev].mean()) / fstar if fstar > 0 else np.nan
    o["excess_over_star"] = f; o["predicted_catalogue_shift_pix"] = v.half_shift_pix * f / (1 + a.sign * f) if np.isfinite(f) else np.nan
    sig = []
    for c in ("dx", "dy"):
        d = np.array(S[c][row], "f8"); g = np.isfinite(d) & okexp; idx = np.where(g & inev)[0]; h = len(idx) // 2
        if h < 3 or (g & base).sum() < 20: o[f"cat_{c}_shift"] = np.nan; o[f"cat_{c}_err"] = np.nan; continue
        s1 = 1.4826 * np.median(np.abs(d[g & base] - np.median(d[g & base])))
        o[f"cat_{c}_shift"] = float(np.median(d[idx[h:]]) - np.median(d[idx[:h]])); o[f"cat_{c}_err"] = float(1.2533 * s1 * np.sqrt(1.0 / h + 1.0 / (len(idx) - h)))
        sig.append(abs(o[f"cat_{c}_shift"]) / o[f"cat_{c}_err"])
    stack_ok = not (getattr(v, "mover_best_snr", 0) >= 6 and getattr(v, "mover_flux_ratio", 0) >= 0.3) if a.sign > 0 else None
    o["V6_stack_part_ok"] = stack_ok; o["V6_half_shift_part_ok"] = bool(v.half_shift_percentile <= 97.5)
    if stack_ok is False: o["V6_amended"] = False; o["V6_note"] = "shift-and-stack finds a moving source"
    elif o["V6_half_shift_part_ok"]: o["V6_amended"] = True if stack_ok else None; o["V6_note"] = "passes as frozen" if stack_ok else "half shift passes; shift-and-stack not run for dimmings"
    elif len(sig) < 2: o["V6_amended"] = None; o["V6_note"] = "half shift fails; catalogue centroid not measurable"
    elif max(sig) >= 3: o["V6_amended"] = False; o["V6_note"] = f"half shift fails and the catalogue centroid moves between the halves ({max(sig):.1f} sigma)"
    elif o["predicted_catalogue_shift_pix"] >= 3 * max(o["cat_dx_err"], o["cat_dy_err"]):
        o["V6_amended"] = True; o["V6_note"] = (f"half shift of {v.half_shift_pix:.2f} pix is not seen in the catalogue centroid: predicted {o['predicted_catalogue_shift_pix']:.3f} pix, measured "
                                                 f"{o['cat_dx_shift']:+.4f} +- {o['cat_dx_err']:.4f} and {o['cat_dy_shift']:+.4f} +- {o['cat_dy_err']:.4f}; attributed to frame-to-reference displacement")
    else: o["V6_amended"] = None; o["V6_note"] = "half shift fails; the catalogue centroid could not have shown the predicted shift"
    rows.append(o)
T = pd.DataFrame(rows); T.to_csv(os.path.join(RES, f"v6_check_{a.label}.csv"), index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 200)
print(T.round(4).to_string(index=False))
