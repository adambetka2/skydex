#!/usr/bin/env python
"""Latent-image (persistence) test.  The same file serves program 1018 (code/lmcshort) and program 1055
(code/m13); it takes paths from the `common` and `lcsearch` modules next to it.

Background (project note of 2026-12-12 04:30 UTC, found by the transient search in program 1084): a star that
saturates a detector pixel leaves a latent image at that pixel in the next exposure, about 1.2e-4 of the star's
flux, and about 0.19 of that one exposure later.  When the telescope moves between exposures the latent falls
on another sky position and can imitate a brief brightening or a source seen on one date only.

What is tested, for each target (detector, date, star id; optionally an event window):
  L1 geometry.  The sequences used here step by a few pixels between exposures (measured from the alignment of
     the light-curve builder and reported per target).  A latent can reach the target's aperture only from a
     saturated star that lies within  reach = (largest two-exposure displacement during the window) +
     (aperture radius, 3.6 pixels = 0.4 arcsec) + 2 pixels  of the target.  Listed: the nearest star that is
     flagged saturated in the catalogue (in more than 20 percent of the exposures) or brighter than AB 18 in
     PSF or Kron flux, its distance and magnitude, and whether it is inside the reach.
  L2 catalogue prediction, per exposure i of the window: every such star whose position in exposure i-1 or i-2
     lies within 6 pixels of the target's position in exposure i (the radius of the project's reference check)
     contributes 1.2e-4 x F (one exposure back) or 0.19 x 1.2e-4 x F (two back) to an upper bound of the latent
     flux in the aperture.  Given: the largest bound inside the window, the mean inside minus the mean outside
     (what could imitate an event), each as a fraction of the target's flux.
  L3 pixels, if cutouts of the target are cached (07_vet.py and the periodic vetting cache 25 x 25 pixel
     cutouts with data-quality flags): the smallest distance from the target to a pixel carrying the SATURATED
     flag in any cached exposure, and, where exposures i-1 and i-2 are both cached, the flux that was on the
     target's aperture pixels in those exposures times the latent fractions (an upper bound that does not rely
     on the catalogue).
  L4 sequence.  Whether the window starts within the first two exposures of the date or within two exposures
     after a gap of more than three cadences (a slew or a pointing change), and the step sizes at the start.
Verdict: "latent excluded" if the window does not start at a sequence start and either (a) no saturated or
bright star and no saturated pixel is inside the reach, or (b) one is, but the upper bound of the latent flux
(catalogue bound with a safety factor 2, the target's own latent if it is bright, and the pixel bound where
available) is below 10 percent of the event amplitude (below 1 percent of the target flux when no amplitude is
given); otherwise "latent NOT excluded" with the reason.  Where the cutout cache holds no flags a pixel above
4e4 nJy is taken as saturated.

  latent.py --list targets.csv --label NAME [--amp-col COL] [--search DIR]
     targets.csv: det, date, sid; optional i_lo, i_hi (exposure indices of the window) or the point-lens
     columns i0, tE, u0, hwhm of the search (window = fitted shape above half maximum, widened by 2 exposures);
     optional column with the event amplitude in nJy (--amp-col) or a column amp_frac (fraction of the flux).
     Without a window all exposures are used.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_k] = "1"
import sys, glob, argparse, warnings
import numpy as np, pandas as pd
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lcsearch import *
from imginj import positions
from pixlib import CUTDIR
L1F, L2F = 1.2e-4, 0.19 * 1.2e-4
R_AP, R_REF, SAT_BIT = 3.6, 6.0, 1
SAT_NJY = 4.0e4        # pixel value (nJy per pixel) above which a pixel is taken as saturated when the cutout cache holds no flags (measured on the
                       # detector strips of both programs: unflagged pixels reach 3.0e4 (program 1018) and 4.3e4 (program 1055) at the 99.99th percentile; the median flagged pixel has 1.4e4 and 2.8e4)
SAFETY = 2.0           # the catalogue flux of a saturated star is a lower estimate; the catalogue bound is multiplied by this
RES = os.path.join(WORK, "results")
_sets = {}


def get_set(det, date):
    if (det, date) not in _sets:
        _sets.clear()
        _sets[(det, date)] = load_set(det, date, names=("dx", "dy", "iflag"))
    return _sets[(det, date)]


def one(r, amp_col):
    det, date, sid = r["det"], int(r["date"]), int(r["sid"])
    S = get_set(det, date); ref, inf, t = S["ref"], S["inf"], S["t"]; ne = len(t)
    row = int(ref[ref.sid == sid].index[0])
    x, y = ref.x_psf.values, ref.y_psf.values
    Ft = float(ref.psf_flux.values[row])
    o = dict(det=det, date=date, sid=sid, ra=float(ref.ra.values[row]), dec=float(ref.dec.values[row]), f146=float(ab_mag(max(Ft, 1e-3))), n_exp=ne)
    # window
    if "i_lo" in r and np.isfinite(r.get("i_lo", np.nan)):
        win = (np.arange(ne) >= r["i_lo"]) & (np.arange(ne) <= r["i_hi"])
    elif "i0" in r and np.isfinite(r.get("i0", np.nan)) and np.isfinite(r.get("tE", np.nan)):
        sh = pspl_excess(np.arange(ne, dtype="f8"), r["i0"], r["tE"], r["u0"]) / (pspl_A(r["u0"]) - 1)
        k = np.where(sh >= 0.5)[0]
        if not len(k): k = np.array([int(np.clip(round(r["i0"]), 0, ne - 1))])
        win = (np.arange(ne) >= k.min() - 2) & (np.arange(ne) <= k.max() + 2)
    else:
        win = np.ones(ne, bool)
    iw = np.where(win)[0]; o.update(window_first=int(iw.min()), window_last=int(iw.max()), window_all=bool(win.all()))
    # steps
    sx, sy = inf.sx.values, inf.sy.values
    st1 = np.r_[0, np.hypot(np.diff(sx), np.diff(sy))]; st2 = np.r_[0, 0, np.hypot(sx[2:] - sx[:-2], sy[2:] - sy[:-2])]
    o.update(step1_median_pix=float(np.median(st1[1:])), step1_max_in_window_pix=float(st1[iw].max()), step2_max_in_window_pix=float(st2[iw].max()))
    reach = max(st1[iw].max(), st2[iw].max()) + R_AP + 2.0; o["reach_pix"] = float(reach)
    # bright and saturated stars near the target
    d = np.hypot(x - x[row], y - y[row]); near = np.where((d < 60) & (np.arange(len(x)) != row))[0]
    F = np.maximum(ref.psf_flux.values, ref.kron_flux.values)
    ifl = np.asarray(S["iflag"][np.sort(np.r_[near, row])]); order = np.sort(np.r_[near, row])
    satf = dict(zip(order, ((((ifl >> SAT_BIT) & 1).astype(bool)) & (ifl != 65535)).mean(1)))
    o["target_saturated_fraction"] = float(satf[row])
    br = np.array([j for j in near if satf[j] > 0.2 or F[j] > 2.291e5])                     # AB 18 = 2.29e5 nJy
    if len(br):
        j = br[np.argmin(d[br])]
        o.update(n_bright_within_60pix=int(len(br)), nearest_bright_pix=float(d[j]), nearest_bright_ab=float(ab_mag(F[j])), nearest_bright_satfrac=float(satf[j]),
                 brightest_within_reach_ab=float(ab_mag(F[br[d[br] < reach]].max())) if (d[br] < reach).any() else np.nan)
    else:
        o.update(n_bright_within_60pix=0, nearest_bright_pix=np.nan, nearest_bright_ab=np.nan, nearest_bright_satfrac=np.nan, brightest_within_reach_ab=np.nan)
    geo_ok = not (len(br) and (d[br] < reach).any())
    # L2 catalogue prediction per exposure
    pred = np.zeros(ne)
    if len(br):
        Xt, Yt = positions(S, np.array([row])); Xb, Yb = positions(S, br)
        for b, frac in ((1, L1F), (2, L2F)):
            dd = np.hypot(Xb[:, :-b] - Xt[0, b:][None, :], Yb[:, :-b] - Yt[0, b:][None, :])            # star in exposure i-b against target in exposure i
            pred[b:] += (frac * F[br][:, None] * (dd < R_REF)).sum(0)
    pred *= SAFETY
    # the target's own latent (it falls within the aperture because the steps are smaller than the aperture): matters only if the target is bright
    Fself = max(Ft, float(ref.kron_flux.values[row]) if np.isfinite(ref.kron_flux.values[row]) else 0.0)
    self_b = SAFETY * (L1F + L2F) * Fself if (satf[row] > 0.2 or Ft > 2.291e5) else 0.0
    o["self_latent_bound_nJy"] = float(self_b)
    o.update(pred_latent_max_in_window_nJy=float(pred[iw].max()), pred_latent_mean_in_minus_out_nJy=float(pred[iw].mean() - (pred[~win].mean() if (~win).any() else 0.0)),
             n_exp_in_window_with_predecessor=int((pred[iw] > 0).sum()), target_flux_nJy=Ft)
    o["pred_latent_max_over_target_flux"] = o["pred_latent_max_in_window_nJy"] / Ft if Ft > 0 else np.nan
    amp = float(r[amp_col]) if amp_col and amp_col in r and np.isfinite(r[amp_col]) else np.nan
    if not np.isfinite(amp) and "amp_frac" in r and np.isfinite(r["amp_frac"]): amp = float(r["amp_frac"]) * Ft        # amplitude given as a fraction of the flux
    o["event_amplitude_nJy"] = amp
    lim = 0.1 * abs(amp) if np.isfinite(amp) else 0.01 * Ft
    o["limit_nJy"] = float(lim)
    l2_ok = (o["pred_latent_max_in_window_nJy"] + self_b) < lim
    # L3 pixels from cached cutouts
    fs = sorted(glob.glob(os.path.join(CUTDIR, f"cut_{det}_d{date}_{sid}.npz")) + glob.glob(os.path.join(CUTDIR, f"cut_{det}_d{date}_{sid}_*.npz")))
    o.update(n_cached_exposures=0, cache_has_flags=False, min_dist_saturated_pixel_pix=np.nan, n_cached_with_saturated_within_reach=0, pix_pred_latent_max_nJy=np.nan, n_exp_with_both_predecessors_cached=0)
    pix_ok = None; pix_geo = None
    if fs:
        have = np.zeros(ne, bool); dmin = np.inf; nreach = np.zeros(ne, bool); ppred = np.full(ne, np.nan); flags = False
        for f in fs:                                          # each cache file on its own (they may differ in cutout size and in the exposures held)
            z = np.load(f, allow_pickle=True)
            if len(z["zp"]) != ne: continue
            g = np.isfinite(z["zp"]) & np.isfinite(z["data"]).reshape(ne, -1).any(1)
            if not g.any(): continue
            D, Q, X0, Y0, PX, PY, ZP = z["data"], z["dq"], z["x0"], z["y0"], z["px"], z["py"], z["zp"]
            hh = D.shape[1]; yy, xx = np.mgrid[0:hh, 0:hh]; flags |= bool((Q[g] != 0).any())
            for i in np.where(g)[0]:
                sat = ((Q[i] >> SAT_BIT) & 1).astype(bool) | (np.nan_to_num(D[i] * ZP[i]) > SAT_NJY)
                if sat.any():
                    dm = np.hypot(xx[sat] - PX[i], yy[sat] - PY[i]).min(); dmin = min(dmin, dm); nreach[i] |= dm < reach
            for i in iw:
                if i < 2 or not (g[i] and g[i - 1] and g[i - 2]): continue
                gx = X0[i] + PX[i]; gy = Y0[i] + PY[i]                                              # detector pixel of the target in exposure i
                tot = 0.0
                for b, frac in ((1, L1F), (2, L2F)):
                    w = np.hypot(xx - (gx - X0[i - b]), yy - (gy - Y0[i - b])) <= R_AP
                    if w.sum() < 30: tot = np.nan; break
                    im = D[i - b] * ZP[i - b]; bg = np.nanmedian(im)
                    tot += frac * max(float(np.nansum((im - bg)[w])), 0.0)
                if np.isfinite(tot): ppred[i] = np.nanmax([ppred[i], tot])
            have |= g
        if have.any():
            o.update(n_cached_exposures=int(have.sum()), cache_has_flags=flags, min_dist_saturated_pixel_pix=float(dmin) if np.isfinite(dmin) else np.nan, n_cached_with_saturated_within_reach=int(nreach.sum()),
                     pix_pred_latent_max_nJy=float(np.nanmax(ppred)) if np.isfinite(ppred).any() else np.nan, n_exp_with_both_predecessors_cached=int(np.isfinite(ppred).sum()))
            pix_geo = not nreach.any()
            pix_ok = pix_geo if not np.isfinite(ppred).any() else bool(np.nanmax(ppred) < lim)
    # L4 sequence
    cad = np.median(np.diff(t)); gaps = np.where(np.diff(t) > 3 * cad)[0] + 1                               # index of the first exposure after a gap
    i1 = int(iw.min()); after_gap = [int(g) for g in gaps if 0 <= i1 - g <= 2]
    o.update(n_gaps_over_3_cadences=int(len(gaps)), window_starts_within_2_of_sequence_start=bool(i1 <= 2 and not win.all()), window_starts_within_2_after_gap=bool(len(after_gap) > 0 and not win.all()),
             step_into_window_pix=float(st1[i1]))
    seq_ok = not (o["window_starts_within_2_of_sequence_start"] or o["window_starts_within_2_after_gap"])
    o["L1_geometry_ok"] = bool(geo_ok); o["L2_catalogue_bound_ok"] = bool(l2_ok); o["L3_no_saturated_pixel_in_reach"] = pix_geo; o["L3_pixel_bound_ok"] = pix_ok; o["L4_sequence_ok"] = bool(seq_ok)
    bound = o["pred_latent_max_in_window_nJy"] + self_b
    if np.isfinite(o["pix_pred_latent_max_nJy"]): bound = max(bound, o["pix_pred_latent_max_nJy"])
    o["latent_bound_nJy"] = float(bound)
    clean = geo_ok and self_b == 0 and pix_geo is not False
    pix_bound_bad = bool(np.isfinite(o["pix_pred_latent_max_nJy"]) and o["pix_pred_latent_max_nJy"] >= lim)
    unaccounted = bool(pix_geo is False and geo_ok and self_b == 0 and not np.isfinite(o["pix_pred_latent_max_nJy"]))
    if not seq_ok: v = "latent NOT excluded: the window starts at a sequence start or after a gap"
    elif clean: v = "latent excluded: no saturated or bright star" + (" and no saturated pixel" if pix_geo else "") + f" within the reach of {reach:.1f} pixels" + ("" if pix_geo is not None else " (catalogue level only: no cached cutouts)")
    elif l2_ok and not pix_bound_bad and not unaccounted:
        v = f"latent excluded by amount: a saturated or bright star is within the reach, but the bound of {bound:.1f} nJy is below the limit of {lim:.1f} nJy"
    else:
        why = []
        if not l2_ok: why.append(f"catalogue bound {o['pred_latent_max_in_window_nJy'] + self_b:.0f} nJy not below the limit {lim:.0f} nJy")
        if pix_bound_bad: why.append(f"pixel bound {o['pix_pred_latent_max_nJy']:.0f} nJy not below the limit {lim:.0f} nJy")
        if unaccounted: why.append("saturated pixel within the reach that no catalogued star accounts for, and no preceding exposures cached to bound it")
        v = "latent NOT excluded: " + "; ".join(why)
    o["verdict"] = v
    return o


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--list", required=True); ap.add_argument("--label", required=True); ap.add_argument("--amp-col", default="")
    a = ap.parse_args()
    L = pd.read_csv(a.list).sort_values(["det", "date"]).reset_index(drop=True); rows = []
    for _, r in L.iterrows():
        try:
            o = one(r, a.amp_col)
        except Exception as ex:      # noqa
            o = dict(det=r["det"], date=int(r["date"]), sid=int(r["sid"]), verdict="NOT TESTED: " + repr(ex)[:120])
        if "name" in r: o["name"] = r["name"]
        rows.append(o)
    T = pd.DataFrame(rows); T = T[[c for c in ["name"] + [c for c in T.columns if c != "name"] if c in T.columns]]
    T.to_csv(os.path.join(RES, f"latent_{a.label}.csv"), index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 110)
    txt = [f"latent-image test, {len(T)} targets ({a.label}); latent fractions 1.2e-4 (one exposure back) and 0.19 of that (two back); aperture {R_AP} pixels",
           "verdicts: " + str(T.verdict.str.split(":").str[0].str.replace(" by amount", "").value_counts().to_dict()), "",
           T[[c for c in ("name", "det", "date", "sid", "f146", "window_first", "window_last", "step2_max_in_window_pix", "reach_pix", "nearest_bright_pix", "nearest_bright_ab", "latent_bound_nJy",
                          "limit_nJy", "n_cached_exposures", "min_dist_saturated_pixel_pix", "pix_pred_latent_max_nJy") if c in T]].round(2).to_string(index=False), "",
           T[[c for c in ("name", "det", "date", "sid", "verdict") if c in T]].to_string(index=False)]
    open(os.path.join(RES, f"latent_{a.label}.txt"), "w").write("\n".join(txt) + "\n"); print("\n".join(txt))
