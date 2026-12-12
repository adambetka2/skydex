#!/usr/bin/env python
"""Step 7 (LMC, program 1018; code/m13/07_vet.py with the difference imaging replaced by phase-matched
references, imginj.diff_phase_matched, because both LMC dates are dithered and the first one drifts):
vetting of short events - catalogue checks plus pixel-level verification from the calibrated images
(range-request cutouts; see pixlib.py).

For each event (rows of a CSV with det, date, sid and either the PSPL fit i0/tE/u0 or the flare fit
fl_i1/fl_tau; --sign -1 for dips):
  V1  centroid shift of the catalogue PSF position during the event,
  V2  catalogued neighbours within 3 arcsec: same-shape signal of either sign,
  V3  DQ / PSF-fit flags inside and outside the event,
  V4  pixel level: aperture photometry on the cutouts and difference photometry (reference = out-of-event
      frames at the same sub-pixel position, no interpolation): amplitude of the same shape, stacked
      in-event difference image, its centroid and concentration (cosmic ray / hot pixel test),
      whether it follows the star (dithered date),
  V5  the same star on the other date: flux, variability,
  V6  moving-object test: (a) drift of the difference-image centroid across the event, (b) shift-and-stack
      search of the difference images before and after the event for a point source of the event's flux
      moving on a straight track through the star.
  V7  fixed-detector-pixel test (imginj.pixel_stats).
Outputs (work/lmcshort/vet/): vet_{label}_{det}_d{date}_{sid}.png, vet_summary_{label}.csv

  07_vet.py --list work/lmcshort/results/survivors_E_real.csv --label E
"""
import os, sys, json, argparse, warnings, glob
import numpy as np, pandas as pd
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__))
from lcsearch import *
from pixlib import *
import imginj as IJ

RES = os.path.join(WORK, "results"); VET = os.path.join(WORK, "vet"); SEARCH = os.path.join(WORK, "search")
if os.environ.get("LMCSHORT_SEARCH"): SEARCH = os.environ["LMCSHORT_SEARCH"]        # pilot directories (tests)
R_AP = 3.0


def shape_fit(y, shape, good):
    g = good & np.isfinite(y)
    if g.sum() < 10: return np.nan, np.nan, np.nan
    A = np.c_[np.ones(g.sum()), shape[g]]
    c, *_ = np.linalg.lstsq(A, y[g], rcond=None)
    res = y[g] - A @ c
    s = 1.4826 * np.median(np.abs(res - np.median(res)))
    cov = np.linalg.inv(A.T @ A) * s * s
    return float(c[1]), float(np.sqrt(cov[1, 1])), float(c[0])


def event_shape(ev, ne):
    ti = np.arange(ne, dtype="f8")
    if ev.get("kind", "pspl") == "flare":
        i1, tau = float(ev["fl_i1"]), float(ev["fl_tau"])
        sh = np.where(ti >= i1, np.exp(-(ti - i1) / tau), 0.0)
        inev = (ti >= i1) & (ti <= i1 + max(1.0, 2 * tau)); base = (ti < i1 - 1) | (ti > i1 + 6 * tau)
        return sh, inev, base, i1 + 0.5 * tau, max(1.0, tau)
    sh = pspl_excess(ti, ev["i0"], ev["tE"], ev["u0"]) / (pspl_A(ev["u0"]) - 1)
    return sh, sh >= 0.5, sh < 0.1, float(ev["i0"]), float(ev["hwhm"])


def vet_one(ev, sign=1, label="cand", nthreads=6, make_plot=True, fast=True):
    det, date, sid = ev["det"], int(ev["date"]), int(ev["sid"])
    S = load_set(det, date, names=("psf", "ap02", "ap04", "dx", "dy", "iflag", "pflag"))
    ref, inf, t = S["ref"], S["inf"], S["t"]
    ne = len(t); ti = np.arange(ne, dtype="f8")
    ep = pd.read_csv(os.path.join(SEARCH, f"{det}_d{date}_epochs.csv"))
    st = pd.read_parquet(os.path.join(SEARCH, f"{det}_d{date}_stars.parquet"))
    me = st[st.sid == sid].iloc[0]
    okexp = ~ep.bad.values
    row = int(ref[ref.sid == sid].index[0])
    shape, inev, base, ic, hw = event_shape(ev, ne)
    out = dict(det=det, date=date, sid=sid, label=label, ra=float(me.ra), dec=float(me.dec), mag=float(me.mag), kind=ev.get("kind", "pspl"),
               i_centre=ic, t_centre_h=float(np.interp(ic, ti, t)), mjd_centre=float(np.interp(ic, ti, inf.mjd_mid.values)),
               width_exp=hw, n_in=int(inev.sum()))
    nm = FLUXES[int(me.pri)]; cmv = 1 + ep[f"cm_{nm}"].values; cm_psf = 1 + ep["cm_psf"].values
    # ---------------- catalogue light curves in the three flux types
    amps = {}
    for f in FLUXES:
        Ff = np.array(S[f][row], "f8"); g = np.isfinite(Ff) & okexp & ((np.asarray(S["iflag"][row]) & 1) == 0)
        if f == "psf": g &= (np.asarray(S["pflag"][row]) & BAD_PFLAG) == 0
        a_, e_, b_ = shape_fit(sign * Ff / (1 + ep[f"cm_{f}"].values), shape, g)
        amps[f] = (a_ / EE[f], e_ / EE[f]); out[f"dF_{f}_nJy"] = a_ / EE[f] if np.isfinite(a_) else np.nan; out[f"e_dF_{f}"] = e_ / EE[f] if np.isfinite(e_) else np.nan
    F = np.array(S[nm][row], "f8")
    good = np.isfinite(F) & okexp
    a_cat = out[f"dF_{nm}_nJy"]
    ifl = np.asarray(S["iflag"][row]); pfl = np.asarray(S["pflag"][row])
    for nmf, b in (("donotuse", 0), ("saturated", 1), ("jump", 2), ("persist", 5), ("otherbad", 15)):
        v = ((ifl >> b) & 1).astype(bool) & (ifl != 65535)
        out[f"frac_{nmf}_in"] = float(v[inev].mean()) if inev.any() else np.nan
        out[f"frac_{nmf}_out"] = float(v[base].mean()) if base.any() else np.nan
    out["frac_missing_in"] = float((~np.isfinite(np.array(S["psf"][row], "f8")))[inev].mean()) if inev.any() else np.nan
    out["V3_flags_ok"] = bool(out["frac_donotuse_in"] == 0 and out["frac_persist_in"] <= out["frac_persist_out"] + 0.2 and
                              abs(out["frac_jump_in"] - out["frac_jump_out"]) <= 0.5 and abs(out["frac_saturated_in"] - out["frac_saturated_out"]) <= 0.5)
    # V1 centroid of the catalogue position
    for c in ("dx", "dy"):
        d = np.array(S[c][row], "f8"); g = np.isfinite(d)
        gi = g & inev; gb = g & base
        if gi.sum() >= 1 and gb.sum() >= 10:
            sh = np.median(d[gi]) - np.median(d[gb])
            esh = 1.2533 * 1.4826 * np.median(np.abs(d[gb] - np.median(d[gb]))) * np.sqrt(1.0 / gi.sum() + 1.0 / gb.sum())
            out["c" + c] = float(sh); out["c" + c + "_sig"] = float(sh / max(esh, 1e-6))
        else:
            out["c" + c] = np.nan; out["c" + c + "_sig"] = np.nan
    out["V1_centroid_ok"] = bool(all(abs(out[k]) < 0.1 for k in ("cdx", "cdy") if np.isfinite(out[k])) and
                                 all(abs(out[k]) < 5 for k in ("cdx_sig", "cdy_sig") if np.isfinite(out[k])))
    # V2 neighbours within 3 arcsec
    d = np.hypot(ref.x_psf.values - ref.x_psf.values[row], ref.y_psf.values - ref.y_psf.values[row])
    nb = np.where((d < 3.0 / 0.11) & (d > 0))[0]
    nbrows = []
    for j in nb:
        Fj = np.array(S["psf"][j], "f8"); gj = np.isfinite(Fj) & okexp
        aj, eaj, _ = shape_fit(sign * Fj / cm_psf, shape, gj)
        nbrows.append(dict(sid=int(ref.sid.values[j]), sep_arcsec=float(d[j] * 0.11), mag=float(ab_mag(np.nanmedian(Fj))), dF_nJy=aj,
                           snr=aj / eaj if eaj and np.isfinite(eaj) else np.nan, nvalid=int(gj.sum())))
    nbt = pd.DataFrame(nbrows)
    out["n_neighbours_3as"] = len(nbt); out["nn_arcsec"] = float(d[nb].min() * 0.11) if len(nb) else np.nan
    if len(nbt) and nbt.snr.notna().any():
        k = nbt.snr.abs().fillna(0).idxmax()
        out["nb_max_snr"] = float(nbt.snr[k]); out["nb_max_dF_ratio"] = float(nbt.dF_nJy[k] / a_cat) if a_cat else np.nan
        out["nb_max_sep"] = float(nbt.sep_arcsec[k]); out["nb_max_mag"] = float(nbt.mag[k])
        sig = nbt[(nbt.snr.abs() >= 5) & (nbt.dF_nJy.abs() >= 0.3 * abs(a_cat))]
        out["V2_neighbours_ok"] = bool(len(sig) == 0)
    else:
        out["V2_neighbours_ok"] = True
    # V5 other date: the same position in the other date's star tables (any detector)
    oth = None
    try:
        import glob as _g
        best = None
        for f in sorted(_g.glob(os.path.join(SEARCH, f"*_d{1 - date}_stars.parquet"))):
            o_ = pd.read_parquet(f, columns=["sid", "ra", "dec", "mag", "qual", "S_pos", "S_neg", "det"])
            dd = np.hypot((o_.ra.values - me.ra) * np.cos(np.radians(me.dec)), o_.dec.values - me.dec) * 3600
            k = int(np.argmin(dd))
            if dd[k] < 0.15 and (best is None or dd[k] < best[0]): best = (float(dd[k]), o_.iloc[k])
        if best is not None:
            o_ = best[1]
            out.update(other_det=o_.det, other_sid=int(o_.sid), other_mag=float(o_.mag), other_dmag=float(o_.mag - me.mag), other_qual=bool(o_.qual),
                       other_S_pos=float(o_.S_pos), other_S_neg=float(o_.S_neg), other_sep_arcsec=best[0])
            L = np.load(os.path.join(SEARCH, f"{o_.det}_d{1 - date}_lc.npz"))
            kk = np.where(L["sid"] == int(o_.sid))[0]
            if len(kk): oth = (L["t"], L["r"][kk[0]] / L["dil"][kk[0]])
    except Exception:      # noqa
        pass
    # ---------------- pixel level
    # date B repeats its 12 pointing offsets every 36 exposures, so the phase-matched references can come from
    # a window around the event: every exposure within max(110, 8 widths) exposures of the peak (all exposures
    # if that is most of the date, and always on date A, where the field drifts)
    W = int(max(110, 8 * hw)); sel_ = np.arange(max(0, int(ic) - W), min(ne, int(ic) + W + 1))
    if date == 1 and len(sel_) < 0.8 * ne:
        C = get_cutouts(det, date, [sid], nthreads=nthreads, exp_sel=sel_, tag=f"ev{int(round(ic))}")[sid]
    else:
        C = get_cutouts(det, date, [sid], nthreads=nthreads)[sid]
    out["n_exposures_fetched"] = int(np.isfinite(C["zp"]).sum())
    out["n_cutout_fail"] = int((np.char.str_len(C["err"].astype(str)) > 0).sum())
    cube = (C["data"].astype("f8") * C["zp"][:, None, None]).astype("f4"); badpx = (C["dq"] & BADDQ) != 0
    cube[~np.isfinite(C["zp"])] = np.nan
    a_cat_s = a_cat if a_cat and np.isfinite(a_cat) else np.nan
    o4, P, Din0, direct0 = IJ.pixel_stats(cube, badpx, C["px"], C["py"], cmv, okexp, shape, a_cat_s, sign=sign, origin=(C["x0"], C["y0"]))
    out.update(o4)
    Fp, dF, D = P["F_ap"], P["dF"], P["D"].astype("f8")
    gp = np.isfinite(Fp) & okexp; gd = np.isfinite(dF) & okexp
    a_pix = out["dF_pixap_nJy"] * 0.80; a_d = out["dF_diff_nJy"] * 0.80; ea_d = out["e_dF_diff"] * 0.80; k_ap = 0.80
    P["cen"] = None
    Sx = D.shape[1]; c0 = Sx // 2
    win = gd & inev; wout = gd & base
    Din = Din0; direct = direct0 if direct0 is not None else np.full((Sx, Sx), np.nan)
    Dout = np.nanmean(D[wout][:: max(1, wout.sum() // 100)], axis=0) if wout.any() else np.full((Sx, Sx), np.nan)
    pk = out["diff_peakfrac"]; spk = out["star_peakfrac"]
    # V6a centroid drift across the event (difference images, per exposure, weighted by S/N)
    idx = np.where(win)[0]
    cxs, cys, ws = [], [], []
    for i in idx:
        q = centroid(D[i], sign=sign)
        if np.isfinite(q[0]): cxs.append(q[0]); cys.append(q[1]); ws.append(max(shape[i], 1e-3));
    out["n_centroids"] = len(cxs)
    if len(cxs) >= 4:
        tt = ti[idx][:len(cxs)] if len(cxs) == len(idx) else np.array([ti[i] for i in idx if np.isfinite(centroid(D[i], sign=sign)[0])])
        for nmc, v in (("x", np.array(cxs)), ("y", np.array(cys))):
            A = np.c_[np.ones(len(tt)), tt - tt.mean()]; W = np.array(ws)
            cf, *_ = np.linalg.lstsq(A * W[:, None], v * W, rcond=None)
            res = v - A @ cf; s_ = 1.4826 * np.median(np.abs(res - np.median(res))) + 1e-6
            es = s_ / np.sqrt(((tt - tt.mean()) ** 2 * W ** 2).sum() / max((W ** 2).mean(), 1e-9))
            out[f"drift_{nmc}_pix_per_exp"] = float(cf[1]); out[f"drift_{nmc}_sig"] = float(cf[1] / es)
        out["drift_total_pix"] = float(np.hypot(out["drift_x_pix_per_exp"], out["drift_y_pix_per_exp"]) * (tt.max() - tt.min()))
        # first versus second half
        h = len(idx) // 2
        c1 = centroid(np.nanmean(D[idx[:h]], axis=0), sign=sign); c2 = centroid(np.nanmean(D[idx[h:]], axis=0), sign=sign)
        out["half_shift_pix"] = float(np.hypot(c2[0] - c1[0], c2[1] - c1[1]))
        rng = np.random.default_rng(4242); nul = []
        for _ in range(200):
            pp = rng.permutation(idx)
            q1 = centroid(np.nanmean(D[pp[:h]], axis=0), sign=sign); q2 = centroid(np.nanmean(D[pp[h:]], axis=0), sign=sign); nul.append(np.hypot(q2[0] - q1[0], q2[1] - q1[1]))
        nul = np.array(nul); nul = nul[np.isfinite(nul)]
        if len(nul) > 20: out["half_shift_percentile"] = float(100 * np.mean(nul < out["half_shift_pix"]))
    # V6b shift-and-stack for a mover on a straight track through the star: frames within +-(6 widths, at least 12
    # exposures) of the centre, excluding those where the track point is within 2.5 pix of the star
    span = int(max(12, 6 * hw)); lo = max(0, int(ic) - span); hi = min(ne - 1, int(ic) + span)
    fr = [i for i in range(lo, hi + 1) if gd[i]]
    best = (0.0, 0.0, 0.0, 0)
    if sign > 0 and len(fr) >= 6 and np.isfinite(a_d):
        yy, xx = np.mgrid[0:Sx, 0:Sx]
        vmax = min(2.0, (c0 - 3.5) / max(span, 1) * 2)          # pix per exposure: the track must stay inside the cutout over the window
        vs = np.linspace(-vmax, vmax, 21)
        noise = 1.4826 * np.nanmedian(np.abs(D[wout] - np.nanmedian(D[wout]))) if wout.any() else np.nan
        apn = (np.hypot(xx - c0, yy - c0) <= 1.5)
        for vx in vs:
            for vy in vs:
                if np.hypot(vx, vy) < 0.05: continue
                acc = 0.0; npx = 0; nfr = 0
                for i in fr:
                    ox, oy = vx * (i - ic), vy * (i - ic)
                    if np.hypot(ox, oy) < 2.5 or abs(ox) > c0 - 2.5 or abs(oy) > c0 - 2.5: continue
                    m_ = np.hypot(xx - (c0 + ox), yy - (c0 + oy)) <= 1.5
                    v_ = D[i][m_]
                    if np.isfinite(v_).all(): acc += v_.sum(); npx += m_.sum(); nfr += 1
                if nfr >= 4:
                    snr = acc / (noise * np.sqrt(npx))
                    if snr > best[0]: best = (float(snr), float(vx), float(vy), nfr, float(acc / nfr))
        out["mover_best_snr"] = best[0]; out["mover_vx"] = best[1]; out["mover_vy"] = best[2]; out["mover_nframes"] = best[3]
        # flux of the event inside a 1.5-pix aperture at peak, for comparison with the per-frame flux on the best track
        pkflux = float(np.nansum(np.where(apn, Din, 0.0)))
        out["mover_flux_ratio"] = float(best[4] / pkflux) if len(best) > 4 and pkflux > 0 else np.nan
        out["V6_not_mover"] = bool(not (best[0] >= 6 and out["mover_flux_ratio"] >= 0.3) and out.get("half_shift_percentile", 0) <= 97.5)
    else:
        out["V6_not_mover"] = None
    # ---------------- figure
    if make_plot:
        import matplotlib; matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig = plt.figure(figsize=(17, 10))
        gs = fig.add_gridspec(3, 6)
        med = np.nanmedian(F[good]); y = F / cmv / med - 1
        w = max(40, int(8 * hw)); zm = (ti > ic - w) & (ti < ic + w)
        ax = fig.add_subplot(gs[0, :4])
        ax.plot(t[good], y[good] * 100, ".", ms=2.5, color="0.35", label=f"catalogue {nm} flux")
        nb_ = 12; nbin = ne // nb_
        bm = np.array([np.nanmean(y[k * nb_:(k + 1) * nb_][good[k * nb_:(k + 1) * nb_]]) if good[k * nb_:(k + 1) * nb_].sum() >= 4 else np.nan for k in range(nbin)])
        ax.plot(np.array([t[k * nb_:(k + 1) * nb_].mean() for k in range(nbin)]), bm * 100, "-", color="C1", lw=1.2, label="12-exposure means")
        ax.axvline(out["t_centre_h"], color="C3", lw=0.6); ax.set_xlabel("hours since first exposure of the date"); ax.set_ylabel("flux change (%)")
        lo_, hi_ = np.nanpercentile(y[good] * 100, [0.5, 99.5]); ax.set_ylim(lo_ - 0.3 * (hi_ - lo_), hi_ + 0.3 * (hi_ - lo_))
        ax.set_title(f"{label}  {det} date {date}  sid {sid}   RA {me.ra:.5f} Dec {me.dec:.5f}   F146 AB {me.mag:.2f}   ", fontsize=10)
        ax.legend(fontsize=7, loc="upper right")
        ax = fig.add_subplot(gs[1, :2])
        ax.plot(t[good & zm], (F / cmv)[good & zm], "o", ms=3, color="0.3", label="catalogue " + nm)
        ax.set_xlabel("hours"); ax.set_ylabel("flux (nJy)"); ax.legend(fontsize=7); ax.set_title("zoom: catalogue", fontsize=9)
        ax = fig.add_subplot(gs[1, 2:4])
        ax.plot(t[gp & zm], Fp[gp & zm] - np.nanmedian(Fp[gp & base]), "s", ms=3, color="C0", label=f"pixel aperture r={R_AP:g} pix")
        ax.plot(t[gd & zm], dF[gd & zm], "^", ms=3, color="C2", label="difference image")
        ax.plot(t[zm], sign * a_d * shape[zm], "-", color="C3", lw=0.8, label="fitted shape")
        ax.axhline(0, color="k", lw=0.4); ax.set_xlabel("hours"); ax.set_ylabel("flux change (nJy)"); ax.legend(fontsize=7); ax.set_title("zoom: pixel level", fontsize=9)
        for k_, (im, ttl) in enumerate(((direct, "direct (out of event)"), (Din, "difference, in event (shape-weighted)"), (Dout, "difference, out of event"))):
            ax = fig.add_subplot(gs[2, k_])
            v = np.nanpercentile(np.abs(im), 99.5) if np.isfinite(im).any() else 1
            ax.imshow(im, origin="lower", cmap="gray" if k_ == 0 else "RdBu_r", vmin=(np.nanpercentile(im, 5) if k_ == 0 else -v), vmax=(np.nanpercentile(im, 99.7) if k_ == 0 else v))
            ax.plot(c0, c0, "+", color="lime", ms=10, mew=0.8); ax.set_title(ttl, fontsize=8); ax.set_xticks([]); ax.set_yticks([])
        ax = fig.add_subplot(gs[2, 3])
        dxs = np.array(S["dx"][row], "f8"); dys = np.array(S["dy"][row], "f8")
        ax.plot(t[zm], dxs[zm], ".", ms=3, label="dx"); ax.plot(t[zm], dys[zm], ".", ms=3, label="dy"); ax.axvline(out["t_centre_h"], color="C3", lw=0.6)
        ax.set_title("catalogue centroid offset (pix)", fontsize=8); ax.legend(fontsize=7); ax.set_xlabel("hours")
        ax = fig.add_subplot(gs[0, 4:])
        if len(nbt):
            for _, r_ in nbt.sort_values("sep_arcsec").head(5).iterrows():
                j = int(ref[ref.sid == r_.sid].index[0]); Fj = np.array(S["psf"][j], "f8") / cm_psf
                ax.plot(t[zm], (Fj[zm] - np.nanmedian(Fj)), ".", ms=3, label=f"{r_.sep_arcsec:.2f}\" m={r_.mag:.1f}")
            ax.legend(fontsize=6)
        ax.axvline(out["t_centre_h"], color="C3", lw=0.6); ax.set_title("neighbours within 3\" (PSF flux change, nJy)", fontsize=8)
        ax = fig.add_subplot(gs[1, 4:])
        if oth is not None:
            ax.plot(oth[0], oth[1] * 100, ".", ms=2, color="0.4"); ax.set_title(f"same star, other date ({out.get('other_det')}, dmag {out.get('other_dmag', np.nan):+.3f})", fontsize=8)
            ax.set_xlabel("hours"); ax.set_ylabel("%")
        ax = fig.add_subplot(gs[2, 4:]); ax.axis("off")
        txt = [f"dF cat {nm}: {a_cat:.0f} nJy  ({a_cat / max(float(me.fstar), 1e-9) * 100:.2f}% of star)",
               f"dF psf/ap02/ap04 (EE-corr): {out['dF_psf_nJy']:.0f} / {out['dF_ap02_nJy']:.0f} / {out['dF_ap04_nJy']:.0f}",
               f"dF pixel ap: {out['dF_pixap_nJy']:.0f} +- {out['e_dF_pixap']:.0f}   diff: {out['dF_diff_nJy']:.0f} +- {out['e_dF_diff']:.0f}",
               f"diff centroid - star: {out['diff_offset_pix']:.2f} pix; peak frac {pk:.2f} (star {spk:.2f})",
               f"cat centroid shift: {out['cdx']:+.3f}, {out['cdy']:+.3f} pix ({out['cdx_sig']:+.1f}, {out['cdy_sig']:+.1f} sig)",
               f"neighbours ok: {out['V2_neighbours_ok']}  flags ok: {out['V3_flags_ok']}",
               f"half shift {out.get('half_shift_pix', np.nan):.2f} pix (pctile {out.get('half_shift_percentile', np.nan):.0f})",
               f"mover stack best S/N {out.get('mover_best_snr', np.nan):.1f} v=({out.get('mover_vx', np.nan):+.2f},{out.get('mover_vy', np.nan):+.2f}) pix/exp flux ratio {out.get('mover_flux_ratio', np.nan):.2f}",
               f"pixel confirms: {out['V4_pixel_confirms']}  on star: {out['V4b_on_star']}  not mover: {out['V6_not_mover']}",
               f"detector-frame peak frac {out['detframe_peakfrac']:.2f}; star motion in event {out['star_motion_in_event_pix']:.2f} pix; not fixed pixel: {out['V7_not_fixed_pixel']}"]
        ax.text(0, 1, "\n".join(txt), va="top", fontsize=8, family="monospace")
        fig.tight_layout()
        os.makedirs(VET, exist_ok=True)
        fig.savefig(os.path.join(VET, f"vet_{label}_{det}_d{date}_{sid}.png"), dpi=75); plt.close(fig)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", required=True); ap.add_argument("--label", default="cand")
    ap.add_argument("--sign", type=int, default=1); ap.add_argument("--kind", default="pspl")
    ap.add_argument("--threads", type=int, default=6); ap.add_argument("--max", type=int, default=0)
    a = ap.parse_args()
    os.makedirs(VET, exist_ok=True)
    evs = pd.read_csv(a.list)
    if a.max: evs = evs.head(a.max)
    rows = []
    for _, ev in evs.iterrows():
        e = ev.to_dict(); e["kind"] = a.kind
        try:
            rows.append(vet_one(e, sign=a.sign, label=a.label, nthreads=a.threads))
            print(a.label, e["det"], e["date"], e["sid"], "ok", flush=True)
        except Exception as ex:      # noqa
            import traceback; traceback.print_exc()
            rows.append(dict(det=e["det"], date=e["date"], sid=e["sid"], label=a.label, error=repr(ex)))
        pd.DataFrame(rows).to_csv(os.path.join(VET, f"vet_summary_{a.label}.csv"), index=False)
