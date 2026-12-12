#!/usr/bin/env python
"""Light-curve sheets for survivors of any mode (PSF flux and 0.2 arcsec aperture flux, whole series and a zoom on
the event with the fitted template), from the light curves saved by 01_search.py.

Usage: 06_lcfig.py <survivors.csv> <outdir> [--max N]
"""
import os, sys, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import flib as L
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

_cache = {}
def lcfile(ds, det, date):
    k = (ds, det, date)
    if k not in _cache:
        _cache.clear()
        _cache[k] = dict(np.load(os.path.join(L.SEARCH_DIR, ds, f"{det}_d{date}_lc.npz")))
    return _cache[k]


def get_lc(ds, det, date, sid):
    Z = lcfile(ds, det, int(date))
    j = np.flatnonzero(Z["sid"] == sid)
    if not len(j): return None
    j = j[0]
    return dict(t=(Z["mjd"] - Z["mjd"][0]) * 24.0, mjd=Z["mjd"], r=Z["r"][j], r_ap=Z["r_ap"][j], sigma=float(Z["sigma"][j]), sigma_ap=float(Z["sigma_ap"][j]),
                med=float(Z["med"][j]), med_ap=float(Z["med_ap"][j]), dx=Z["dx"][j], dy=Z["dy"][j], iflag=Z["iflag"][j], perm=Z["perm"], bad=Z["bad"])


def sheet(c, out):
    lc = get_lc(c.ds, c.det, c.date, int(c.sid))
    if lc is None: return False
    mode = c["mode"]; ne = len(lc["t"]); i = np.arange(ne, dtype="f8")
    sgn = L.MODE_SIGN[mode]
    fig, axs = plt.subplots(2, 2, figsize=(13, 6.2), gridspec_kw=dict(width_ratios=[2.2, 1]))
    cad_h = np.median(np.diff(lc["t"]))
    # model in the mode's frame -> original frame
    tp, th = float(c.tp), float(c.th)
    for row, (key, sig, lab) in enumerate((("r", lc["sigma"], "PSF flux"), ("r_ap", lc["sigma_ap"], "0.2 arcsec aperture flux"))):
        y = L.to_mode(lc[key], mode, lc["perm"])
        xi = i
        ax = axs[row, 0]
        ax.plot(xi, y * 100, ".", ms=2.5, color="0.35")
        if row == 0:
            g = L.tmpl(i - tp, th, 0.3)
            lo, hi = int(c.win_lo), int(c.win_hi)
            w = np.isfinite(y[lo:hi])
            if w.sum() > 5:
                a_, ea_, b0_, b1_, tm_, _ = L._lin3(i[lo:hi][w], (y[lo:hi][w] / sig).astype("f8"), g[lo:hi][w])
                mod = (b0_ + b1_ * (i[lo:hi] - tm_) + a_ * g[lo:hi]) * sig
                ax.plot(i[lo:hi], mod * 100, "-", color="C3", lw=1.0)
                axs[0, 1].plot(i[lo:hi], mod * 100, "-", color="C3", lw=1.0)
        ax.set_ylabel(f"{lab}\nresidual (%)"); ax.axvline(tp, color="C3", ls=":", lw=0.6)
        z0 = int(max(0, tp - 30 - th)); z1 = int(min(ne, tp + max(40, 8 * th)))
        axz = axs[row, 1]
        axz.plot(xi[z0:z1], y[z0:z1] * 100, "o", ms=3, color="0.25"); axz.axhline(0, color="0.7", lw=0.5)
        axz.set_xlim(z0, z1)
        yy = y[z0:z1][np.isfinite(y[z0:z1])]
        if len(yy): axz.set_ylim(min(-4 * sig * 100, np.nanmin(yy) * 100 * 1.1), max(4 * sig * 100, np.nanmax(yy) * 100 * 1.15))
    axs[1, 0].set_xlabel(f"exposure index in the mode's frame (cadence {cad_h * 60:.2f} min; mode {mode}: " + {"real": "as observed", "inv": "flux inverted", "rev": "time reversed", "invrev": "inverted and reversed", "scr": "exposures permuted"}[mode] + ")")
    axs[1, 1].set_xlabel("exposure index (zoom)")
    fig.suptitle(f"{c.ds} {c.det} date {int(c.date)} sid {int(c.sid)}  [{mode}]  RA {c.ra:.5f} Dec {c.dec:.5f}  F146/F184 AB {c.mag:.2f}  sigma {c.sigma * 100:.2f}%\n"
                 f"S {c.S:.1f}  dchi2 {c.dchi2:.0f}  peak {c.a * c.sigma * 100:.1f}% ({c.a:.1f} sigma)  t_half {c.th * cad_h * 60:.1f} min  n_run {int(c.n_run)}  "
                 f"rev {c.dchi2_rev:.0f} sym {c.dchi2_sym:.0f}  ap S/N {c.ap_snr:.1f} ratio {c.ap_ratio:.2f}  sig_ratio {c.sig_ratio:.2f}", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(out, f"lc_{c.ds}_{c.det}_d{int(c.date)}_{int(c.sid)}_{mode}.png"), dpi=90); plt.close(fig)
    return True


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("csv"); ap.add_argument("out"); ap.add_argument("--max", type=int, default=400)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    d = pd.read_csv(a.csv).sort_values(["ds", "det", "date"]).head(a.max)
    n = 0
    for _, c in d.iterrows():
        n += bool(sheet(c, a.out))
    print(f"{n} sheets of {len(d)} in {a.out}")
