#!/usr/bin/env python
"""Diagnostic for vetting test V6a (half shift of the difference-image centroid) on one event: per-exposure
difference centroids against time and against the pointing offset, the mean difference image of the first and
of the second half of the in-event exposures, and the same split for the catalogue centroid.  Uses the cutout
cache of 07_vet.py (nothing is downloaded if the event has been vetted).

  07b_halfshift_diag.py --list <csv with det,date,sid,i0,tE,u0,hwhm> --row K [--sign 1]
Output: work/lmcshort/vet/halfshift_{det}_d{date}_{sid}.png and .txt"""
import os, sys, argparse, importlib, warnings
import numpy as np, pandas as pd
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
V = importlib.import_module("07_vet")
from lcsearch import *
from pixlib import *
import imginj as IJ
ap = argparse.ArgumentParser(); ap.add_argument("--list", required=True); ap.add_argument("--row", type=int, default=0); ap.add_argument("--sign", type=int, default=1)
a = ap.parse_args()
ev = pd.read_csv(a.list).iloc[a.row].to_dict(); ev["kind"] = "pspl"; sign = a.sign
det, date, sid = ev["det"], int(ev["date"]), int(ev["sid"])
S = load_set(det, date, names=("psf", "ap02", "ap04", "dx", "dy", "iflag", "pflag")); ref, inf, t = S["ref"], S["inf"], S["t"]; ne = len(t); ti = np.arange(ne, dtype="f8")
ep = pd.read_csv(os.path.join(V.SEARCH, f"{det}_d{date}_epochs.csv")); st = pd.read_parquet(os.path.join(V.SEARCH, f"{det}_d{date}_stars.parquet"))
me = st[st.sid == sid].iloc[0]; okexp = ~ep.bad.values; row = int(ref[ref.sid == sid].index[0])
shape, inev, base, ic, hw = V.event_shape(ev, ne)
nm = FLUXES[int(me.pri)]; cmv = 1 + ep[f"cm_{nm}"].values
W = int(max(110, 8 * hw)); sel_ = np.arange(max(0, int(ic) - W), min(ne, int(ic) + W + 1))
C = get_cutouts(det, date, [sid], nthreads=5, exp_sel=sel_, tag=f"ev{int(round(ic))}")[sid] if date == 1 and len(sel_) < 0.8 * ne else get_cutouts(det, date, [sid], nthreads=5)[sid]
cube = (C["data"].astype("f8") * C["zp"][:, None, None]).astype("f4"); badpx = (C["dq"] & BADDQ) != 0; cube[~np.isfinite(C["zp"])] = np.nan
Fc = np.array(S[nm][row], "f8"); a_cat, _, _ = V.shape_fit(sign * Fc / cmv, shape, np.isfinite(Fc) & okexp); a_cat /= EE[nm]
o4, P, Din, direct = IJ.pixel_stats(cube, badpx, C["px"], C["py"], cmv, okexp, shape, a_cat, sign=sign, origin=(C["x0"], C["y0"]))
D = P["D"].astype("f8"); gd = np.isfinite(P["dF"]) & okexp; idx = np.where(gd & inev)[0]; h = len(idx) // 2
out = []
def say(*x):
    s = " ".join(str(v) for v in x); print(s, flush=True); out.append(s)
say(f"{det} date {date} star {sid}: {len(idx)} in-event exposures {idx.min()} to {idx.max()}, centre {ic:.1f}, half-width {hw:.1f}")
Xd = C["x0"] + C["px"]; Yd = C["y0"] + C["py"]                       # detector position of the star
say("pointing (detector position of the star) in the first half: x %.2f to %.2f, y %.2f to %.2f; second half: x %.2f to %.2f, y %.2f to %.2f" %
    (Xd[idx[:h]].min(), Xd[idx[:h]].max(), Yd[idx[:h]].min(), Yd[idx[:h]].max(), Xd[idx[h:]].min(), Xd[idx[h:]].max(), Yd[idx[h:]].min(), Yd[idx[h:]].max()))
for lab, r_ in (("r <= 3.5 pix (as in V6a)", 3.5), ("r <= 2 pix", 2.0), ("r <= 6 pix", 6.0)):
    c1 = centroid(np.nanmean(D[idx[:h]], axis=0), r=r_, sign=sign); c2 = centroid(np.nanmean(D[idx[h:]], axis=0), r=r_, sign=sign)
    say(f"centroid of the mean difference image, {lab}: first half ({c1[0]:+.3f}, {c1[1]:+.3f}), second half ({c2[0]:+.3f}, {c2[1]:+.3f}); shift {np.hypot(c2[0] - c1[0], c2[1] - c1[1]):.3f} pix")
# split by time order within the event against splits by pointing: odd/even exposures, and by the sign of the pointing offset
odd = idx[::2]; even = idx[1::2]
c1 = centroid(np.nanmean(D[odd], axis=0), sign=sign); c2 = centroid(np.nanmean(D[even], axis=0), sign=sign)
say(f"odd against even in-event exposures: shift {np.hypot(c2[0] - c1[0], c2[1] - c1[1]):.3f} pix")
# out-of-event control: the same statistic on windows of the same length outside the event, after adding the
# in-event mean difference image (so that the centroid is defined): does the half shift appear without any event motion?
Dm = np.nanmean(D[idx], axis=0); ctl = []
base_idx = np.where(gd & base)[0]
for s0 in range(0, len(base_idx) - len(idx), max(1, len(idx) // 2)):
    w = base_idx[s0:s0 + len(idx)]
    if w.max() - w.min() > 1.5 * (idx.max() - idx.min() + 1): continue
    q1 = centroid(np.nanmean(D[w[:h]], axis=0) + Dm, sign=sign); q2 = centroid(np.nanmean(D[w[h:]], axis=0) + Dm, sign=sign)
    ctl.append(np.hypot(q2[0] - q1[0], q2[1] - q1[1]))
ctl = np.array(ctl); ctl = ctl[np.isfinite(ctl)]
if len(ctl): say(f"control: {len(ctl)} out-of-event windows of the same length with the event's mean difference image added: half shift median {np.median(ctl):.3f}, 90th percentile {np.percentile(ctl, 90):.3f}, largest {ctl.max():.3f} pix")
# catalogue centroid, first against second half
for c in ("dx", "dy"):
    d = np.array(S[c][row], "f8"); say(f"catalogue centroid {c}: first half {np.nanmedian(d[idx[:h]]):+.4f}, second half {np.nanmedian(d[idx[h:]]):+.4f}, out of event {np.nanmedian(d[gd & base]):+.4f} +- {1.4826 * np.nanmedian(np.abs(d[gd & base] - np.nanmedian(d[gd & base]))):.4f} per exposure")
# registration between the halves from the pixels: project (second half - first half) on the gradient of the direct
# image around the target and around each catalogued neighbour 4 to 10 pixels away that is at least half as bright.
# A frame displaced by d against its reference leaves -d x gradient; a neighbour has no event, so its d is registration.
d1 = np.nanmean(D[idx[:h]], axis=0); d2 = np.nanmean(D[idx[h:]], axis=0); dD = d2 - d1
I0 = direct - np.nanmedian(direct); gy_, gx_ = np.gradient(I0)
c0 = D.shape[1] // 2; yy, xx = np.mgrid[0:D.shape[1], 0:D.shape[1]]
noise = 1.4826 * np.nanmedian(np.abs(dD - np.nanmedian(dD)))
def proj(x_, y_, r_=2.5):
    m = (np.hypot(xx - x_, yy - y_) <= r_) & np.isfinite(dD) & np.isfinite(gx_) & np.isfinite(gy_)
    if m.sum() < 8: return None
    A = np.c_[-gx_[m], -gy_[m], I0[m]]                     # displacement in x, in y, and a change of flux
    cf, *_ = np.linalg.lstsq(A, dD[m], rcond=None); cov = np.linalg.inv(A.T @ A) * noise ** 2
    return cf[0], np.sqrt(cov[0, 0]), cf[1], np.sqrt(cov[1, 1]), float(I0[m].sum())
xr = ref.x_psf.values; yr = ref.y_psf.values; fr_ = np.array([np.nanmedian(np.array(S["psf"][k], "f8")) for k in np.where(np.hypot(xr - xr[row], yr - yr[row]) < 10.5)[0]])
near = np.where(np.hypot(xr - xr[row], yr - yr[row]) < 10.5)[0]
fx_ = float(np.nanmedian(C["px"] - np.round(C["px"]))); fy_ = float(np.nanmedian(C["py"] - np.round(C["py"])))
tp_ = proj(c0 + fx_, c0 + fy_); regs = []
say(f"displacement between the halves from the pixels (second minus first half projected on the image gradient), noise {noise:.1f} nJy/pixel:")
if tp_: say(f"   target: dx {tp_[0]:+.4f} +- {tp_[1]:.4f}, dy {tp_[2]:+.4f} +- {tp_[3]:.4f} pix")
ftar = float(np.nanmedian(np.array(S["psf"][row], "f8")))
for k, fk in zip(near, fr_):
    ddx = xr[k] - xr[row]; ddy = yr[k] - yr[row]; sep = np.hypot(ddx, ddy)
    if k == row or sep < 4 or sep > 10 or not np.isfinite(fk) or fk < 0.5 * ftar: continue
    if (int(ref.image_flags.values[k]) & 2) if "image_flags" in ref else False: continue
    q = proj(c0 + fx_ + ddx, c0 + fy_ + ddy)
    if q is None or q[1] > 0.1: continue
    regs.append((q[0], q[1], q[2], q[3])); say(f"   neighbour {int(ref.sid.values[k])} at ({ddx:+.1f}, {ddy:+.1f}) pix, flux {fk / ftar:.1f} x target: dx {q[0]:+.4f} +- {q[1]:.4f}, dy {q[2]:+.4f} +- {q[3]:.4f} pix")
if regs and tp_:
    R = np.array(regs); wx = 1 / R[:, 1] ** 2; wy = 1 / R[:, 3] ** 2
    rx = (R[:, 0] * wx).sum() / wx.sum(); ry = (R[:, 2] * wy).sum() / wy.sum(); erx = max(1 / np.sqrt(wx.sum()), np.std(R[:, 0]) / np.sqrt(len(R)) if len(R) > 1 else 0); ery = max(1 / np.sqrt(wy.sum()), np.std(R[:, 2]) / np.sqrt(len(R)) if len(R) > 1 else 0)
    say(f"   registration from {len(R)} neighbours: dx {rx:+.4f} +- {erx:.4f}, dy {ry:+.4f} +- {ery:.4f} pix; target minus registration: dx {tp_[0] - rx:+.4f} +- {np.hypot(tp_[1], erx):.4f}, dy {tp_[2] - ry:+.4f} +- {np.hypot(tp_[3], ery):.4f} pix")
    fe = float(np.nanmean(P["dF"][idx])) ; fs = float(np.nansum(np.where(np.hypot(xx - c0 - fx_, yy - c0 - fy_) <= 3, I0, 0)))
    say(f"   a displacement d of the whole star image moves the centroid of the positive difference by about d x (star flux / event flux) = d x {fs / fe:.1f}: the registration alone gives {abs(rx) * fs / fe:.2f} pix in x; measured half shift in x {abs(centroid(d2, sign=sign)[0] - centroid(d1, sign=sign)[0]):.2f} pix")
# flux in the two halves
say(f"difference flux, first half {np.nanmean(P['dF'][idx[:h]]):.0f} nJy, second half {np.nanmean(P['dF'][idx[h:]]):.0f} nJy")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, axs = plt.subplots(1, 5, figsize=(19, 3.9)); c0 = D.shape[1] // 2
vm = np.nanpercentile(np.abs(Dm[c0 - 3:c0 + 4, c0 - 3:c0 + 4]), 99)
for ax, im, ttl in ((axs[0], np.nanmean(D[idx[:h]], axis=0), "difference, first half of the event"), (axs[1], np.nanmean(D[idx[h:]], axis=0), "difference, second half"),
                    (axs[2], np.nanmean(D[idx[h:]], axis=0) - np.nanmean(D[idx[:h]], axis=0), "second minus first half")):
    ax.imshow(im, origin="lower", cmap="RdBu", vmin=-vm, vmax=vm); ax.plot(c0, c0, "+", color="lime", ms=12, mew=0.7); ax.set_title(ttl, fontsize=9); ax.set_xticks([]); ax.set_yticks([])
cx = np.array([centroid(D[i], sign=sign)[0] for i in idx]); cy = np.array([centroid(D[i], sign=sign)[1] for i in idx])
axs[3].plot(idx, cx, "o", color="#257de0", ms=4, label="x"); axs[3].plot(idx, cy, "s", color="#f47230", ms=4, label="y"); axs[3].set_xlabel("exposure"); axs[3].set_ylabel("difference centroid (pix)"); axs[3].legend(fontsize=8)
axs[4].plot(Xd[idx] - np.median(Xd[idx]), cx, "o", color="#257de0", ms=4, label="x against pointing x"); axs[4].plot(Yd[idx] - np.median(Yd[idx]), cy, "s", color="#f47230", ms=4, label="y against pointing y")
axs[4].set_xlabel("pointing offset (pix)"); axs[4].set_ylabel("difference centroid (pix)"); axs[4].legend(fontsize=8)
fig.suptitle(f"{det} date {date} star {sid}", fontsize=9); fig.tight_layout()
f = os.path.join(V.VET, f"halfshift_{det}_d{date}_{sid}"); fig.savefig(f + ".png", dpi=75); open(f + ".txt", "w").write("\n".join(out) + "\n")
