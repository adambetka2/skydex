"""Pixel-level verification tools for flare candidates: cutouts of the calibrated L2 images by HTTP range
requests (code/m13/pixlib.fetch_multi, imported read-only: only the 4 MiB chunks holding the wanted rows and the
small DQ block are fetched; nothing but the cutouts is kept), aperture photometry at several radii, first
moments (centroid of the excess light without image registration), DQ statistics, aligned difference images.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, re
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "code", "m13"))
import pixlib as _PL                         # noqa: E402 (earlier agent's cutout reader, read-only)
from common import http_range                # noqa: E402
sys.path.insert(0, os.path.dirname(__file__))
import flib as L                             # noqa: E402
from flib import T                           # noqa: E402

PROG = {"lmc": ("roman/public/1018/", "f146"), "m13": ("roman/public/1055/", "f146"), "s1092": ("roman/public/1092/", "f184")}
DQ_DNU, DQ_SAT, DQ_JUMP = 1, 2, 4
PIXSCALE = 0.11


def cal_key(ds, exp, det):
    p, f = PROG[ds]
    return f"{p}L2/{exp}_{det}_{f}_cal.asdf"


def header_meta(key):
    """Spacecraft barycentric state and exposure times from the YAML header of a cal file."""
    h = http_range(key, 0, 120000)
    i = h.find(b"\xd3BLK"); y = h[:i if i > 0 else len(h)].decode("utf8", "replace")
    j = y.find("ephemeris:"); blk = y[j:j + 900]
    g = lambda nm: float(re.search(nm + r": ([-\d.eE+]+)", blk).group(1))
    st = re.search(r"start_time: !time/time-[\d.]+ ['\"]?([\dT:.\-]+)", y); en = re.search(r"end_time: !time/time-[\d.]+ ['\"]?([\dT:.\-]+)", y)
    return dict(r_km=[g("spatial_x"), g("spatial_y"), g("spatial_z")], v_kms=[g("velocity_x"), g("velocity_y"), g("velocity_z")], eph_mjd=g("time"),
                start=st.group(1) if st else None, end=en.group(1) if en else None)


def positions(ds, det, date, rows):
    """Predicted pixel position (x, y) of reference-star rows in every exposure (affine registration of the
    light-curve builder plus each star's median catalogue offset)."""
    S = T.load_set(ds, det, date, names=("dx", "dy"))
    ref, inf = S["ref"], S["inf"]
    rows = np.asarray(rows)
    X, Y = T.star_xy(ref, inf, rows)
    mdx = np.array([np.nanmedian(np.array(S["dx"][r], "f8")) for r in rows]); mdy = np.array([np.nanmedian(np.array(S["dy"][r], "f8")) for r in rows])
    return X + np.nan_to_num(mdx)[:, None], Y + np.nan_to_num(mdy)[:, None], ref, inf


def fetch(ds, det, inf, exps, X, Y, half=20, nthreads=4):
    """Cutouts for exposures `exps` (indices) of all stars (rows of X, Y).  Returns data (nstar, nexp, S, S) in nJy/pix,
    dq, px, py (star position inside each cutout), err list."""
    from concurrent.futures import ThreadPoolExecutor
    ns = X.shape[0]; Sx = 2 * half + 1
    data = np.full((ns, len(exps), Sx, Sx), np.nan, "f4"); dq = np.zeros((ns, len(exps), Sx, Sx), "u4"); errs = [""] * len(exps)
    xc = np.round(X[:, exps]).astype(int); yc = np.round(Y[:, exps]).astype(int)

    def one(k):
        i = exps[k]
        try:
            c = _PL.fetch_multi(cal_key(ds, inf.exp.values[i], det), [(int(xc[t, k]), int(yc[t, k])) for t in range(ns)], half=half, want_dq=True)
            return k, c, ""
        except Exception as e:          # noqa
            return k, None, repr(e)
    with ThreadPoolExecutor(nthreads) as p:
        for k, c, e in p.map(one, range(len(exps))):
            if c is not None:
                data[:, k] = c["data"] * c["njy_per_dn"]; dq[:, k] = c["dq"]
            errs[k] = e
    px = X[:, exps] - (xc - half); py = Y[:, exps] - (yc - half)
    return data, dq, px, py, errs


def ap_weights(n, cx, cy, r, sub=5):
    o = (np.arange(sub) + 0.5) / sub - 0.5
    yy, xx = np.mgrid[0:n, 0:n]; w = np.zeros((n, n))
    for dy in o:
        for dx in o:
            w += ((xx + dx - cx) ** 2 + (yy + dy - cy) ** 2) <= r * r
    return w / sub ** 2


def measure(im, dq, cx, cy, radii=(1.5, 3.0, 5.0), r_mom=3.0):
    """Background-subtracted aperture fluxes, first moments about (cx, cy) within r_mom, peak-pixel share and DQ counts."""
    S = im.shape[0]
    yy, xx = np.mgrid[0:S, 0:S]; rr = np.hypot(xx - cx, yy - cy)
    bad = (dq & (DQ_DNU | DQ_SAT)) != 0
    ann = (rr > 8) & (rr < 13) & np.isfinite(im) & ~bad
    o = dict(bkg=np.nan)
    if ann.sum() < 30: return o
    bkg = float(np.median(im[ann])); o["bkg"] = bkg; o["bkg_rms"] = float(1.4826 * np.median(np.abs(im[ann] - bkg)))
    d = im - bkg
    for r in radii:
        w = ap_weights(S, cx, cy, r)
        m = w > 0
        o[f"f{r:g}"] = float((d * w)[m].sum()) if np.isfinite(d[m]).all() else np.nan
        o[f"nbad{r:g}"] = int(bad[m].sum())
    w = ap_weights(S, cx, cy, r_mom); m = w > 0
    if np.isfinite(d[m]).all():
        o["m0"] = float((d * w).sum()); o["mx"] = float((d * w * (xx - cx)).sum()); o["my"] = float((d * w * (yy - cy)).sum())
        o["peak_share"] = float(np.nanmax(d[m]) / o["m0"]) if o["m0"] > 0 else np.nan
    else:
        o["m0"] = o["mx"] = o["my"] = o["peak_share"] = np.nan
    core = rr <= 2.0
    o["n_jump_core"] = int(((dq & DQ_JUMP) != 0)[core].sum()); o["n_dnu_core"] = int(((dq & DQ_DNU) != 0)[core].sum()); o["n_sat_core"] = int(((dq & DQ_SAT) != 0)[core].sum())
    o["dq_or_core"] = int(np.bitwise_or.reduce(dq[core].ravel()))
    return o


def aligned(im, px, py, order=3):
    """Shift the cutout so that (px, py) lands on the central pixel (spline interpolation; visual use only)."""
    from scipy import ndimage
    S = im.shape[0]; c0 = S // 2
    a = np.where(np.isfinite(im), im, np.nanmedian(im))
    return ndimage.shift(a, (c0 - py, c0 - px), order=order, mode="nearest")
