"""Transit-search library for the Roman commissioning time series (programs 1018 LMC, 1055 M13,
1092 stare).  Reads the light-curve matrices built by code/lmc/01_build_lc.py and
code/m13/01_build_lc.py (read-only) and by code/exoplanet/01_build_lc_1092.py.

Conventions
-----------
* A "set" is one (dataset, detector, date) triple.
* F : raw flux matrix (n_star, n_exp) in nJy, NaN where invalid.
* r : detrended fractional residual (flux / median - 1 minus systematics model).
* z : r / (sigma_star * s_exp).   Times are hours since the first exposure of the set.
* The common-mode / pixel-phase / dither-median routines follow code/lmc/lcsearch.py and
  code/m13/lcsearch.py (copied, not imported, so that those files are not a dependency).
"""
import os, sys, json, warnings
import numpy as np
warnings.simplefilter("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
WORK = os.path.join(ROOT, "work", "exoplanet")
DETS = [f"wfi{i:02d}" for i in range(1, 19)]
DATASETS = {
    # decor: per-date per-star decorrelation ("fourier" = pixel-phase Fourier basis for dithered data,
    #        "dmed" = median per position of a repeating dither cycle, None = staring)
    "lmc":   dict(lcdir=os.path.join(ROOT, "work", "lmc", "lc"), dates=(0, 1), filt="F146",
                  fluxes=("psf", "ap02", "ap04"), decor={0: "fourier", 1: "fourier"}, prog=1018),
    "m13":   dict(lcdir=os.path.join(ROOT, "work", "m13", "lc"), dates=(0, 1), filt="F146",
                  fluxes=("psf", "ap02", "ap04"), decor={0: "dmed", 1: None}, prog=1055),
    "s1092": dict(lcdir=os.path.join(WORK, "lc1092"), dates=(0,), filt="F184",
                  fluxes=("psf", "ap02", "ap04"), decor={0: None}, prog=1092),
}
DITHER_PERIOD = 72
BAD_PFLAG = (1 << 1) | (1 << 12)
MAG_EDGES = np.array([18.0, 19.5, 20.5, 21.5])
NCELL = 4
DURS_H = np.array([0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0])     # single-event box durations (hours)
RSUN_RJ = 9.731                                              # solar radius in Jupiter radii (nominal equatorial)


def ab_mag(f):
    with np.errstate(all="ignore"):
        return 31.4 - 2.5 * np.log10(f)


def _mad(a, axis=None, keepdims=False):
    m = np.nanmedian(a, axis=axis, keepdims=True)
    return 1.4826 * np.nanmedian(np.abs(a - m), axis=axis, keepdims=keepdims)


# ----------------------------------------------------------------------------- loading
def load_set(ds, det, date, names=None):
    import pandas as pd
    cfg = DATASETS[ds]
    if names is None:
        names = tuple(cfg["fluxes"]) + ("dx", "dy", "iflag", "pflag")
    L = os.path.join(cfg["lcdir"], f"{det}_d{date}_")
    d = {k: np.load(L + k + ".npy", mmap_mode="r") for k in names if os.path.exists(L + k + ".npy")}
    d["ref"] = pd.read_parquet(L + "ref.parquet")
    d["inf"] = pd.read_csv(L + "exposures.csv")
    d["mjd"] = d["inf"].mjd_mid.values.astype("f8")
    d["t"] = (d["mjd"] - d["mjd"].min()) * 24.0
    d["ds"], d["det"], d["date"] = ds, det, date
    return d


def valid_flux(S, name="psf", rows=None):
    A = S[name] if rows is None else S[name][rows]
    F = np.array(A, dtype="f4")
    pf = np.asarray(S["pflag"] if rows is None else S["pflag"][rows])
    fl = np.asarray(S["iflag"] if rows is None else S["iflag"][rows])
    bad = ~np.isfinite(F) | (F <= 0)
    if name == "psf":
        bad |= (pf & BAD_PFLAG) != 0
    bad |= (fl & 1) != 0
    F[bad] = np.nan
    return F


def star_xy(ref, inf, idx=None):
    xr = ref.x_psf.values.astype("f8"); yr = ref.y_psf.values.astype("f8")
    if idx is not None: xr, yr = xr[idx], yr[idx]
    X = (inf.sx.values + 2044)[None, :] + inf.axx.values[None, :] * (xr[:, None] - 2044) + inf.axy.values[None, :] * (yr[:, None] - 2044)
    Y = (inf.sy.values + 2044)[None, :] + inf.ayx.values[None, :] * (xr[:, None] - 2044) + inf.ayy.values[None, :] * (yr[:, None] - 2044)
    return X, Y


# ----------------------------------------------------------------------------- detrending
def common_mode(r, mag, x, y, good):
    """Per-exposure common mode: medians of r over `good` stars in 5 magnitude bins x 4x4 detector
    cells, interpolated bilinearly in position and linearly in magnitude.  Returns (cm, C, magc)."""
    n, ne = r.shape
    mb = np.digitize(mag, MAG_EDGES)
    cx = np.clip((x / 4088.0 * NCELL).astype(int), 0, NCELL - 1)
    cy = np.clip((y / 4088.0 * NCELL).astype(int), 0, NCELL - 1)
    nmb = len(MAG_EDGES) + 1
    C = np.zeros((nmb, NCELL, NCELL, ne), "f4"); magc = np.zeros(nmb)
    for b in range(nmb):
        inb = good & (mb == b)
        magc[b] = np.median(mag[inb]) if inb.any() else np.nan
        allb = np.nanmedian(r[inb], axis=0) if inb.sum() > 20 else (np.nanmedian(r[good], axis=0) if good.sum() > 20 else np.zeros(ne, "f4"))
        for j in range(NCELL):
            for i in range(NCELL):
                m = inb & (cx == i) & (cy == j)
                C[b, j, i] = np.nanmedian(r[m], axis=0) if m.sum() >= 40 else allb
    C = np.nan_to_num(C)
    fx = np.clip(x / 4088.0 * NCELL - 0.5, 0, NCELL - 1); fy = np.clip(y / 4088.0 * NCELL - 0.5, 0, NCELL - 1)
    ix = np.clip(np.floor(fx).astype(int), 0, NCELL - 2); iy = np.clip(np.floor(fy).astype(int), 0, NCELL - 2)
    wx = fx - ix; wy = fy - iy
    okb = np.isfinite(magc)
    mc = np.where(okb, magc, np.nanmedian(magc))
    order = np.argsort(mc); mcs = mc[order]
    k = np.clip(np.searchsorted(mcs, mag) - 1, 0, nmb - 2)
    wm = np.clip((mag - mcs[k]) / np.maximum(mcs[k + 1] - mcs[k], 1e-6), 0, 1)
    b0 = order[k]; b1 = order[k + 1]
    cm = np.zeros((n, ne), "f4")
    Cf = C.reshape(nmb * NCELL * NCELL, ne)
    step = 20000
    for s in range(0, n, step):
        sl = slice(s, s + step)
        for bb, wb in ((b0[sl], 1 - wm[sl]), (b1[sl], wm[sl])):
            for dy_, wy_ in ((0, 1 - wy[sl]), (1, wy[sl])):
                for dx_, wx_ in ((0, 1 - wx[sl]), (1, wx[sl])):
                    ind = (bb * NCELL + iy[sl] + dy_) * NCELL + ix[sl] + dx_
                    cm[sl] += (wb * wy_ * wx_).astype("f4")[:, None] * Cf[ind]
    return cm, C, magc


def phase_basis(px, py):
    tp = 2 * np.pi
    cols = [np.ones_like(px)]
    for h in (1, 2):
        cols += [np.cos(tp * h * px), np.sin(tp * h * px), np.cos(tp * h * py), np.sin(tp * h * py)]
    cols += [np.cos(tp * (px + py)), np.sin(tp * (px + py)), np.cos(tp * (px - py)), np.sin(tp * (px - py))]
    return np.stack(cols, axis=-1)


def phase_decorrelate(r, ref, inf, chunk=3000, nsig=4.0):
    """Per-star robust linear fit of a 12-term pixel-phase Fourier basis (+ constant)."""
    n, ne = r.shape
    out = np.empty_like(r); amp = np.zeros(n, "f4")
    for s in range(0, n, chunk):
        idx = np.arange(s, min(n, s + chunk))
        X, Y = star_xy(ref, inf, idx)
        M = phase_basis(X.astype("f4"), Y.astype("f4")).astype("f4")
        y = r[idx]
        w = np.isfinite(y)
        y0 = np.where(w, y, 0).astype("f4")
        for it in range(3):
            wf = w.astype("f4")
            Mw = M * wf[..., None]
            N = np.matmul(Mw.transpose(0, 2, 1), M).astype("f8")
            b = np.matmul(Mw.transpose(0, 2, 1), y0[..., None])[..., 0].astype("f8")
            N += 1e-6 * np.eye(M.shape[-1])[None] * np.maximum(np.trace(N, axis1=1, axis2=2), 1e-12)[:, None, None]
            c = np.linalg.solve(N, b[..., None])[..., 0].astype("f4")
            mod = np.matmul(M, c[..., None])[..., 0]
            res = y0 - mod
            if it < 2:
                rr = np.where(w, res, np.nan)
                sg = _mad(rr, axis=1, keepdims=True)
                w = np.isfinite(y) & (np.abs(res - np.nanmedian(rr, axis=1, keepdims=True)) < nsig * sg)
        out[idx] = np.where(np.isfinite(y), res, np.nan)
        amp[idx] = np.std(mod - c[:, :1], axis=1)
    return out, amp


def dither_median(r, period=DITHER_PERIOD):
    """Subtract, per star, the median of the samples at each position of the repeating dither cycle."""
    n, ne = r.shape
    nc = ne // period
    out = r.copy()
    rr = r[:, :nc * period].reshape(n, nc, period)
    med = np.nan_to_num(np.nanmedian(rr, axis=1, keepdims=True))
    out[:, :nc * period] = (rr - med).reshape(n, nc * period)
    return out


def ensemble(F, ref, nsub=30000, seed=3):
    """Stage 1: normalise each star by its median flux and estimate the per-exposure common mode
    (function of magnitude bin and detector position) from a random subset of at most `nsub` quiet,
    well-sampled stars.  Returns the grid (C, magc) and per-star med, mag, usable, good."""
    n, ne = F.shape
    nval = np.isfinite(F).sum(1)
    med = np.nanmedian(F, axis=1)
    usable = (nval >= 0.5 * ne) & np.isfinite(med) & (med > 0)
    mag = ab_mag(np.where(usable, med, np.nan))
    x = ref.x_psf.values; y = ref.y_psf.values
    cand = np.flatnonzero(usable & (nval >= 0.9 * ne))
    rng = np.random.default_rng(seed)
    if len(cand) > nsub: cand = np.sort(rng.choice(cand, nsub, replace=False))
    r = (F[cand] / med[cand, None] - 1).astype("f4")
    sraw = _mad(r, axis=1)
    mb = np.digitize(mag[cand], MAG_EDGES)
    good = np.ones(len(cand), bool)
    for b in range(len(MAG_EDGES) + 1):
        inb = mb == b
        if inb.any(): good[inb] = sraw[inb] < 3 * np.nanmedian(sraw[inb])
    cm, C, magc = common_mode(r, mag[cand], x[cand], y[cand], good)
    return dict(C=C, magc=magc, sub=cand[good], med=med, mag=mag, usable=usable,
                cm_med=np.nanmedian(cm[good], axis=0) if good.any() else np.zeros(ne, "f4"))


def cm_rows(E, mag, x, y):
    """Common-mode model for arbitrary stars from the grid in E (bilinear in position, linear in magnitude)."""
    C, magc = E["C"], E["magc"]
    nmb, _, _, ne = C.shape
    mag = np.nan_to_num(mag, nan=22.0)
    fx = np.clip(x / 4088.0 * NCELL - 0.5, 0, NCELL - 1); fy = np.clip(y / 4088.0 * NCELL - 0.5, 0, NCELL - 1)
    ix = np.clip(np.floor(fx).astype(int), 0, NCELL - 2); iy = np.clip(np.floor(fy).astype(int), 0, NCELL - 2)
    wx = fx - ix; wy = fy - iy
    okb = np.isfinite(magc)
    mc = np.where(okb, magc, np.nanmedian(magc))
    order = np.argsort(mc); mcs = mc[order]
    k = np.clip(np.searchsorted(mcs, mag) - 1, 0, nmb - 2)
    wm = np.clip((mag - mcs[k]) / np.maximum(mcs[k + 1] - mcs[k], 1e-6), 0, 1)
    b0 = order[k]; b1 = order[k + 1]
    n = len(mag)
    cm = np.zeros((n, ne), "f4")
    Cf = C.reshape(nmb * NCELL * NCELL, ne)
    step = 20000
    for s in range(0, n, step):
        sl = slice(s, s + step)
        for bb, wb in ((b0[sl], 1 - wm[sl]), (b1[sl], wm[sl])):
            for dy_, wy_ in ((0, 1 - wy[sl]), (1, wy[sl])):
                for dx_, wx_ in ((0, 1 - wx[sl]), (1, wx[sl])):
                    ind = (bb * NCELL + iy[sl] + dy_) * NCELL + ix[sl] + dx_
                    cm[sl] += (wb * wy_ * wx_).astype("f4")[:, None] * Cf[ind]
    return cm


def residuals(F, E, ref, rows=None):
    """Fractional residuals of the given rows after common-mode removal (F already restricted to rows)."""
    rows = np.arange(len(ref)) if rows is None else rows
    med = np.nanmedian(F, axis=1)
    r = (F / med[:, None] - 1).astype("f4")
    r -= cm_rows(E, ab_mag(med), ref.x_psf.values[rows], ref.y_psf.values[rows])
    nval = np.isfinite(F).sum(1)
    r[~((nval >= 0.5 * F.shape[1]) & (med > 0))] = np.nan
    return r, med


def pca_basis(r, good, k=4, nmax=6000, seed=1):
    """Cotrending basis vectors: leading principal components (over exposures) of the residuals of
    quiet, well-sampled stars, each star scaled by its robust scatter.  Returns (k, ne) orthonormal."""
    rng = np.random.default_rng(seed)
    idx = np.flatnonzero(np.asarray(good) & (np.isfinite(r).mean(1) > 0.97))
    if len(idx) > nmax: idx = rng.choice(idx, nmax, replace=False)
    if len(idx) < 50 or k == 0:
        return np.zeros((0, r.shape[1]), "f4"), np.zeros(k + 6, "f4")
    A = r[idx].astype("f8")
    A -= np.nanmedian(A, axis=1, keepdims=True)
    s = _mad(A, axis=1, keepdims=True)
    A = np.clip(np.nan_to_num(A / s), -5, 5)
    U, sv, Vt = np.linalg.svd(A, full_matrices=False)
    return Vt[:k].astype("f4"), (sv[:k + 6] ** 2 / (sv ** 2).sum())


def cotrend(r, B, nsig=4.0, chunk=20000):
    """Per-star robust linear regression of r on the basis vectors B (k, ne) plus a constant."""
    if B is None or len(B) == 0:
        return r
    n, ne = r.shape
    M = np.c_[np.ones(ne, "f4"), B.T].astype("f8")            # (ne, k+1)
    out = np.empty_like(r)
    MM = (M[:, :, None] * M[:, None, :]).reshape(ne, -1)
    for s in range(0, n, chunk):
        y = r[s:s + chunk].astype("f8")
        w = np.isfinite(y)
        y0 = np.where(w, y, 0.0)
        for it in range(3):
            wf = w.astype("f8")
            N = (wf @ MM).reshape(len(wf), M.shape[1], M.shape[1])
            b = (wf * y0) @ M
            N += 1e-9 * np.eye(M.shape[1])[None] * np.maximum(np.trace(N, axis1=1, axis2=2), 1e-12)[:, None, None]
            c = np.linalg.solve(N, b[..., None])[..., 0]
            res = y0 - c @ M.T
            if it < 2:
                rr = np.where(w, res, np.nan)
                sg = _mad(rr, axis=1, keepdims=True)
                w = np.isfinite(y) & (np.abs(res - np.nanmedian(rr, axis=1, keepdims=True)) < nsig * sg)
        out[s:s + chunk] = np.where(np.isfinite(y), res, np.nan).astype("f4")
    return out


def finish(r, ref, inf, decor, good=None, s_exp=None, bad_exp=None, cm_med=None, B=None):
    """Stage 2 (per star): position decorrelation (pixel-phase Fourier fit or dither-cycle median),
    optional PCA cotrending, robust per-star scatter, per-exposure noise scale and bad exposures."""
    if decor == "fourier":
        r, amp = phase_decorrelate(r, ref, inf)
    elif decor == "dmed":
        r = dither_median(r)
    else:
        r = r.copy()
    if B is not None and len(B):
        r = cotrend(r, B)
    r -= np.nanmedian(r, axis=1, keepdims=True)
    sig = _mad(r, axis=1)
    with np.errstate(all="ignore"):
        z = r / sig[:, None]
    if s_exp is None:
        zg = z if good is None else z[good]
        if len(zg) > 20000: zg = zg[:: len(zg) // 20000 + 1]
        s_exp = 1.4826 * np.nanmedian(np.abs(zg), axis=0)
        s_exp = s_exp / np.nanmedian(s_exp)
        bad_exp = ~np.isfinite(s_exp) | (s_exp > 2.0) | (cm_med < -0.01)
        s_exp = np.clip(np.nan_to_num(s_exp, nan=1.0), 0.8, None)
    z /= s_exp[None, :]
    z[:, bad_exp] = np.nan; r[:, bad_exp] = np.nan
    k = _mad(z, axis=1)
    with np.errstate(all="ignore"):
        z /= k[:, None]
    return dict(r=r, z=z, sigma=sig * k, s_exp=s_exp, bad_exp=bad_exp)


def clip_isolated(z, thr=5.0, nb=2.5):
    """Set to NaN single points deviating by more than `thr` sigma (either sign) whose two neighbours
    on each side are all within `nb` sigma of zero (cosmic rays, mismatches).  Runs of low or high
    points (real events) are kept.  Symmetric in sign, so the inverted control is treated alike."""
    a = np.abs(np.nan_to_num(z))
    quiet = np.ones_like(a, bool)
    for sh in (1, 2):
        left = np.zeros_like(a); left[:, sh:] = a[:, :-sh]
        right = np.zeros_like(a); right[:, :-sh] = a[:, sh:]
        quiet &= (left < nb) & (right < nb)
    spike = (a > thr) & quiet
    z = z.copy(); z[spike] = np.nan
    return z, spike.sum(1)


# ----------------------------------------------------------------------------- single-event box search
def box_windows(t, durs=DURS_H, gap=0.1, flank_min=1.0, flank_max=2.0):
    """Index windows for every (duration, centre exposure): in-box, left flank, right flank."""
    W = []
    for D in durs:
        Df = min(max(D, flank_min), flank_max)
        a0 = np.searchsorted(t, t - D / 2 - 1e-9); a1 = np.searchsorted(t, t + D / 2 + 1e-9)
        l0 = np.searchsorted(t, t - D / 2 - gap - Df); l1 = np.searchsorted(t, t - D / 2 - gap)
        r0 = np.searchsorted(t, t + D / 2 + gap); r1 = np.searchsorted(t, t + D / 2 + gap + Df)
        # nominal number of exposures in a full flank (to judge edge coverage)
        nfl = np.median((l1 - l0)[(t - D / 2 - gap - Df) > t[0]]) if np.any((t - D / 2 - gap - Df) > t[0]) else max(1, np.max(l1 - l0))
        W.append(dict(D=D, a0=a0, a1=a1, l0=l0, l1=l1, r0=r0, r1=r1, nfl=float(nfl), nin=float(np.median(a1 - a0))))
    return W


def single_search(z, t, durs=DURS_H, zclip=8.0, block=6000, min_frac=0.6, step=2):
    """Box search with a local baseline.  For each star, duration D and centre exposure j:
        dip = (mean of the two flanks) - (mean inside the box)       [in units of sigma_star]
        S_w = dip / sqrt(1/N_in + (1/N_L + 1/N_R)/4)                 (white-noise S/N)
        S   = S_w / rn,  rn = max(1, robust scatter of S_w over the centres j of that star and duration,
                                  leaving out the neighbourhood of the star's strongest event of that sign)
        oppfar = strongest S of the opposite sign among boxes that do not touch the event (uniqueness test)
    The box and both flanks must each hold at least `min_frac` of the nominal number of valid points, so
    events cut by the ends of the series are not searched.  The brightening search is the exact mirror
    (same statistic on -z, with its own leave-event-out noise).  Returns per-star records for the best dip
    ("dip"), the best brightening ("pos") and the second-best dip not overlapping the first ("dip2")."""
    n, ne_all = z.shape
    W = box_windows(t, durs)
    cen = np.arange(0, ne_all, step)                 # box centres: every `step`-th exposure
    for wd in W:
        for kk in ("a0", "a1", "l0", "l1", "r0", "r1"): wd[kk] = wd[kk][cen]
    t = t[cen]; ne = len(cen)
    durs = np.asarray(durs, "f8"); nD = len(durs)
    flank = np.clip(durs, 1.0, 2.0)
    keys = ("S", "Sw", "D", "t0", "dip", "nin", "rn", "oppfar")
    out = {s: {k: np.zeros(n, "f4") for k in keys} for s in ("dip", "pos", "dip2")}
    for b0 in range(0, n, block):
        zz = z[b0:b0 + block]; nb = len(zz); rows = np.arange(nb)
        w = np.isfinite(zz)
        z0 = np.clip(np.where(w, zz, 0.0), -zclip, zclip).astype("f8")
        C = np.concatenate([np.zeros((nb, 1)), np.cumsum(z0, axis=1)], axis=1)
        Cn = np.concatenate([np.zeros((nb, 1)), np.cumsum(w, axis=1)], axis=1)
        SW = np.full((nD, nb, ne), np.nan, "f4"); Dip = np.zeros((nD, nb, ne), "f4"); NIN = np.zeros((nD, nb, ne), "f4")
        for k, wd in enumerate(W):
            def seg(i0, i1):
                return C[:, i1] - C[:, i0], Cn[:, i1] - Cn[:, i0]
            si, ni = seg(wd["a0"], wd["a1"]); sl, nl = seg(wd["l0"], wd["l1"]); sr, nr = seg(wd["r0"], wd["r1"])
            ok = (ni >= max(3, min_frac * wd["nin"])) & (nl >= max(3, min_frac * wd["nfl"])) & (nr >= max(3, min_frac * wd["nfl"]))
            with np.errstate(all="ignore"):
                dip = 0.5 * (sl / nl + sr / nr) - si / ni
                sw = dip / np.sqrt(1.0 / ni + 0.25 * (1.0 / nl + 1.0 / nr))
            sw[~ok] = np.nan
            SW[k] = sw; Dip[k] = dip; NIN[k] = ni
        rn0 = np.maximum(1.0, np.nan_to_num(_mad(SW, axis=2), nan=1.0))            # (nD, nb)

        def best(Smat):
            flat = np.where(np.isfinite(Smat), Smat, -np.inf).transpose(1, 0, 2).reshape(nb, nD * ne)
            a = flat.argmax(1); return a // ne, a % ne, flat[rows, a]

        for sign, name in ((1.0, "dip"), (-1.0, "pos")):
            kD, j, S = best(sign * SW / rn0[:, :, None])
            # leave-event-out noise: mask centres whose box or flanks touch the strongest event
            rn = np.empty_like(rn0)
            sep = np.abs(t[None, :] - t[j][:, None])                                 # (nb, ne)
            for k in range(nD):
                excl = sep < (0.5 * durs[kD][:, None] + 0.5 * durs[k] + flank[k] + 0.1)
                A = np.where(excl, np.nan, SW[k])
                r1 = _mad(A, axis=1)
                enough = np.isfinite(A).sum(1) >= 0.3 * np.isfinite(SW[k]).sum(1)
                rn[k] = np.where(enough & np.isfinite(r1), np.maximum(1.0, r1), rn0[k])
            Sn = sign * SW / rn[:, :, None]
            kD, j, S = best(Sn)
            o = out[name]; sl_ = slice(b0, b0 + nb)
            o["S"][sl_] = np.where(np.isfinite(S), S, 0); o["D"][sl_] = durs[kD]; o["t0"][sl_] = t[j]
            o["dip"][sl_] = sign * Dip[kD, rows, j]; o["nin"][sl_] = NIN[kD, rows, j]
            o["rn"][sl_] = rn[kD, rows]; o["Sw"][sl_] = o["S"][sl_] * rn[kD, rows]
            # strongest event of the opposite sign away from this event (centres whose box or flanks do not touch it;
            # same noise normalisation).  A box-shaped dip produces opposite-sign side lobes of about half its S/N where
            # a flank overlaps it; those are excluded here, real variability elsewhere in the series is not.
            sep = np.abs(t[None, :] - t[j][:, None])
            opp = np.full(nb, 0.0, "f4")
            for k in range(nD):
                excl = sep < (0.5 * durs[kD][:, None] + 0.5 * durs[k] + flank[k] + 0.1)
                A = np.where(excl | ~np.isfinite(Sn[k]), -np.inf, -Sn[k])
                opp = np.maximum(opp, A.max(1))
            o["oppfar"][sl_] = np.where(np.isfinite(opp), opp, 0)
            if name == "dip":
                sep = np.abs(t[None, :] - t[j][:, None])
                for k in range(nD):
                    Sn[k][sep < (0.5 * durs[kD][:, None] + 0.5 * durs[k] + 0.25)] = np.nan
                kD2, j2, Sb = best(Sn)
                o2 = out["dip2"]
                o2["S"][sl_] = np.where(np.isfinite(Sb), Sb, 0); o2["D"][sl_] = durs[kD2]; o2["t0"][sl_] = t[j2]
                o2["dip"][sl_] = Dip[kD2, rows, j2]; o2["nin"][sl_] = NIN[kD2, rows, j2]
                o2["rn"][sl_] = rn[kD2, rows]; o2["Sw"][sl_] = o2["S"][sl_] * rn[kD2, rows]
    return out


def event_metrics(z, t, t0, D, gap=0.1, flank=1.5):
    """Shape metrics of a box event (per star, vectorised over stars with their own t0, D).
    Returns dict: frac_low (fraction of in-box points below the flank mean), S_drop2 (white S/N after
    removing the two lowest in-box points), vshape (mean of the central third minus mean of the outer
    thirds, in units of the dip; ~0 for a box, strongly negative for a V), chi2_in (reduced chi2 of the
    in-box points about their mean), slope (flank-mean difference right-left in units of the dip),
    oot_mad (robust scatter of z outside the event; 1 = quiet)."""
    n, ne = z.shape
    dt = t[None, :] - np.asarray(t0)[:, None]
    Dh = np.asarray(D)[:, None]
    inb = np.abs(dt) <= Dh / 2
    fl = np.clip(Dh, 1.0, 2.0)
    L = (dt < -Dh / 2 - gap) & (dt >= -Dh / 2 - gap - fl)
    R = (dt > Dh / 2 + gap) & (dt <= Dh / 2 + gap + fl)
    w = np.isfinite(z)
    def mean(mask):
        m = mask & w
        return np.where(m, z, 0).sum(1) / np.maximum(m.sum(1), 1), m.sum(1)
    mi, ni = mean(inb); ml, nl = mean(L); mr, nr = mean(R)
    base = 0.5 * (ml + mr)
    dip = base - mi
    zi = np.where(inb & w, z, np.nan)
    frac_low = np.nansum(zi < base[:, None], axis=1) / np.maximum(ni, 1)
    zs = np.sort(np.where(np.isfinite(zi), zi, np.inf), axis=1)
    n2 = np.maximum(ni - 2, 1)
    cs = np.cumsum(np.where(np.isfinite(zs), zs, 0), axis=1)
    tot = cs[:, -1]
    m_drop = (tot - cs[:, 1]) / n2
    S_drop2 = (base - m_drop) / np.sqrt(1.0 / n2 + 0.25 * (1.0 / np.maximum(nl, 1) + 1.0 / np.maximum(nr, 1)))
    cen = np.abs(dt) <= Dh / 6
    mc, nc = mean(cen); mo, no = mean(inb & ~cen)
    with np.errstate(all="ignore"):
        vshape = (mc - mo) / np.where(dip != 0, dip, np.nan)
        chi2_in = np.nansum((zi - mi[:, None]) ** 2, axis=1) / np.maximum(ni - 1, 1)
        slope = (mr - ml) / np.where(dip != 0, dip, np.nan)
    oot = np.where(~(np.abs(dt) <= Dh / 2 + gap) & w, z, np.nan)
    oot_mad = _mad(oot, axis=1)
    # largest run of consecutive valid in-box points below baseline - 1 sigma is not needed; keep simple
    return dict(dip=dip, n_in=ni, n_l=nl, n_r=nr, frac_low=frac_low, S_drop2=S_drop2, vshape=vshape,
                chi2_in=chi2_in, slope=slope, oot_mad=oot_mad, base=base)


def box_stat(z, t, t0, D, gap=0.1):
    """White-noise box S/N and dip (sigma units) at given (t0, D) per star: used to test the event in a
    second flux type and in the centroid / background series."""
    dt = t[None, :] - np.asarray(t0)[:, None]
    Dh = np.asarray(D)[:, None]
    fl = np.clip(Dh, 1.0, 2.0)
    w = np.isfinite(z)
    inb = (np.abs(dt) <= Dh / 2) & w
    L = (dt < -Dh / 2 - gap) & (dt >= -Dh / 2 - gap - fl) & w
    R = (dt > Dh / 2 + gap) & (dt <= Dh / 2 + gap + fl) & w
    z0 = np.where(w, z, 0)
    ni, nl, nr = inb.sum(1), L.sum(1), R.sum(1)
    with np.errstate(all="ignore"):
        dip = 0.5 * ((z0 * L).sum(1) / nl + (z0 * R).sum(1) / nr) - (z0 * inb).sum(1) / ni
        S = dip / np.sqrt(1.0 / ni + 0.25 * (1.0 / nl + 1.0 / nr))
    return S, dip


# ----------------------------------------------------------------------------- periodic box search (BLS)
def period_grid(T_h, pmin_h=2.4, pmax_h=None, dmin_h=0.4, over=3.0):
    """Trial periods (hours): dP/P = dmin / (over * T), from pmin to pmax (default: the baseline T)."""
    pmax_h = T_h if pmax_h is None else pmax_h
    step = dmin_h / (over * T_h)
    return np.exp(np.arange(np.log(pmin_h), np.log(pmax_h), step))


def bls(z, t, periods, binw=0.2, qmax=0.25, dmax_h=2.5, block=25000, zclip=8.0):
    """Box least squares on a shared time grid.  z: (n, ne) unit-variance residuals with NaN (set to 0
    weight).  For each period the points are folded and summed into phase bins of width ~binw hours;
    boxes of 1..m bins (duration <= min(qmax P, dmax_h)) slide over the bins.  The statistic for a box is
        S = -(sum_in / n_in - sum_out / n_out) / sqrt(1/n_in + 1/n_out)      (dip positive)
    Returns per star, for dips and for brightenings (mirror control): best S, period, epoch of box centre
    (hours since start), duration, dip (sigma units), n_in, number of distinct transits covered, and SDE =
    (S_best - median over periods of the per-period maximum) / robust scatter of that spectrum."""
    n, ne = z.shape
    res = {}
    for sgn in ("dip", "pos"):
        res[sgn] = dict(S=np.full(n, -np.inf, "f4"), P=np.zeros(n, "f4"), t0=np.zeros(n, "f4"), D=np.zeros(n, "f4"),
                        dip=np.zeros(n, "f4"), nin=np.zeros(n, "f4"), ntr=np.zeros(n, "i2"), SDE=np.zeros(n, "f4"))
    for b0 in range(0, n, block):
        zz = z[b0:b0 + block]
        w = np.isfinite(zz)
        z0 = np.clip(np.where(w, zz, 0), -zclip, zclip).astype("f4")
        wf = w.astype("f4")
        nb_ = len(zz)
        tot = z0.sum(1); ntot = wf.sum(1)
        spec = {s: np.zeros((len(periods), nb_), "f4") for s in ("dip", "pos")}
        cur = {s: dict(S=np.full(nb_, -np.inf, "f4"), ip=np.zeros(nb_, "i4"), k=np.zeros(nb_, "i4"), m=np.zeros(nb_, "i4"),
                       dip=np.zeros(nb_, "f4"), nin=np.zeros(nb_, "f4")) for s in ("dip", "pos")}
        nbins_list = []
        for ip, P in enumerate(periods):
            nbin = int(np.clip(round(P / binw), 8, 200))
            nbins_list.append(nbin)
            ph = np.mod(t, P) / P
            kb = np.minimum((ph * nbin).astype(int), nbin - 1)
            order = np.argsort(kb, kind="stable")
            ks = kb[order]
            starts = np.searchsorted(ks, np.arange(nbin))
            present = np.r_[starts[1:], len(ks)] > starts
            def binsum(A):
                B = np.add.reduceat(A[:, order], np.minimum(starts, len(ks) - 1), axis=1)
                B[:, ~present] = 0
                return B
            sb = binsum(z0); nbv = binsum(wf)
            mmax = max(1, int(min(qmax * P, dmax_h) / (P / nbin)))
            # circular cumulative sums
            cs = np.cumsum(np.concatenate([sb, sb[:, :mmax]], axis=1), axis=1)
            cn = np.cumsum(np.concatenate([nbv, nbv[:, :mmax]], axis=1), axis=1)
            cs = np.concatenate([np.zeros((nb_, 1), "f4"), cs], axis=1); cn = np.concatenate([np.zeros((nb_, 1), "f4"), cn], axis=1)
            bestS = {s: np.full(nb_, -np.inf, "f4") for s in ("dip", "pos")}
            for m in [m_ for m_ in (1, 2, 3, 4, 6, 8, 10, 12) if m_ <= mmax]:
                si = cs[:, m:m + nbin] - cs[:, :nbin]; ni = cn[:, m:m + nbin] - cn[:, :nbin]
                no = ntot[:, None] - ni
                with np.errstate(all="ignore"):
                    d = (tot[:, None] - si) / no - si / ni
                    S = d / np.sqrt(1.0 / ni + 1.0 / no)
                S[(ni < 4) | (no < 10)] = 0
                for sgn, sg in (("dip", 1.0), ("pos", -1.0)):
                    SS = sg * S
                    k = SS.argmax(1); v = SS[np.arange(nb_), k]
                    bestS[sgn] = np.maximum(bestS[sgn], v)
                    c = cur[sgn]; up = v > c["S"]
                    if up.any():
                        c["S"][up] = v[up]; c["ip"][up] = ip; c["k"][up] = k[up]; c["m"][up] = m
                        c["dip"][up] = (sg * d[np.arange(nb_), k])[up]; c["nin"][up] = ni[np.arange(nb_), k][up]
            for sgn in ("dip", "pos"): spec[sgn][ip] = bestS[sgn]
        nbins_arr = np.array(nbins_list)
        for sgn in ("dip", "pos"):
            c = cur[sgn]; o = res[sgn]
            P = periods[c["ip"]]; nbin = nbins_arr[c["ip"]]
            o["S"][b0:b0 + block] = c["S"]; o["P"][b0:b0 + block] = P
            o["D"][b0:b0 + block] = c["m"] * P / nbin
            ph0 = (c["k"] + 0.5 * c["m"]) / nbin
            o["t0"][b0:b0 + block] = np.mod(ph0, 1.0) * P
            o["dip"][b0:b0 + block] = c["dip"]; o["nin"][b0:b0 + block] = c["nin"]
            sp = spec[sgn]
            med = np.median(sp, axis=0); sd = _mad(sp, axis=0)
            o["SDE"][b0:b0 + block] = (c["S"] - med) / np.where(sd > 0, sd, np.nan)
            # number of distinct transit epochs with at least 2 exposures inside the box
            t0s = o["t0"][b0:b0 + block]; Ds = o["D"][b0:b0 + block]
            ntr = np.zeros(nb_, "i2")
            ncyc = int(np.ceil(t.max() / periods.min())) + 1
            for q in range(ncyc):
                cen = t0s + q * P
                ntr += ((np.abs(t[None, :] - cen[:, None]) <= Ds[:, None] / 2) & w).sum(1) >= 2
            o["ntr"][b0:b0 + block] = ntr
    return res


def fold_stats(z, t, P, t0, D):
    """Per-star vetting statistics of a periodic box signal (P, t0, D in hours; arrays over stars):
    odd/even dip difference in sigma, secondary-eclipse S/N at phase 0.5, per-transit dips."""
    n, ne = z.shape
    P = np.asarray(P, "f8")[:, None]; t0 = np.asarray(t0, "f8")[:, None]; D = np.asarray(D, "f8")[:, None]
    cyc = np.round((t[None, :] - t0) / P)
    dt = t[None, :] - t0 - cyc * P
    w = np.isfinite(z); z0 = np.where(w, z, 0)
    inb = (np.abs(dt) <= D / 2) & w
    oot = (np.abs(dt) > D / 2 + 0.1) & w
    def mean(m):
        return (z0 * m).sum(1) / np.maximum(m.sum(1), 1), m.sum(1)
    mo, no = mean(oot)
    me, ne_ = mean(inb & (np.mod(cyc, 2) == 0)); md, nd = mean(inb & (np.mod(cyc, 2) == 1))
    with np.errstate(all="ignore"):
        oddeven = (md - me) / np.sqrt(1.0 / np.maximum(ne_, 1) + 1.0 / np.maximum(nd, 1))
    oddeven[(ne_ < 3) | (nd < 3)] = np.nan
    dt2 = np.mod(t[None, :] - t0 + P / 2, P) - P / 2            # phase relative to t0, then secondary at +-P/2
    sec = (np.abs(np.abs(dt2) - P / 2) <= D / 2) & w
    ms, ns = mean(sec)
    oot2 = oot & ~sec
    mo2, no2 = mean(oot2)
    with np.errstate(all="ignore"):
        S_sec = (mo2 - ms) / np.sqrt(1.0 / np.maximum(ns, 1) + 1.0 / np.maximum(no2, 1))
    S_sec[ns < 3] = np.nan
    mi, ni = mean(inb)
    # per-transit S/N (dip of each epoch against the global out-of-transit level, white noise)
    cmin = int(np.floor(np.nanmin((t[0] - t0) / P))) - 1; cmax = int(np.ceil(np.nanmax((t[-1] - t0) / P))) + 1
    Sq2 = np.zeros(n); Sqmax2 = np.zeros(n); ntr_sig = np.zeros(n, "i2"); ntr_cov = np.zeros(n, "i2")
    for q in range(cmin, cmax + 1):
        if q - cmin > 400: break
        mq = inb & (cyc == q)
        nq = mq.sum(1)
        if not nq.any(): continue
        with np.errstate(all="ignore"):
            Sq = (mo - (z0 * mq).sum(1) / np.maximum(nq, 1)) * np.sqrt(nq)
        Sq = np.where(nq >= 4, Sq, 0.0)
        ntr_cov += nq >= 4; ntr_sig += Sq >= 3.0
        Sq2 += np.clip(Sq, 0, None) ** 2; Sqmax2 = np.maximum(Sqmax2, np.clip(Sq, 0, None) ** 2)
    with np.errstate(all="ignore"):
        dom = Sqmax2 / Sq2
    return dict(oddeven=oddeven, S_sec=S_sec, n_even=ne_, n_odd=nd, n_sec=ns, dip_all=mo - mi,
                dip_even=mo - me, dip_odd=mo - md, dip_sec=mo2 - ms, ntr_cov=ntr_cov, ntr_sig=ntr_sig, dom=dom)


# ----------------------------------------------------------------------------- transit models
def a_over_rs(P_d, rho_sun):
    """a/R* for a circular orbit: 4.2066 (P/1 d)^(2/3) (rho/rho_sun)^(1/3)."""
    return 4.2066 * np.asarray(P_d) ** (2.0 / 3.0) * np.asarray(rho_sun) ** (1.0 / 3.0)


def transit_duration_h(P_d, rho_sun, k=0.1, b=0.0):
    """Total (first to fourth contact) duration in hours for a circular orbit."""
    ar = a_over_rs(P_d, rho_sun)
    x = np.sqrt(np.clip((1 + k) ** 2 - b ** 2, 0, None)) / ar
    return 24.0 * np.asarray(P_d) / np.pi * np.arcsin(np.clip(x, 0, 1))


_GRID = None
def _disc_grid(ng=9):
    global _GRID
    if _GRID is None:
        g = (np.arange(ng) + 0.5) / ng * 2 - 1
        X, Y = np.meshgrid(g, g)
        m = X ** 2 + Y ** 2 <= 1
        _GRID = (X[m], Y[m])
    return _GRID


def ld_transit(sep, k, u1=0.30, u2=0.25):
    """Relative flux deficit of a quadratically limb-darkened star for planet/star radius ratio k at
    projected centre separations `sep` (stellar radii): numerical integration over the planet disc
    (61 sample points), exact enough (<2 percent of the depth) for injection tests."""
    gx, gy = _disc_grid()
    sep = np.asarray(sep, "f8")
    k = np.broadcast_to(np.asarray(k, "f8"), sep.shape)
    out = np.zeros(sep.shape)
    act = sep < 1 + k
    if not act.any(): return out
    s = sep[act][:, None]; kk = k[act][:, None]
    x = s + kk * gx[None, :]; y = kk * gy[None, :]
    r2 = x * x + y * y
    ins = r2 < 1
    mu = np.sqrt(np.clip(1 - r2, 0, 1))
    I = (1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2) * ins
    norm = 1 - u1 / 3 - u2 / 6                      # disc-integrated intensity / pi
    out[act] = (I.mean(1) * kk[:, 0] ** 2) / norm
    return out


def transit_lc(t_h, P_d, t0_h, k, rho_sun, b, shape="ld", texp_h=0.0):
    """Fractional flux deficit (>=0) at times t_h (hours) for arrays of per-star parameters
    (broadcast as (n, 1) against t (ne,)).  shape "box": depth k^2 for |dt| < D/2 with the total
    duration D of the (k, rho, b, P) geometry; "ld": limb-darkened disc crossing."""
    P_h = np.asarray(P_d, "f8")[:, None] * 24.0
    t0 = np.asarray(t0_h, "f8")[:, None]; k = np.asarray(k, "f8")[:, None]
    b = np.asarray(b, "f8")[:, None]; rho = np.asarray(rho_sun, "f8")[:, None]
    dt = np.mod(t_h[None, :] - t0 + P_h / 2, P_h) - P_h / 2
    ar = a_over_rs(P_h / 24.0, rho)
    if shape == "box":
        D = transit_duration_h(P_h / 24.0, rho, k, b)
        return np.where(np.abs(dt) <= D / 2, k ** 2, 0.0)
    phi = 2 * np.pi * dt / P_h
    sep = np.sqrt((ar * np.sin(phi)) ** 2 + (b * np.cos(phi)) ** 2)
    sep = np.where(np.abs(phi) < np.pi / 2, sep, 99.0)
    return ld_transit(sep, np.broadcast_to(k, sep.shape))
