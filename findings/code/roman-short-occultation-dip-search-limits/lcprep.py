"""Core routines for the M13 time-series search (adapted from code/lmc/lcsearch.py; changes: three flux
types with a per-star choice, dither-cycle median detrending for the dithered date, flare trigger,
batch periodogram, 6-phase comb test): loading light-curve matrices, detrending,
matched-filter trigger, Paczynski (PSPL) fitting and per-candidate cut metrics.

Conventions
-----------
* A "set" is one (detector, date) pair; light curves are searched per set.
* F  : raw flux matrix (n_star, n_exp), nJy, NaN where invalid.
* r  : detrended fractional residual (flux / median - 1, minus systematics model).
* z  : r / (sigma_star * s_exp)  (per-star robust scatter times per-exposure noise scale).
* Time unit for the search is hours since the first exposure of the set.
"""
import os, sys, json, warnings
import numpy as np
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__))
from common import *

LCDIR = LCSRC
EE = {"psf": 1.0, "ap01": 0.5183, "ap02": 0.6927, "ap04": 0.8262}   # encircled-energy fractions (catalogue metadata, F146)
EE02 = EE["ap02"]
FLUXES = ("psf", "ap02", "ap04")
DITHER_PERIOD = 36     # date B: the pointing pattern repeats every 36 exposures (12 sub-pixel steps x 3 slow steps)
DECOR = {0: "fourier", 1: "fourier"}   # per-date per-star decorrelation (set by the pilot on controls; see cuts.json history)
if os.environ.get("LMCSHORT_DECOR"):          # pilot only: "fourier,dmed" etc.
    DECOR = dict(enumerate(os.environ["LMCSHORT_DECOR"].split(",")))
NPHASE = 12            # exposures per sub-pixel dither cycle (comb test)
BAD_PFLAG = (1 << 1) | (1 << 12)     # psf_flags bits found (on pilot data) to mark wild PSF fits
MAG_EDGES = np.array([18.0, 19.5, 20.5, 21.5])   # 5 magnitude bins for the common mode
NCELL = 4                                         # 4x4 spatial cells per detector
NHARM_TERMS = 12


# ----------------------------------------------------------------------------- loading
def load_set(det, date, names=("psf", "ap02", "ap04", "dx", "dy", "iflag", "pflag", "err")):
    import pandas as pd
    L = os.path.join(LCDIR, f"{det}_d{date}_")
    d = {k: np.load(L + k + ".npy", mmap_mode="r") for k in names}
    d["ref"] = pd.read_parquet(L + "ref.parquet")
    d["inf"] = pd.read_csv(L + "exposures.csv")
    d["t"] = ((d["inf"].mjd_mid.values - d["inf"].mjd_mid.values.min()) * 24.0)
    d["det"], d["date"] = det, date
    return d


def valid_flux(S, name="psf"):
    """Flux matrix as float32 with NaN at invalid points (non-finite, <=0, bad PSF-fit flags,
    DO_NOT_USE)."""
    F = np.array(S[name], dtype="f4")
    bad = ~np.isfinite(F) | (F <= 0)
    if name == "psf":
        bad |= (np.asarray(S["pflag"]) & BAD_PFLAG) != 0
    bad |= (np.asarray(S["iflag"]) & 1) != 0
    F[bad] = np.nan
    return F


def star_xy(ref, inf, idx=None):
    """Predicted pixel position of each reference star in each exposure (affine alignment)."""
    xr = ref.x_psf.values.astype("f8"); yr = ref.y_psf.values.astype("f8")
    if idx is not None: xr, yr = xr[idx], yr[idx]
    X = (inf.sx.values + 2044)[None, :] + inf.axx.values[None, :] * (xr[:, None] - 2044) + inf.axy.values[None, :] * (yr[:, None] - 2044)
    Y = (inf.sy.values + 2044)[None, :] + inf.ayx.values[None, :] * (xr[:, None] - 2044) + inf.ayy.values[None, :] * (yr[:, None] - 2044)
    return X, Y


# ----------------------------------------------------------------------------- detrending
def _mad(a, axis=None, keepdims=False):
    m = np.nanmedian(a, axis=axis, keepdims=True)
    return 1.4826 * np.nanmedian(np.abs(a - m), axis=axis, keepdims=keepdims)


def common_mode(r, mag, x, y, good):
    """Per-exposure common-mode systematics as a function of magnitude bin and detector
    position: medians of r over `good` stars in 5 mag bins x 4x4 cells, interpolated
    bilinearly in position and linearly in magnitude.  Returns cm matrix (n, ne)."""
    n, ne = r.shape
    mb = np.digitize(mag, MAG_EDGES)                       # 0..4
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
    # interpolation weights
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
    return cm


def phase_basis(px, py):
    """Pixel-phase Fourier basis (12 terms + constant) for positions px, py (..., ne)."""
    tp = 2 * np.pi
    cols = [np.ones_like(px)]
    for h in (1, 2):
        cols += [np.cos(tp * h * px), np.sin(tp * h * px), np.cos(tp * h * py), np.sin(tp * h * py)]
    cols += [np.cos(tp * (px + py)), np.sin(tp * (px + py)), np.cos(tp * (px - py)), np.sin(tp * (px - py))]
    return np.stack(cols, axis=-1)


def phase_decorrelate(r, ref, inf, chunk=3000, nsig=4.0):
    """Per-star robust linear fit of the pixel-phase basis to r; returns residual (in place
    semantics: a new array) and the fitted model amplitude rms per star."""
    n, ne = r.shape
    out = np.empty_like(r); amp = np.zeros(n, "f4")
    for s in range(0, n, chunk):
        idx = np.arange(s, min(n, s + chunk))
        X, Y = star_xy(ref, inf, idx)
        M = phase_basis(X.astype("f4"), Y.astype("f4")).astype("f4")          # (m, ne, 13)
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
    """Subtract, per star, the median of the samples taken at each of the `period` positions of the
    repeating dither cycle (date 0: 10 samples per position).  Removes any flux systematic that is a
    function of the sub-pixel position (intra-pixel response, neighbour contamination, pixel defects)."""
    n, ne = r.shape
    nc = ne // period
    out = r.copy()
    rr = r[:, :nc * period].reshape(n, nc, period)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        med = np.nanmedian(rr, axis=1, keepdims=True)
    med = np.nan_to_num(med)
    out[:, :nc * period] = (rr - med).reshape(n, nc * period)
    return out


def prep(F, ref, keep_cm=True):
    """Stage 1 of detrending (ensemble level): normalise each star by its median and remove
    the per-exposure common mode (function of magnitude bin and detector position), estimated
    from quiet, well-measured stars.  Returns dict with r (n, ne), med, mag, usable, good, cm."""
    n, ne = F.shape
    nval = np.isfinite(F).sum(1)
    med = np.nanmedian(F, axis=1)
    usable = (nval >= 0.5 * ne) & np.isfinite(med) & (med > 0)
    r = (F / med[:, None] - 1).astype("f4")
    r[~usable] = np.nan
    mag = ab_mag(np.where(usable, med, np.nan))
    sraw = _mad(r, axis=1)
    x = ref.x_psf.values; y = ref.y_psf.values
    mb = np.digitize(np.nan_to_num(mag, nan=99), MAG_EDGES)
    good = usable & (nval >= 0.9 * ne)
    for b in range(len(MAG_EDGES) + 1):          # quiet stars only for the common mode
        inb = good & (mb == b)
        if inb.any(): good[inb] = sraw[inb] < 3 * np.nanmedian(sraw[inb])
    cm = common_mode(r, np.nan_to_num(mag, nan=22.0), x, y, good)
    r -= cm
    return dict(r=r, med=med, mag=mag, usable=usable, good=good, cm=cm if keep_cm else None,
                cm_med=np.nanmedian(cm[good], axis=0))


def finish(r, ref, inf, good=None, s_exp=None, bad_exp=None, cm_med=None, decor=True):
    """Stage 2 of detrending (per star): pixel-phase decorrelation, robust per-star scatter,
    per-exposure noise scale.  If s_exp/bad_exp are given (from the full real ensemble) they
    are applied as-is, so that a subset of stars (e.g. injected ones) is treated exactly like
    the full sample.  `ref` must be row-aligned with r."""
    if decor == "fourier" or decor is True:
        r, amp = phase_decorrelate(r, ref, inf)
    elif decor == "dmed":
        r0 = r; r = dither_median(r0); amp = np.nanstd(r0 - r, axis=1).astype("f4")
    else:
        r = r.copy(); amp = np.zeros(len(r), "f4")
    r -= np.nanmedian(r, axis=1, keepdims=True)
    sig = _mad(r, axis=1)
    with np.errstate(all="ignore"):
        z = r / sig[:, None]
    if s_exp is None:
        s_exp = 1.4826 * np.nanmedian(np.abs(z[good]), axis=0)
        s_exp = s_exp / np.nanmedian(s_exp)
        bad_exp = ~np.isfinite(s_exp) | (s_exp > 2.0) | (cm_med < -0.01)
        s_exp = np.clip(np.nan_to_num(s_exp, nan=1.0), 0.8, None)
    z /= s_exp[None, :]
    z[:, bad_exp] = np.nan; r[:, bad_exp] = np.nan
    k = _mad(z, axis=1)                                   # renormalise so MAD(z)=1
    with np.errstate(all="ignore"):
        z /= k[:, None]
    sig = sig * k
    return dict(r=r, z=z, sigma=sig, s_exp=s_exp, bad_exp=bad_exp, nvalid=np.isfinite(z).sum(1), phase_amp=amp)


def detrend(F, ref, inf, decor=True, keep_cm=False):
    """Full detrending of one flux matrix (prep + finish on all stars)."""
    P = prep(F, ref, keep_cm=keep_cm)
    D = finish(P["r"], ref, inf, good=P["good"], cm_med=P["cm_med"], decor=decor)
    D.update(med=P["med"], mag=P["mag"], usable=P["usable"], good_cm=P["good"], cm_med=P["cm_med"], cm=P["cm"])
    D["sigma"][~P["usable"]] = np.nan
    return D


def detrend_subset(Fsub, ids, P, D, ref, inf, decor=True):
    """Detrend a subset of (possibly modified, e.g. injected) raw light curves exactly as the
    full sample: own median normalisation, the ensemble common mode P['cm'] of those stars,
    per-star pixel-phase decorrelation, ensemble per-exposure noise scale / bad exposures."""
    med = np.nanmedian(Fsub, axis=1)
    r = (Fsub / med[:, None] - 1).astype("f4") - P["cm"][ids]
    out = finish(r, ref.iloc[ids], inf, s_exp=D["s_exp"], bad_exp=D["bad_exp"], decor=decor)
    out["med"] = med; out["mag"] = ab_mag(med)
    return out


# ----------------------------------------------------------------------------- PSPL
def pspl_A(u):
    u = np.maximum(u, 1e-6)
    return (u * u + 2) / (u * np.sqrt(u * u + 4))


def pspl_excess(t, t0, tE, u0):
    return pspl_A(np.sqrt(u0 * u0 + ((t - t0) / tE) ** 2)) - 1.0


def hwhm_over_tE(u0):
    """tau = HWHM / tE for impact parameter u0 (numerical)."""
    from scipy.optimize import brentq
    half = 0.5 * (pspl_A(u0) - 1)
    return brentq(lambda tau: pspl_A(np.hypot(u0, tau)) - 1 - half, 1e-6, 1e3)


HW_GRID = np.array([1.5, 2.5, 4, 6, 9, 14, 21, 32, 48, 72, 108, 160])      # HWHM in cadences
U0_GRID = np.array([0.1, 1.0])


def template_bank(ne, bad_exp=None):
    """Zero-mean, unit-norm PSPL-shaped templates on the exposure index grid.
    Returns T (ntemp, ne) float32 and a table (hw, u0, i0)."""
    i = np.arange(ne, dtype="f8")
    rows, tab = [], []
    ok = np.ones(ne, bool) if bad_exp is None else ~bad_exp
    for u0 in U0_GRID:
        tau = hwhm_over_tE(u0)
        for hw in HW_GRID:
            if 2 * hw > 0.5 * ne: continue            # FWHM must be < half the series
            tE = hw / tau
            step = max(1, int(hw / 3))
            for i0 in range(0, ne, step):
                T = pspl_excess(i, i0, tE, u0) * ok
                T = T - T[ok].mean(); T[~ok] = 0
                nrm = np.sqrt((T ** 2).sum())
                if nrm <= 0: continue
                rows.append((T / nrm).astype("f4")); tab.append((hw, u0, i0))
    return np.array(rows), np.array(tab)


def trigger(z, T, block=20000):
    """Matched-filter trigger.  Returns (Spos, kpos, Sneg, kneg): the maximum over templates of
    +z.T and of -z.T, and the template indices.  z is winsorised at +-6 first."""
    n = z.shape[0]
    Sp = np.zeros(n, "f4"); kp = np.zeros(n, "i4"); Sn = np.zeros(n, "f4"); kn = np.zeros(n, "i4")
    for s in range(0, n, block):
        zz = np.clip(np.nan_to_num(z[s:s + block]), -6, 6)
        P = zz @ T.T
        kp[s:s + block] = P.argmax(1); Sp[s:s + block] = P.max(1)
        kn[s:s + block] = P.argmin(1); Sn[s:s + block] = -P.min(1)
    return Sp, kp, Sn, kn


def flare_bank(ne):
    """One-sided templates: zero before i1, exp(-(i-i1)/tau) after (instant rise)."""
    i = np.arange(ne, dtype="f8")
    taus = np.array([1, 2, 3, 5, 8, 12, 20, 32, 50, 80, 130, 200.0])
    G = []; tab = []
    for i1 in range(ne):
        for tau in taus:
            g = np.where(i >= i1, np.exp(-(i - i1) / tau), 0.0)
            G.append(g); tab.append((i1, tau))
    return np.array(G, "f4"), np.array(tab)


def _lin2(y, w, g):
    """Weighted linear fit y = b + a*g for many templates g (k, ne); returns chi2 (k,), a, b."""
    Sw = w.sum(); Sy = (w * y).sum()
    Sg = g @ w; Sgg = (g * g) @ w; Sgy = g @ (w * y)
    det = Sw * Sgg - Sg ** 2
    det = np.where(np.abs(det) < 1e-12, np.nan, det)
    a = (Sw * Sgy - Sg * Sy) / det; b = (Sy - a * Sg) / Sw
    chi2 = (w * y * y).sum() - 2 * a * Sgy - 2 * b * Sy + a * a * Sgg + 2 * a * b * Sg + b * b * Sw
    return chi2, a, b


def fit_pspl(ti, y, w, init):
    """Blended PSPL fit in exposure-index time.  y is the light curve in sigma units
    (z = r / sigma), w are 0/1 weights.  Model: m(t) = b + a * (A(t) - 1) / (A(u0) - 1),
    i.e. a flat baseline b plus a Paczynski-shaped bump of peak height a >= 0 (sigma units).
    Because a is free at fixed u0, this is the blended PSPL model (blend fraction implicit:
    fs = a * sigma / (A(u0) - 1)).  Non-linear parameters: i0 (peak epoch index), ln tE
    (exposures), u0; a and b are solved linearly.  Returns dict with chi2 and 1-sigma errors."""
    from scipy.optimize import least_squares
    g = w > 0
    tt = ti[g]; yy = y[g]; sw = np.sqrt(w[g])

    def shape(p):
        i0, ltE, u0 = p
        e = pspl_excess(tt, i0, np.exp(ltE), abs(u0) + 1e-4)
        return e / (pspl_A(abs(u0) + 1e-4) - 1)

    def lin(p):
        s = shape(p)
        Sw = (sw * sw).sum(); Ss = (sw * sw * s).sum(); Sss = (sw * sw * s * s).sum()
        Sy = (sw * sw * yy).sum(); Ssy = (sw * sw * s * yy).sum()
        det = Sw * Sss - Ss * Ss
        if abs(det) < 1e-12: return 0.0, Sy / Sw, s
        a = (Sw * Ssy - Ss * Sy) / det; b = (Sy - a * Ss) / Sw
        if a < 0: a = 0.0; b = Sy / Sw
        return a, b, s

    def resid(p):
        a, b, s = lin(p)
        return sw * (yy - b - a * s)

    best = None
    span = tt.max() - tt.min()
    for p0 in init:
        try:
            res = least_squares(resid, p0, bounds=([tt.min() - 0.1 * span, np.log(0.3), 0.0], [tt.max() + 0.1 * span, np.log(4 * span + 10), 3.0]),
                                x_scale=[max(1.0, np.exp(p0[1])), 0.3, 0.3], max_nfev=80, ftol=1e-5, xtol=1e-5, gtol=1e-5)
        except Exception:
            continue
        c2 = float((res.fun ** 2).sum())
        if best is None or c2 < best[0]: best = (c2, res.x, res)
    if best is None: return None
    c2, p, res = best
    a, b, s = lin(p)
    # uncertainties (4 non-linear+linear params; numerical covariance of i0, ltE, u0, a, b)
    def full(q):
        e = pspl_excess(tt, q[0], np.exp(q[1]), abs(q[2]) + 1e-4) / (pspl_A(abs(q[2]) + 1e-4) - 1)
        return sw * (yy - q[4] - q[3] * e)
    q = np.array([p[0], p[1], p[2], a, b]); J = np.zeros((len(tt), 5)); f0 = full(q)
    for k in range(5):
        h = 1e-4 * max(1.0, abs(q[k])); qq = q.copy(); qq[k] += h; J[:, k] = (full(qq) - f0) / h
    try:
        cov = np.linalg.pinv(J.T @ J); perr = np.sqrt(np.clip(np.diag(cov), 0, None))
    except Exception:
        perr = np.full(5, np.nan)
    return dict(chi2=c2, i0=float(p[0]), tE=float(np.exp(p[1])), u0=float(abs(p[2]) + 1e-4), a=float(a), b=float(b),
                e_i0=float(perr[0]), e_ltE=float(perr[1]), e_u0=float(perr[2]), e_a=float(perr[3]), e_b=float(perr[4]),
                ndata=int(g.sum()))


def evaluate_star(z, s_exp_w, ti, T, Ttab, FB, kbest, aux=None):
    """All cut metrics for one light curve in z units (NaN = invalid).  `T`/`Ttab` is the
    PSPL template bank, `FB` the flare bank tuple, `kbest` the index of the triggering
    template, `aux` optional dict with z_ap (aperture light curve in its own sigma units),
    sig, sig_ap, med, med_ap, dx, dy."""
    out = {}
    # z is whitened per exposure (z = r / sigma / s_exp).  A real flux excess is NOT whitened, so all fits are
    # done on the un-whitened series y = z * s_exp with weights 1 / s_exp^2 (exact weighted least squares);
    # point statistics (residual chi2, counts above threshold, MADs) use residuals divided by s_exp again.
    sx = np.ones(len(z)) if s_exp_w is None else np.asarray(s_exp_w[0], "f8")
    valid = np.isfinite(z).astype("f8")
    w = valid / sx ** 2
    y = np.nan_to_num(z).astype("f8") * sx
    nval = int(valid.sum())
    hw, u0g, i0g = Ttab[kbest]
    init = []
    for u0 in (0.15, 1.0):
        init.append([i0g, np.log(hw / hwhm_over_tE(u0)), u0])
    fit = fit_pspl(ti, y, w, init)
    if fit is None:
        return dict(fit_ok=False)
    out.update(fit); out["fit_ok"] = True
    mean = (w * y).sum() / w.sum()
    chi2_const = float((w * (y - mean) ** 2).sum())
    out["chi2_const"] = chi2_const; out["dchi2"] = chi2_const - fit["chi2"]
    shape = pspl_excess(ti, fit["i0"], fit["tE"], fit["u0"]) / (pspl_A(fit["u0"]) - 1)
    model = fit["b"] + fit["a"] * shape
    res = (y - model) / sx                                # whitened residuals
    dz = (y - fit["b"]) / sx                              # whitened excess over the fitted baseline
    tau = hwhm_over_tE(fit["u0"]); hwfit = tau * fit["tE"]
    out["hwhm"] = float(hwfit)
    inev = (shape >= 0.5) & (w > 0)                       # within FWHM
    base = (shape < 0.1) & (w > 0)                        # baseline: model excess < 10% of peak
    before = base & (ti < fit["i0"]); after = base & (ti > fit["i0"])
    out["n_in"] = int(inev.sum()); out["n_before"] = int(before.sum()); out["n_after"] = int(after.sum())
    out["chi2_in_red"] = float((res[inev] ** 2).mean()) if inev.any() else np.nan
    out["mad_out"] = float(1.4826 * np.median(np.abs(res[base] - np.median(res[base])))) if base.sum() > 5 else np.nan
    if before.sum() >= 3 and after.sum() >= 3:
        mb_, ma_ = res[before].mean(), res[after].mean()
        # robust standard errors (MAD-based)
        eb = 1.4826 * np.median(np.abs(res[before] - np.median(res[before]))) / np.sqrt(before.sum())
        ea = 1.4826 * np.median(np.abs(res[after] - np.median(res[after]))) / np.sqrt(after.sum())
        out["base_step"] = float((np.median(res[after]) - np.median(res[before])) / max(1.2533 * np.hypot(ea, eb), 1e-6))
        out["base_step_abs"] = float(np.median(res[after]) - np.median(res[before]))      # sigma units (not used by frozen cuts)
    else:
        out["base_step"] = np.nan; out["base_step_abs"] = np.nan
    # run of consecutive positive bins around the peak
    wb = max(1, int(round(2 * hwfit / 5.0)))
    ne = len(ti)
    i0r = int(round(fit["i0"]))
    nb = 0; best_run = 0
    for off in range(wb):                                  # all bin phases
        edges = np.arange(off, ne + 1, wb)
        run = 0; mx = 0
        for e0 in edges[:-1]:
            sl = slice(e0, e0 + wb)
            nn = valid[sl].sum()
            zb = dz[sl][valid[sl] > 0].sum() / np.sqrt(nn) if nn >= max(1, wb // 2) else -99
            centre = e0 + 0.5 * wb
            if zb > 2.0 and abs(centre - fit["i0"]) <= 3 * hwfit + wb:
                run += 1; mx = max(mx, run)
            else:
                run = 0
        best_run = max(best_run, mx)
    out["n_run"] = int(best_run); out["bin_w"] = wb
    # number of individual points above +2 sigma inside the FWHM
    out["n_pts2"] = int(((dz > 2.0) & inev).sum())
    # peak dominated by few points? Delta chi2 after removing the 2 most deviant points
    dev = dz * valid
    top2 = np.argsort(-dev)[:2]
    w2 = w.copy(); w2[top2] = 0
    m2 = (w2 * y).sum() / w2.sum()
    c2c, a2, b2 = _lin2(y, w2, shape[None, :])
    out["dchi2_drop2"] = float((w2 * (y - m2) ** 2).sum() - c2c[0]) if np.isfinite(c2c[0]) else 0.0
    # dither-phase comb test: delta chi2 (shape fixed, a & b refit) after removing each of the
    # 12 dither phases in turn, rescaled by 12/11; keep the minimum
    c2all, _, _ = _lin2(y, w, shape[None, :])
    d_all = chi2_const - float(c2all[0])
    dmin = np.inf
    for ph in range(NPHASE):
        wp = w * ((np.arange(ne) % NPHASE) != ph)
        if (wp > 0).sum() < 10: continue
        mp_ = (wp * y).sum() / wp.sum()
        c2p, _, _ = _lin2(y, wp, shape[None, :])
        dmin = min(dmin, ((wp * (y - mp_) ** 2).sum() - float(c2p[0])) * NPHASE / (NPHASE - 1.0))
    out["dchi2_lin"] = d_all
    out["dchi2_dropphase"] = float(dmin) if np.isfinite(dmin) else 0.0
    # antisymmetric component (time-reversal asymmetry about t0), in sigma
    win = (np.abs(ti - fit["i0"]) <= 4 * hwfit) & (w > 0)
    anti = np.sign(ti - fit["i0"]) * shape / sx
    nrm = np.sqrt((anti[win] ** 2).sum())
    out["asym"] = float((dz[win] * anti[win]).sum() / nrm) if nrm > 0 else 0.0
    # corrected asymmetry statistic (added after unblinding, used only by the "E" selection): the same
    # projection applied to the RESIDUALS of the symmetric fit.  `asym` above is biased for events with
    # a large per-point amplitude because sum(sign * shape^2) does not vanish on a discrete time grid.
    out["asym_res"] = float((res[win] * anti[win]).sum() / nrm) if nrm > 0 else 0.0
    # rise/fall test: Delta chi2 when the two sides of the peak are allowed different widths
    # (same peak time, same height, same baseline; one extra parameter)
    best2 = np.inf; s_best = 1.0
    dt_ = ti - fit["i0"]
    for sc in (0.4, 0.5, 0.63, 0.8, 1.25, 1.6, 2.0, 2.5):
        # rising side compressed by sqrt(sc), falling side stretched by sqrt(sc)  (sc > 1: slow decay)
        tE1 = fit["tE"] / np.sqrt(sc); tE2 = fit["tE"] * np.sqrt(sc)
        uu = np.sqrt(fit["u0"] ** 2 + (dt_ / np.where(dt_ < 0, tE1, tE2)) ** 2)
        sh2 = (pspl_A(uu) - 1) / (pspl_A(fit["u0"]) - 1)
        c2s, _, _ = _lin2(y, w, sh2[None, :])
        if c2s[0] < best2: best2 = float(c2s[0]); s_best = sc
    out["dchi2_skew"] = float(c2all[0]) - best2; out["skew_best"] = float(s_best)
    # flare (instant rise + exponential decay) template comparison
    G, Gtab = FB
    lo = max(0, int(fit["i0"] - 4 * hwfit - 3)); hi = min(ne - 1, int(fit["i0"] + 2 * hwfit + 3))
    selg = (Gtab[:, 0] >= lo) & (Gtab[:, 0] <= hi)
    if selg.any():
        c2f, af, bf = _lin2(y, w, G[selg].astype("f8"))
        c2f = np.where(af > 0, c2f, np.inf)
        kf = int(np.nanargmin(c2f)) if np.isfinite(c2f).any() else -1
        out["chi2_flare"] = float(c2f[kf]) if kf >= 0 else np.inf
        out["flare_a"] = float(af[kf]) if kf >= 0 else np.nan          # peak height (sigma units) of the best flare template
        out["flare_i1"] = float(Gtab[selg][kf, 0]) if kf >= 0 else np.nan
        out["flare_tau"] = float(Gtab[selg][kf, 1]) if kf >= 0 else np.nan
    else:
        out["chi2_flare"] = np.inf; out["flare_i1"] = np.nan; out["flare_tau"] = np.nan; out["flare_a"] = np.nan
    out["dchi2_flare_minus_pspl"] = out["chi2_flare"] - fit["chi2"]
    # residual triggers (either sign) after subtracting the PSPL model
    Pr = T @ np.clip(np.where(w > 0, res, 0.0), -6, 6).astype("f4")
    out["S_res_pos"] = float(Pr.max()); out["S_res_neg"] = float(-Pr.min())
    # --- additional diagnostics (not used by the frozen cuts C1-C11; see cuts.json "posthoc")
    # residual structure of either sign at a similar timescale (HWHM within a factor 2)
    sim = (Ttab[:, 0] >= hwfit / 2) & (Ttab[:, 0] <= hwfit * 2)
    if not sim.any():
        sim = Ttab[:, 0] == Ttab[np.argmin(np.abs(Ttab[:, 0] - hwfit)), 0]
    out["S_res_sim"] = float(np.abs(Pr[sim]).max())
    # smooth-polynomial alternatives (Legendre degree 4 and 6 over the whole series)
    xx = 2 * ti / max(ne - 1, 1) - 1; gg = w > 0
    for deg in (4, 6):
        V = np.polynomial.legendre.legvander(xx[gg], deg) / sx[gg, None]
        cc, *_ = np.linalg.lstsq(V, y[gg] / sx[gg], rcond=None)
        out[f"chi2_poly{deg}"] = float(((y[gg] / sx[gg] - V @ cc) ** 2).sum())
    # piecewise-constant per pointing block (216 exposures) alternative
    c2b = 0.0
    for b0 in range(0, ne, 216):
        sl = slice(b0, b0 + 216)
        if w[sl].sum() > 0:
            mb2 = (w[sl] * y[sl]).sum() / w[sl].sum(); c2b += float((w[sl] * (y[sl] - mb2) ** 2).sum())
    out["chi2_block"] = c2b
    # red-noise factor: rms of out-of-event residuals binned to the event HWHM, relative to white noise
    nbw = max(2, int(round(hwfit)))
    bi = (np.arange(ne) // nbw)
    cnt = np.bincount(bi, weights=(base * 1.0)); sm = np.bincount(bi, weights=np.where(base, res, 0.0))
    okb = cnt >= max(2, nbw // 2)
    out["beta_red"] = float(np.sqrt(np.mean((sm[okb] / np.sqrt(cnt[okb])) ** 2))) if okb.sum() >= 4 else np.nan
    if aux is not None:
        # aperture-flux confirmation: amplitude of the same shape in the 0.2" aperture light curve
        sxa = np.ones(len(z)) if s_exp_w is None else np.asarray(s_exp_w[1], "f8")
        za = aux["z_ap"]; va = np.isfinite(za); wa = va / sxa ** 2; ya = np.nan_to_num(za).astype("f8") * sxa
        if va.sum() > 10:
            c2a, aa, ba = _lin2(ya, wa, shape[None, :])
            Sw = wa.sum(); Sg = (wa * shape).sum(); Sgg = (wa * shape * shape).sum()
            ea = np.sqrt(Sw / max(Sw * Sgg - Sg * Sg, 1e-12))
            out["ap_snr"] = float(aa[0] / ea)
            # flux excess in the confirmation flux type relative to the primary one, each divided by its
            # encircled-energy fraction k: expected 1 for a point source centred on the star
            dF_ap = aa[0] * aux["sig_ap"] * aux["med_ap"] / aux.get("k_ap", 1.0); dF_psf = fit["a"] * aux["sig"] * aux["med"] / aux.get("k", 1.0)
            out["ap_ratio"] = float(dF_ap / dF_psf) if dF_psf > 0 else np.nan
        else:
            out["ap_snr"] = np.nan; out["ap_ratio"] = np.nan
        # centroid shift during event (pixels), weighted by model shape
        for nm in ("dx", "dy"):
            d = aux[nm].astype("f8"); g = np.isfinite(d)
            gi = g & (shape >= 0.5); gb = g & (shape < 0.1)
            if gi.sum() >= 2 and gb.sum() >= 10:
                sh = np.median(d[gi]) - np.median(d[gb])
                esh = 1.2533 * 1.4826 * np.median(np.abs(d[gb] - np.median(d[gb]))) * np.sqrt(1.0 / gi.sum() + 1.0 / gb.sum())
                out[f"c{nm}"] = float(sh); out[f"c{nm}_sig"] = float(sh / max(esh, 1e-6))
            else:
                out[f"c{nm}"] = np.nan; out[f"c{nm}_sig"] = np.nan
    return out


# ----------------------------------------------------------------------------- flare trigger
FLARE_TAUS = np.array([1, 2, 3, 5, 8, 12, 20, 32, 50.0])      # decay e-folding times in cadences


def flare_templates(ne):
    """One-sided kernels (instant rise, exponential decay), unit norm, truncated at 6 tau."""
    ks = []
    for tau in FLARE_TAUS:
        L = int(min(ne // 2, np.ceil(6 * tau) + 1))
        k = np.exp(-np.arange(L) / tau); ks.append((k / np.sqrt((k ** 2).sum())).astype("f4"))
    return ks


def flare_trigger(z, block=20000):
    """Matched filter with one-sided exponential kernels.  The local baseline (median of the 40 valid
    points preceding the onset would be ideal; here the global median, z is already median-subtracted)
    is not refitted.  Returns (S+, tau index, onset index) for flares and the same for the time-reversed
    series (control: slow rise, sudden drop).  z is winsorised at [-6, +30] so that a strong, short flare is not clipped away."""
    from scipy.signal import fftconvolve
    n, ne = z.shape
    ks = flare_templates(ne)
    out = []
    for rev in (False, True):
        Sb = np.zeros(n, "f4"); kb = np.zeros(n, "i2"); ib = np.zeros(n, "i4")
        for s0 in range(0, n, block):
            zz = np.clip(np.nan_to_num(z[s0:s0 + block]), -6, 30)
            # a point may not exceed its larger neighbour by more than 3 sigma: single-exposure spikes
            # (cosmic rays, bad PSF fits) cannot trigger; a flare resolved over >= 2 exposures still does
            nb = np.maximum(np.pad(zz, ((0, 0), (1, 0)))[:, :-1], np.pad(zz, ((0, 0), (0, 1)))[:, 1:])
            zz = np.minimum(zz, nb + 3.0)
            if rev: zz = zz[:, ::-1]
            best = np.full(len(zz), -np.inf, "f4"); bk = np.zeros(len(zz), "i2"); bi = np.zeros(len(zz), "i4")
            for j, k in enumerate(ks):
                # correlation: C[i] = sum_m zz[i+m] k[m]
                c = fftconvolve(zz, k[::-1][None, :], mode="full", axes=1)[:, len(k) - 1:len(k) - 1 + ne]
                m = c.max(1); a = c.argmax(1)
                up = m > best
                best[up] = m[up]; bk[up] = j; bi[up] = a[up]
            Sb[s0:s0 + block] = best; kb[s0:s0 + block] = bk; ib[s0:s0 + block] = bi
        out += [Sb, kb, ib]
    return out


# ----------------------------------------------------------------------------- periodogram
def ls_batch(z, t_d, fmin, fmax, oversample=8, block=4000, ntop=3, exclude=None, halfwin=None):
    """Classical (Lomb-Scargle-like) periodogram for many light curves at once.  z: (n, ne) in
    sigma units with NaN at invalid points (treated as zero weight); each series is mean-subtracted.
    Power is normalised so that white noise gives a unit-mean exponential distribution
    (P = (C^2/sum cos^2 + S^2/sum sin^2) / (2 var)).  Returns freqs, and per star the `ntop` highest
    well-separated peaks (frequency, power).  `exclude`: boolean mask over the frequency grid of bins
    never reported.  `halfwin`: half-width (bins) of the exclusion zone around an already chosen peak."""
    n, ne = z.shape
    T = t_d.max() - t_d.min()
    df = 1.0 / (oversample * T)
    f = np.arange(fmin, fmax, df)
    arg = 2 * np.pi * np.outer(t_d - t_d.mean(), f)
    Cm = np.cos(arg).astype("f4"); Sm = np.sin(arg).astype("f4")
    if halfwin is None: halfwin = 2 * oversample
    pf = np.zeros((n, ntop), "f4"); pp = np.zeros((n, ntop), "f4")
    for s0 in range(0, n, block):
        zz = z[s0:s0 + block]
        w = np.isfinite(zz).astype("f4")
        y = np.nan_to_num(zz)
        nv = np.maximum(w.sum(1, keepdims=True), 1)
        y = (y - y.sum(1, keepdims=True) / nv) * w
        var = np.maximum((y * y).sum(1) / nv[:, 0], 1e-12)
        c = y @ Cm; sn = y @ Sm
        cc = w @ (Cm * Cm); ss = w @ (Sm * Sm)
        P = 0.5 * (c * c / np.maximum(cc, 1e-6) + sn * sn / np.maximum(ss, 1e-6)) / var[:, None]
        if exclude is not None: P[:, exclude] = 0
        for k in range(ntop):
            j = P.argmax(1)
            pf[s0:s0 + block, k] = f[j]; pp[s0:s0 + block, k] = P[np.arange(len(j)), j]
            if k < ntop - 1:
                for d in range(-halfwin, halfwin + 1):
                    P[np.arange(len(j)), np.clip(j + d, 0, len(f) - 1)] = 0
    return f, pf, pp


def iso_outlier_frac(z, thr=5.0, nb=3.0):
    """Fraction of valid points that are isolated outliers: |z| > thr while both neighbours have
    |z| < nb.  Smooth events of any strength do not produce them; unstable PSF fits / blends do."""
    a = np.abs(np.nan_to_num(z))
    left = np.pad(a, ((0, 0), (1, 0)))[:, :-1]; right = np.pad(a, ((0, 0), (0, 1)))[:, 1:]
    iso = (a > thr) & (left < nb) & (right < nb)
    return iso.sum(1) / np.maximum(np.isfinite(z).sum(1), 1)


def evaluate_flare(z, ti, FB, i_on, aux=None, win=3, s_exp_w=None):
    """Flare-specific metrics for one light curve (sigma units).  The onset is searched within +-win
    exposures of i_on over all decay times of the flare bank (instant rise, exponential decay)."""
    out = {}
    G, Gtab = FB
    ne = len(ti)
    sx = np.ones(len(z)) if s_exp_w is None else np.asarray(s_exp_w[0], "f8")       # see evaluate_star
    valid = np.isfinite(z).astype("f8")
    w = valid / sx ** 2; y = np.nan_to_num(z).astype("f8") * sx
    sel = np.where((Gtab[:, 0] >= i_on - win) & (Gtab[:, 0] <= i_on + win))[0]
    if not len(sel) or valid.sum() < 20: return dict(fl_ok=False)
    c2, a, b = _lin2(y, w, G[sel].astype("f8"))
    c2 = np.where(a > 0, c2, np.inf)
    if not np.isfinite(c2).any(): return dict(fl_ok=False)
    k = int(np.nanargmin(c2)); i1 = int(Gtab[sel][k, 0]); tau = float(Gtab[sel][k, 1]); g = G[sel][k].astype("f8")
    mean = (w * y).sum() / w.sum(); c2c = float((w * (y - mean) ** 2).sum())
    out.update(fl_ok=True, fl_i1=i1, fl_tau=tau, fl_a=float(a[k]), fl_b=float(b[k]), fl_chi2=float(c2[k]), fl_dchi2=c2c - float(c2[k]))
    d = (y - b[k]) / sx * valid
    hi = min(ne, int(i1 + np.ceil(3 * tau)) + 1)
    out["fl_n3"] = int((d[i1:hi] > 3).sum()); out["fl_n2"] = int((d[i1:hi] > 2).sum()); out["fl_nwin"] = int(valid[i1:hi].sum())
    run = 0; mx = 0
    for j in range(max(0, i1 - 1), min(ne, int(i1 + np.ceil(5 * tau)) + 2)):
        if w[j] > 0 and d[j] > 2: run += 1; mx = max(mx, run)
        elif w[j] > 0: run = 0
    out["fl_run2"] = mx
    # dominated by one point?  refit (shape fixed) without the highest point of the window
    jt = i1 + int(np.argmax(d[i1:hi])) if hi > i1 else i1
    w1 = w.copy(); w1[jt] = 0
    m1 = (w1 * y).sum() / w1.sum(); c21, _, _ = _lin2(y, w1, g[None, :])
    out["fl_dchi2_drop1"] = float((w1 * (y - m1) ** 2).sum() - c21[0])
    # time asymmetry: the same template time-reversed about the peak (slow rise, sudden drop)
    ip = jt; best = np.inf
    for tt in np.unique(Gtab[:, 1]):
        gr = np.where(ti <= ip, np.exp(-(ip - ti) / tt), 0.0)
        c2r, ar, _ = _lin2(y, w, gr[None, :])
        if ar[0] > 0 and c2r[0] < best: best = float(c2r[0])
    out["fl_dchi2_rev_minus_flare"] = best - float(c2[k])
    # baseline before the onset and after the decay
    out["fl_n_before"] = int(valid[:max(0, i1 - 1)].sum()); out["fl_n_after"] = int(valid[min(ne, int(i1 + np.ceil(5 * tau)) + 1):].sum())
    resid = (y - b[k] - a[k] * g) / sx
    basem = (w > 0) & ((ti < i1 - 1) | (ti > i1 + 5 * tau))
    out["fl_mad_out"] = float(1.4826 * np.median(np.abs(resid[basem] - np.median(resid[basem])))) if basem.sum() > 10 else np.nan
    inm = (w > 0) & (ti >= i1) & (ti <= i1 + 3 * tau)
    out["fl_chi2_in_red"] = float((resid[inm] ** 2).mean()) if inm.any() else np.nan
    # other flare-like structure elsewhere in the series (repeating flares / outliers)
    if aux is not None:
        sxa = np.ones(len(z)) if s_exp_w is None else np.asarray(s_exp_w[1], "f8")
        za = aux["z_ap"]; va = np.isfinite(za); wa = va / sxa ** 2; ya = np.nan_to_num(za).astype("f8") * sxa
        if va.sum() > 10:
            c2a, aa, ba = _lin2(ya, wa, g[None, :])
            Sw = wa.sum(); Sg = (wa * g).sum(); Sgg = (wa * g * g).sum()
            ea = np.sqrt(Sw / max(Sw * Sgg - Sg * Sg, 1e-12))
            out["fl_ap_snr"] = float(aa[0] / ea)
            dFa = aa[0] * aux["sig_ap"] * aux["med_ap"] / aux.get("k_ap", 1.0); dFp = a[k] * aux["sig"] * aux["med"] / aux.get("k", 1.0)
            out["fl_ap_ratio"] = float(dFa / dFp) if dFp > 0 else np.nan
        else:
            out["fl_ap_snr"] = np.nan; out["fl_ap_ratio"] = np.nan
        for nm in ("dx", "dy"):
            dd = aux[nm].astype("f8"); gg = np.isfinite(dd)
            gi = gg & (ti >= i1) & (ti <= i1 + max(1.0, 2 * tau)); gb = gg & basem
            if gi.sum() >= 1 and gb.sum() >= 10:
                sh = np.median(dd[gi]) - np.median(dd[gb])
                esh = 1.2533 * 1.4826 * np.median(np.abs(dd[gb] - np.median(dd[gb]))) * np.sqrt(1.0 / gi.sum() + 1.0 / gb.sum())
                out[f"fl_c{nm}"] = float(sh); out[f"fl_c{nm}_sig"] = float(sh / max(esh, 1e-6))
            else:
                out[f"fl_c{nm}"] = np.nan; out[f"fl_c{nm}_sig"] = np.nan
    return out
