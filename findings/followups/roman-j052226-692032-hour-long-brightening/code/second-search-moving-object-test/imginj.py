#!/usr/bin/env python
"""Image-level injections on a strip of detector rows (see strip.py).  The same file serves program 1018
(code/lmcshort) and program 1055 (code/m13); it takes program, paths and detrending from the `common` and
`lcsearch` modules next to it.

What "image level" means here.  The catalogue pipeline cannot be re-run, so the event is put into the
calibrated pixels and measured with estimators that stand in for the catalogue's:
  * the event flux F_star x (A(t) - 1) x ePSF is placed at the star's mean position in every exposure
    (ePSF: empirical, pixel-integrated, 4x oversampled, built from isolated stars of the same strip and
    normalised so that 0.2 arcsec holds the catalogue's encircled-energy fraction);
  * the 0.2 and 0.4 arcsec aperture sums and a PSF-weighted flux (5x5 pixel box) are taken at the
    catalogue's own per-exposure centroid of the target and of every catalogue star within 1.1 arcsec.
    These estimators are linear in the pixels, so measuring the image with and without the event differs
    exactly by the measurement of the added stamp (the sky annulus median moves by less than 1e-3 of the
    event flux and is ignored);
  * an exposure whose brightest pixel under the star would exceed the saturation ceiling of the strip
    (99.99th percentile of the pixels that carry no saturation flag) is marked invalid;
  * the differences are added to the catalogue light curves of the target (and kept for the neighbours),
    which then go through the unchanged search (03_search.py --injfile);
  * for events that pass the selection, the pixel-level vetting statistics are computed on the strip pixels
    with the event added (mode `vet`).
Not covered: the catalogue's own deblending and source detection (a real event may change how the catalogue
splits a blend).  The `response` mode measures that empirically: amplitude of real periodic variables in the
catalogue fluxes against the amplitude in pixel aperture photometry of the same strip.

  imginj.py psf      --det D --date K [--row0 1900]       ePSF and its checks
  imginj.py prepare  --det D --date K --n 3000            draw events, compute image-level responses -> npz
  imginj.py vet      --det D --date K --evaluated F       pixel vetting of image-level events that passed E
  imginj.py response --det D --date K --list F            real variables: catalogue against pixel amplitude
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_k] = "1"
import sys, json, argparse, warnings
import numpy as np, pandas as pd
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__))
from lcsearch import *
import strip as SP

OS = 4; RPSF = 6.0; NG = int(2 * RPSF * OS) + 1          # ePSF grid: +-6 pixels at 0.25 pixel
PIX = 0.11; R02 = 0.2 / PIX; R04 = 0.4 / PIX
MARGIN = 14                                                # rows kept clear at the strip edges
OUTD = os.path.join(WORK, "imginj")


def in_ram(data, dq):
    """Read the strip into memory in one sequential pass (4 to 5 GB): the event loops read small boxes in every exposure, which
    on a busy shared disk is far slower as scattered reads of the memory-mapped file."""
    # np.array copies; np.ascontiguousarray would hand back the memory map itself (it is already contiguous) and
    # leave every box read as a page fault (corrected 2026-12-12T05:40Z: the first runs were slowed by exactly that)
    return np.array(data), np.array(dq)


def positions(S, rows, use_cat=False):
    """Mean position (affine prediction + median catalogue offset) of reference rows in every exposure;
    with use_cat the catalogue's per-exposure centroid where it exists."""
    ref, inf = S["ref"], S["inf"]
    X, Y = star_xy(ref, inf, rows)
    dx = np.array(S["dx"][np.sort(rows)], "f8")[np.argsort(np.argsort(rows))] if len(rows) else np.zeros((0, len(inf)))
    dy = np.array(S["dy"][np.sort(rows)], "f8")[np.argsort(np.argsort(rows))] if len(rows) else np.zeros((0, len(inf)))
    mdx = np.nan_to_num(np.nanmedian(dx, axis=1)); mdy = np.nan_to_num(np.nanmedian(dy, axis=1))
    Xm = X + mdx[:, None]; Ym = Y + mdy[:, None]
    if not use_cat: return Xm, Ym
    ok = np.isfinite(dx) & np.isfinite(dy) & (np.hypot(dx - mdx[:, None], dy - mdy[:, None]) < 0.5)
    return Xm, Ym, np.where(ok, X + dx, Xm), np.where(ok, Y + dy, Ym)


def strip_rows(S, J, extra=0):
    """Reference rows whose position stays inside the strip (with margin) in every exposure."""
    ref, inf = S["ref"], S["inf"]
    y = ref.y_psf.values; x = ref.x_psf.values
    pad = MARGIN + extra + float(np.ptp(inf.sy.values)) / 2 + 2
    yc = y + float(np.median(inf.sy.values))
    return np.where((yc > J["row0"] + pad) & (yc < J["row0"] + J["nrows"] - pad) & (x > 25) & (x < 4088 - 25))[0]


def stamps(data, row0, xc, yc, i, half):
    """(n, 2h+1, 2h+1) stamps of exposure i centred on integer pixels (xc, yc)."""
    o = np.arange(-half, half + 1)
    yy = (yc[:, None, None] - row0 + o[None, :, None]); xx = xc[:, None, None] + o[None, None, :]
    yy = np.clip(yy, 0, data.shape[1] - 1); xx = np.clip(xx, 0, 4087)
    return np.asarray(data[i])[yy, xx]


def build_epsf(det, date, row0, nstar=400, nexp=48):
    data, dq, J = SP.open_strip(det, date, row0); data, dq = in_ram(data, dq)
    S = load_set(det, date, names=("psf", "dx", "dy", "iflag"))
    ref = S["ref"]; ne = J["n_exp"]
    rows = strip_rows(S, J)
    with np.errstate(all="ignore"):
        mag = ab_mag(np.nanmedian(np.array(S["psf"][np.sort(rows)], "f4"), axis=1))
    rows = np.sort(rows)
    sat = ((np.asarray(S["iflag"][rows]) >> 1) & 1).mean(1)
    # isolation: the widest nearest-neighbour limit (arcsec) that still leaves 60 stars (1.5 in M13; about 1.0 in the LMC)
    for nnmin in (1.5, 1.2, 1.0, 0.8):
        good = (mag > 18.3) & (mag < 20.3) & (ref.nn_distance.values[rows] > nnmin) & (sat == 0)
        if good.sum() >= 60: break
    rows = rows[good][:nstar]
    X, Y = positions(S, rows)
    sel = np.round(np.linspace(0, ne - 1, nexp)).astype(int)
    sel = [i for i in sel if str(i) not in J["failed"]]
    h = int(RPSF) + 2
    yy, xx = np.mgrid[-h:h + 1, -h:h + 1]
    acc = [np.zeros((NG, NG)), np.zeros((NG, NG))]; sums = np.zeros((NG, NG)); sq = np.zeros((NG, NG)); cnt = np.zeros((NG, NG))
    samples = []
    for i in sel:
        xc = np.round(X[:, i]).astype(int); yc = np.round(Y[:, i]).astype(int)
        st = stamps(data, row0, xc, yc, i, h).astype("f8")
        bq = stamps(dq, row0, xc, yc, i, h)
        fx = X[:, i] - xc; fy = Y[:, i] - yc
        for t in range(len(rows)):
            im = st[t]
            if (bq[t] & 3).any() or not np.isfinite(im).all(): continue
            rr = np.hypot(xx - fx[t], yy - fy[t])
            sky = np.median(im[(rr > 6.5) & (rr < 8.2)])
            w = ap_w(xx - fx[t], yy - fy[t], R02)
            f = ((im - sky) * w).sum() / EE["ap02"]
            if not f > 0: continue
            m = rr <= RPSF
            samples.append(np.c_[(xx - fx[t])[m], (yy - fy[t])[m], ((im - sky) / f)[m]])
    sm = np.concatenate(samples)
    gi = np.round((sm[:, 0] + RPSF) * OS).astype(int); gj = np.round((sm[:, 1] + RPSF) * OS).astype(int)
    ok = (gi >= 0) & (gi < NG) & (gj >= 0) & (gj < NG); gi, gj, v = gi[ok], gj[ok], sm[ok, 2]
    P = np.zeros((NG, NG)); keep = np.ones(len(v), bool)
    for it in range(3):                                     # clipped mean per oversampled bin (neighbours are outliers)
        s1 = np.zeros((NG, NG)); s2 = np.zeros((NG, NG)); n = np.zeros((NG, NG))
        np.add.at(s1, (gj[keep], gi[keep]), v[keep]); np.add.at(s2, (gj[keep], gi[keep]), v[keep] ** 2); np.add.at(n, (gj[keep], gi[keep]), 1)
        P = s1 / np.maximum(n, 1); sd = np.sqrt(np.maximum(s2 / np.maximum(n, 1) - P ** 2, 0))
        keep = np.abs(v - P[gj, gi]) <= 2.5 * np.maximum(sd[gj, gi], 1e-5)
    g = (np.arange(NG) / OS - RPSF)
    GX, GY = np.meshgrid(g, g)
    P[np.hypot(GX, GY) > RPSF] = 0.0
    # normalise: the catalogue's encircled energy within 0.2 arcsec (the smaller aperture is the one least affected by
    # neighbours; in the LMC the catalogue's own 0.4 arcsec / PSF flux ratio of isolated stars is 0.89, not 0.83)
    e02 = epsf_ap(P, 0.0, 0.0, 0.0, 0.0, R02)
    P *= EE["ap02"] / e02
    chk = dict(n_stars=int(len(rows)), nn_min_arcsec=float(nnmin), n_exposures=len(sel), n_samples=int(len(v)), ee02_model=float(epsf_ap(P, 0, 0, 0, 0, R02)), ee02_catalogue=EE["ap02"],
               ee04_model=float(epsf_ap(P, 0, 0, 0, 0, R04)), ee04_catalogue_constant=EE["ap04"], peak_pixel_fraction_centred=float(epsf_eval(P, np.zeros(1), np.zeros(1))[0]),
               sum_within_6pix=float(sum(epsf_eval(P, a_.ravel(), b_.ravel()).sum() for a_, b_ in [np.mgrid[-6:7, -6:7]])))
    os.makedirs(OUTD, exist_ok=True)
    np.save(os.path.join(OUTD, f"epsf_{det}_d{date}.npy"), P)
    json.dump(chk, open(os.path.join(OUTD, f"epsf_{det}_d{date}.json"), "w"), indent=1)
    print("ePSF", det, date, chk, flush=True)
    return P


def ap_w(dx, dy, r, sub=5):
    """fraction of each pixel (centres at offsets dx, dy from the aperture centre) inside radius r."""
    o = (np.arange(sub) + 0.5) / sub - 0.5
    w = np.zeros(np.broadcast(dx, dy).shape)
    for a in o:
        for b in o:
            w += ((dx + a) ** 2 + (dy + b) ** 2) <= r * r
    return w / sub ** 2


def epsf_eval(P, dx, dy):
    """ePSF value (fraction of the total flux in a pixel whose centre is at offset dx, dy from the star)."""
    gx = (np.asarray(dx, "f8") + RPSF) * OS; gy = (np.asarray(dy, "f8") + RPSF) * OS
    gx, gy = np.broadcast_arrays(gx, gy)
    out = np.zeros(gx.shape)
    ok = (gx >= 0) & (gx <= NG - 1.001) & (gy >= 0) & (gy <= NG - 1.001)
    x0 = np.floor(gx[ok]).astype(int); y0 = np.floor(gy[ok]).astype(int); fx = gx[ok] - x0; fy = gy[ok] - y0
    out[ok] = (P[y0, x0] * (1 - fx) * (1 - fy) + P[y0, x0 + 1] * fx * (1 - fy) + P[y0 + 1, x0] * (1 - fx) * fy + P[y0 + 1, x0 + 1] * fx * fy)
    return out


def epsf_ap(P, sx, sy, cx, cy, r, half=6):
    """aperture sum (radius r, centre cx, cy) of a unit source at sx, sy, on the pixel grid."""
    yy, xx = np.mgrid[-half:half + 1, -half:half + 1].astype("f8")
    return float((epsf_eval(P, xx - sx, yy - sy) * ap_w(xx - cx, yy - cy, r)).sum())


def response(P, sx, sy, cx, cy, half=7):
    """Response of the three estimators centred at (cx, cy) [arrays over exposures, pixel coordinates relative
    to a common integer origin] to a unit source at (sx, sy): returns r_psf, r_ap02, r_ap04 (arrays).
    PSF-weighted flux: sum(P_c * image) / sum(P_c^2) over a 5x5 pixel box around the estimator centre."""
    ne = len(sx)
    o = np.arange(-half, half + 1, dtype="f8")
    xx = o[None, None, :]; yy = o[None, :, None]
    ix = np.round(cx)[:, None, None]; iy = np.round(cy)[:, None, None]
    px = xx + ix; py = yy + iy                                         # pixel centres
    src = epsf_eval(P, px - sx[:, None, None], py - sy[:, None, None])
    dxc = px - cx[:, None, None]; dyc = py - cy[:, None, None]
    r02 = (src * ap_w(dxc, dyc, R02)).sum((1, 2)); r04 = (src * ap_w(dxc, dyc, R04)).sum((1, 2))
    Pc = epsf_eval(P, dxc, dyc) * ((np.abs(px - ix) <= 2) & (np.abs(py - iy) <= 2))
    rp = (Pc * src).sum((1, 2)) / np.maximum((Pc * Pc).sum((1, 2)), 1e-12)
    return rp, r02, r04, src


def prepare(det, date, row0, n, seed, stars_file):
    """Draw n events on searched stars of the strip and compute their image-level responses."""
    data, dq, J = SP.open_strip(det, date, row0); data, dq = in_ram(data, dq)
    S = load_set(det, date, names=("psf", "dx", "dy", "iflag"))
    ref, inf, t = S["ref"], S["inf"], S["t"]; ne = len(t)
    P = np.load(os.path.join(OUTD, f"epsf_{det}_d{date}.npy"))
    st = pd.read_parquet(stars_file)
    rows_all = strip_rows(S, J)
    q = st.qual.values[rows_all]
    cand = rows_all[q]
    rng = np.random.default_rng(seed)
    ids = np.sort(rng.choice(cand, min(n, len(cand)), replace=False)); n = len(ids)
    tE = 10 ** rng.uniform(np.log10(0.02), np.log10(30.0), n)
    u0 = 10 ** rng.uniform(np.log10(0.01), np.log10(4.0), n)
    t0 = rng.uniform(t.min(), t.max(), n)
    u0e = np.maximum(u0, 1e-3)
    ex = pspl_excess(t[None, :], t0[:, None], tE[:, None], u0e[:, None]).astype("f4")
    fstar = st.fstar.values[ids]
    # saturation ceiling of the strip: 99.99th percentile of pixels without a saturation flag (sampled)
    samp = np.asarray(data[:: max(1, ne // 12)]); sq = np.asarray(dq[:: max(1, ne // 12)])
    ceil = float(np.nanpercentile(samp[(sq & 3) == 0][::7], 99.99))
    Xm, Ym, Xc, Yc = positions(S, ids, use_cat=True)
    resp = {k: np.zeros((n, ne), "f4") for k in ("psf", "ap02", "ap04")}
    satur = np.zeros((n, ne), bool); peakadd = np.zeros((n, ne), "f4")
    # neighbours within 1.1 arcsec (10 pixels): their responses, stored as a ragged list
    xr = ref.x_psf.values; yr = ref.y_psf.values
    nb_rows = []; nb_resp = []
    order = np.argsort(xr); xs = xr[order]
    for j, r in enumerate(ids):
        sx = Xm[j] - np.round(Xm[j, 0]); sy = Ym[j] - np.round(Ym[j, 0])            # coordinates relative to a fixed integer origin
        cx = Xc[j] - np.round(Xm[j, 0]); cy = Yc[j] - np.round(Ym[j, 0])
        act = ex[j] > 1e-4 * max(ex[j].max(), 1e-9)
        if act.any():
            rp, r2, r4, src = response(P, sx[act], sy[act], cx[act], cy[act])
            resp["psf"][j, act] = rp; resp["ap02"][j, act] = r2; resp["ap04"][j, act] = r4
            add = src.max((1, 2)) * ex[j, act] * fstar[j]
            peakadd[j, act] = add
            # brightest real pixel under the star in those exposures
            ii = np.where(act)[0]
            xi = np.round(Xm[j, ii]).astype(int); yi = np.round(Ym[j, ii]).astype(int) - row0
            pk = np.array([np.nanmax(np.asarray(data[i, max(0, y - 1):y + 2, max(0, x - 1):x + 2])) for i, x, y in zip(ii, xi, yi)])
            satur[j, ii] = (pk + add) > ceil
        lo, hi = np.searchsorted(xs, [xr[r] - 10, xr[r] + 10])
        nb = order[lo:hi]; nb = nb[(np.hypot(xr[nb] - xr[r], yr[nb] - yr[r]) < 10) & (nb != r)]
        rr_ = []
        if len(nb) and act.any():
            Xn, Yn, Xnc, Ync = positions(S, nb, use_cat=True)
            for k in range(len(nb)):
                rp, r2, r4, _ = response(P, sx[act], sy[act], Xnc[k, act] - np.round(Xm[j, 0]), Ync[k, act] - np.round(Ym[j, 0]))
                full = np.zeros((3, ne), "f4"); full[0, act] = rp; full[1, act] = r2; full[2, act] = r4
                rr_.append(full)
        nb_rows.append(ref.sid.values[nb] if len(rr_) else np.zeros(0, int)); nb_resp.append(np.array(rr_, "f4") if rr_ else np.zeros((0, 3, ne), "f4"))
        if j % 500 == 0: print("prepare", det, date, j, "of", n, flush=True)
    out = os.path.join(OUTD, f"inj_{det}_d{date}.npz")
    np.savez_compressed(out, sid=ref.sid.values[ids], row=ids, tE_h=tE, u0_inj=u0, t0_h=t0, ex=ex, fstar=fstar, r_psf=resp["psf"], r_ap02=resp["ap02"], r_ap04=resp["ap04"],
                        satur=satur, ceil=ceil, peakadd=peakadd, nb_sid=np.array(nb_rows, dtype=object), nb_resp=np.array(nb_resp, dtype=object), row0=row0)
    act = ex > 1e-4 * np.maximum(ex.max(1, keepdims=True), 1e-9)
    wsum = lambda a: float((a * ex)[act].sum() / ex[act].sum())
    print(f"prepared {n} events on {det} date {date}: flux-weighted mean response psf {wsum(resp['psf']):.4f}, ap02 {wsum(resp['ap02']):.4f} (catalogue EE {EE['ap02']}), "
          f"ap04 {wsum(resp['ap04']):.4f} (catalogue EE {EE['ap04']}); events with a saturated exposure: {int(satur.any(1).sum())}; ceiling {ceil:.0f} nJy/pixel", flush=True)
    return out


# ----------------------------------------------------------------------------- pixel vetting on the strip
def diff_phase_matched(cube, bad, px, py, cm, okexp, refmask, r_ap=3.0, tol=0.15, nref=8):
    """Aperture and difference photometry of one star from a cube (ne, S, S) of cutouts in nJy/pixel whose
    star position inside each cutout is (px, py).  Reference for frame i: median of up to `nref` reference
    frames whose sub-pixel phase agrees within `tol` pixel, shifted by whole pixels (method of the first LMC
    search, code/lmc/07_vet.py).  Returns F_ap, dF (nJy), D (difference cube re-centred on the star), nref."""
    ne, S, _ = cube.shape; c0 = S // 2
    yy, xx = np.mgrid[0:S, 0:S]
    fx = px - np.round(px); fy = py - np.round(py)
    F = np.full(ne, np.nan); dF = np.full(ne, np.nan); D = np.full((ne, S, S), np.nan, "f4"); nr = np.zeros(ne, int)
    okf = okexp & np.isfinite(cube).reshape(ne, -1).all(1)
    for i in np.where(okf)[0]:
        rr = np.hypot(xx - px[i], yy - py[i])
        w = ap_w(xx - px[i], yy - py[i], r_ap)
        if bad[i][w > 0].any(): continue
        F[i] = ((cube[i] / cm[i] - np.median(cube[i][(rr > 7) & (rr < 11.5)]) / cm[i]) * w).sum()
    pool = np.where(refmask & np.isfinite(F))[0]

    def shift(im, sx, sy):
        out = np.full((S, S), np.nan, "f4")
        ys = slice(max(0, sy), min(S, S + sy)); yd = slice(max(0, -sy), min(S, S - sy))
        xs = slice(max(0, sx), min(S, S + sx)); xd = slice(max(0, -sx), min(S, S - sx))
        out[yd, xd] = im[ys, xs]
        return out
    for i in np.where(np.isfinite(F))[0]:
        dd = np.hypot(((fx[pool] - fx[i] + 0.5) % 1) - 0.5, ((fy[pool] - fy[i] + 0.5) % 1) - 0.5)
        m = (dd < tol) & (pool != i)
        cand = pool[m][np.argsort(dd[m])][:nref]
        if len(cand) < 3: continue
        refim = np.nanmedian(np.array([shift(cube[j] / cm[j], int(np.round(px[j] - px[i])), int(np.round(py[j] - py[i]))) for j in cand]), axis=0)
        d = shift(cube[i] / cm[i] - refim, int(np.round(px[i])) - c0, int(np.round(py[i])) - c0)
        D[i] = d; nr[i] = len(cand)
        rr = np.hypot(xx - c0, yy - c0)
        w = ap_w(xx - (c0 + fx[i]), yy - (c0 + fy[i]), r_ap)
        v = (d - np.nanmedian(d[(rr > 6) & (rr < 11)])) * w
        if np.isfinite(v[w > 0]).all(): dF[i] = v.sum()
    return dict(F_ap=F, dF=dF, D=D, nref=nr, fx=fx, fy=fy)


def centroid(im, r=3.5, sign=1.0):
    S = im.shape[0]; c0 = S // 2
    yy, xx = np.mgrid[0:S, 0:S]
    v = np.where((np.hypot(xx - c0, yy - c0) <= r) & np.isfinite(im), sign * im, 0.0)
    v = np.clip(v, 0, None); s = v.sum()
    if s <= 0: return np.nan, np.nan, np.nan
    return float((v * xx).sum() / s - c0), float((v * yy).sum() / s - c0), float(v.max() / s)


def shape_fit(y, shape, good):
    g = good & np.isfinite(y)
    if g.sum() < 10: return np.nan, np.nan, np.nan
    A = np.c_[np.ones(g.sum()), shape[g]]
    c, *_ = np.linalg.lstsq(A, y[g], rcond=None)
    res = y[g] - A @ c
    s = 1.4826 * np.median(np.abs(res - np.median(res)))
    cov = np.linalg.inv(A.T @ A) * s * s
    return float(c[1]), float(np.sqrt(cov[1, 1])), float(c[0])


def pixel_stats(cube, bad, px, py, cm, okexp, shape, a_cat, sign=1, k_ap=0.80, origin=None):
    """The pixel-level vetting statistics shared by real survivors and injected events:
    V4 (difference flux of the event shape: S/N >= 5 and 0.5 <= pixel / catalogue <= 2) and
    V4b (stacked in-event difference image centred within 0.5 pixel of the star, not single-pixel) and, when
    the detector coordinates of the cutout origins are given, V7 (fixed-detector-pixel test: the in-event
    difference images stacked in DETECTOR coordinates; a defect stays on one detector pixel while the star
    moves over it: fail if the brightest pixel holds more than 60 percent of that stack and more than 1.5 times
    the fraction it holds in the star-centred stack)."""
    inev = shape >= 0.5; base = shape < 0.1
    P = diff_phase_matched(cube, bad, px, py, cm, okexp, base)
    gd = np.isfinite(P["dF"]); gp = np.isfinite(P["F_ap"])
    a_p, e_p, b_p = shape_fit(sign * P["F_ap"], shape, gp)
    a_d, e_d, _ = shape_fit(sign * P["dF"], shape, gd)
    out = dict(dF_pixap_nJy=a_p / k_ap, e_dF_pixap=e_p / k_ap, pixap_base_nJy=b_p / k_ap, dF_diff_nJy=a_d / k_ap, e_dF_diff=e_d / k_ap,
               n_diff_in_event=int((gd & inev).sum()), n_diff=int(gd.sum()))
    out["V4_pixel_confirms"] = bool(np.isfinite(a_d) and e_d > 0 and a_d / e_d >= 5 and a_cat and np.isfinite(a_cat) and 0.5 <= (a_d / k_ap) / a_cat <= 2.0)
    win = gd & inev
    S = cube.shape[1]
    wts = np.where(win, shape, 0.0)
    Din = np.nansum(P["D"] * wts[:, None, None], axis=0) / max(wts.sum(), 1e-9) if win.any() else np.full((S, S), np.nan)
    gb = gp & base
    direct = None
    if gb.any():
        c0 = S // 2; st = []
        for i in np.where(gb)[0][:: max(1, gb.sum() // 40)]:
            sx = int(np.round(px[i])) - c0; sy = int(np.round(py[i])) - c0
            im = np.full((S, S), np.nan, "f4")
            ys = slice(max(0, sy), min(S, S + sy)); yd = slice(max(0, -sy), min(S, S - sy)); xs = slice(max(0, sx), min(S, S + sx)); xd = slice(max(0, -sx), min(S, S - sx))
            im[yd, xd] = cube[i][ys, xs]; st.append(im)
        direct = np.nanmedian(np.array(st), axis=0)
    cx_, cy_, pk = centroid(Din, sign=sign)
    sxc, syc, spk = centroid(direct - np.nanmedian(direct)) if direct is not None else (np.nan, np.nan, np.nan)
    out.update(diff_cx=cx_, diff_cy=cy_, diff_peakfrac=pk, star_cx=sxc, star_cy=syc, star_peakfrac=spk,
               diff_offset_pix=float(np.hypot(cx_ - sxc, cy_ - syc)) if np.isfinite(cx_) and np.isfinite(sxc) else np.nan)
    out["V4b_on_star"] = bool(np.isfinite(out["diff_offset_pix"]) and out["diff_offset_pix"] < 0.5 and pk < max(0.6, 1.5 * spk))
    if origin is not None:
        x0, y0 = origin; c0 = S // 2
        ds = np.zeros((S + 24, S + 24)); dw = np.zeros_like(ds)
        mx = int(np.nanmedian(x0)); my = int(np.nanmedian(y0))
        for i in np.where(win)[0]:
            ox = int(np.round(px[i])) - c0 + int(x0[i]) - mx; oy = int(np.round(py[i])) - c0 + int(y0[i]) - my
            if abs(ox) > 12 or abs(oy) > 12: continue
            ds[12 + oy:12 + oy + S, 12 + ox:12 + ox + S] += np.nan_to_num(P["D"][i]) * shape[i]; dw[12 + oy:12 + oy + S, 12 + ox:12 + ox + S] += np.isfinite(P["D"][i]) * shape[i]
        yy_, xx_ = np.mgrid[0:S + 24, 0:S + 24]
        with np.errstate(all="ignore"):
            dimg = np.where((dw > 0) & (np.hypot(xx_ - 12 - c0, yy_ - 12 - c0) <= 9), ds / dw, 0.0) * sign
        posd = np.clip(dimg, 0, None)
        out["detframe_peakfrac"] = float(posd.max() / posd.sum()) if posd.sum() > 0 else np.nan
        out["star_motion_in_event_pix"] = float(np.hypot(np.ptp((x0 + px)[inev]), np.ptp((y0 + py)[inev]))) if inev.any() else np.nan
        out["V7_not_fixed_pixel"] = bool(not (out["detframe_peakfrac"] > 0.6 and out["detframe_peakfrac"] > 1.5 * pk))
    return out, P, Din, direct


def mover_stats(D, shape, gd, ic, hw, a_d, Din, sign=1):
    """The moving-object statistics of 07_vet.py (V6), copied line for line so that they can be run on injected
    events, which do not move: (a) drift of the per-exposure difference-image centroid across the event and the
    shift between the mean difference images of the first and second half of the in-event exposures, with its
    percentile among 200 random splits of the same exposures; (b) shift-and-stack along straight tracks through
    the star.  D: difference images (ne, S, S); gd: usable exposures; ic, hw: centre and half-width (exposures)."""
    ne = len(shape); ti = np.arange(ne, dtype="f8"); out = {}
    inev = shape >= 0.5; base = shape < 0.1
    win = gd & inev; wout = gd & base
    Sx = D.shape[1]; c0 = Sx // 2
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
        h = len(idx) // 2
        c1 = centroid(np.nanmean(D[idx[:h]], axis=0), sign=sign); c2 = centroid(np.nanmean(D[idx[h:]], axis=0), sign=sign)
        out["half_shift_pix"] = float(np.hypot(c2[0] - c1[0], c2[1] - c1[1]))
        out["half1_cx"], out["half1_cy"], out["half2_cx"], out["half2_cy"] = float(c1[0]), float(c1[1]), float(c2[0]), float(c2[1])
        rng = np.random.default_rng(4242); nul = []
        for _ in range(200):
            pp = rng.permutation(idx)
            q1 = centroid(np.nanmean(D[pp[:h]], axis=0), sign=sign); q2 = centroid(np.nanmean(D[pp[h:]], axis=0), sign=sign); nul.append(np.hypot(q2[0] - q1[0], q2[1] - q1[1]))
        nul = np.array(nul); nul = nul[np.isfinite(nul)]
        if len(nul) > 20: out["half_shift_percentile"] = float(100 * np.mean(nul < out["half_shift_pix"])); out["half_shift_null_median_pix"] = float(np.median(nul))
    span = int(max(12, 6 * hw)); lo = max(0, int(ic) - span); hi = min(ne - 1, int(ic) + span)
    fr = [i for i in range(lo, hi + 1) if gd[i]]
    best = (0.0, 0.0, 0.0, 0)
    if sign > 0 and len(fr) >= 6 and np.isfinite(a_d):
        yy, xx = np.mgrid[0:Sx, 0:Sx]
        vmax = min(2.0, (c0 - 3.5) / max(span, 1) * 2)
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
        pkflux = float(np.nansum(np.where(apn, Din, 0.0)))
        out["mover_flux_ratio"] = float(best[4] / pkflux) if len(best) > 4 and pkflux > 0 else np.nan
        out["V6_stack_part_ok"] = bool(not (best[0] >= 6 and out["mover_flux_ratio"] >= 0.3))
        out["V6_half_shift_part_ok"] = bool(out.get("half_shift_percentile", 0) <= 97.5)
        out["V6_not_mover"] = bool(out["V6_stack_part_ok"] and out["V6_half_shift_part_ok"])
    else:
        out["V6_not_mover"] = None
    return out


def strip_cube(data, dq, row0, X, Y, half=12):
    """cutouts (ne, S, S) of one star from the strip, with its position inside each cutout."""
    ne = data.shape[0]; S_ = 2 * half + 1
    xc = np.round(X).astype(int); yc = np.round(Y).astype(int)
    cube = np.full((ne, S_, S_), np.nan, "f4"); bad = np.ones((ne, S_, S_), bool)
    for i in range(ne):
        y0 = yc[i] - half - row0; x0 = xc[i] - half
        if y0 < 0 or y0 + S_ > data.shape[1] or x0 < 0 or x0 + S_ > 4088: continue
        cube[i] = data[i, y0:y0 + S_, x0:x0 + S_]; bad[i] = (dq[i, y0:y0 + S_, x0:x0 + S_] & 3) != 0
    return cube, bad, X - (xc - half), Y - (yc - half), (xc - half, yc - half)


def vet(det, date, row0, evaluated, search_dir, nmax, seed=5):
    """Pixel vetting of image-level injected events that passed selection E (file `evaluated`: parquet written by
    03_search.py --injfile with columns kind == 'img', pass_E, sid, and the fit i0, tE, u0, a ...)."""
    data, dq, J = SP.open_strip(det, date, row0); data, dq = in_ram(data, dq)
    S = load_set(det, date, names=("psf", "ap02", "ap04", "dx", "dy", "iflag", "pflag"))
    ref, inf, t = S["ref"], S["inf"], S["t"]; ne = len(t); ti = np.arange(ne, dtype="f8")
    P = np.load(os.path.join(OUTD, f"epsf_{det}_d{date}.npy"))
    Z = np.load(os.path.join(OUTD, f"inj_{det}_d{date}.npz"), allow_pickle=True)
    ep = pd.read_csv(os.path.join(search_dir, f"{det}_d{date}_epochs.csv")); okexp = ~ep.bad.values
    st = pd.read_parquet(os.path.join(search_dir, f"{det}_d{date}_stars.parquet"))
    ev = pd.read_parquet(evaluated)
    ev = ev[ev.pass_E].reset_index(drop=True)
    if len(ev) > nmax: ev = ev.sample(nmax, random_state=seed).reset_index(drop=True)
    pos = pd.Series(np.arange(len(ref)), index=ref.sid.values)
    rows = []
    for e in ev.itertuples():
        j = int(e.inj_index); r = int(Z["row"][j]); me = st.iloc[r]
        nm = FLUXES[int(me.pri)]; cm = 1 + ep[f"cm_{nm}"].values; cm_psf = 1 + ep["cm_psf"].values
        shape = pspl_excess(ti, e.i0, e.tE, e.u0) / (pspl_A(e.u0) - 1)
        inev = shape >= 0.5; base = shape < 0.1
        Xm, Ym = positions(S, np.array([r]))
        cube, bad, px, py, org = strip_cube(data, dq, row0, Xm[0], Ym[0])
        # add the event to the pixels
        S_ = cube.shape[1]; yy, xx = np.mgrid[0:S_, 0:S_].astype("f8")
        dfl = Z["ex"][j].astype("f8") * float(Z["fstar"][j])
        for i in np.where(dfl > 0)[0]:
            cube[i] += (dfl[i] * epsf_eval(P, xx - px[i], yy - py[i])).astype("f4")
        # catalogue amplitude of the image-level light curve in the primary flux type
        Fc = np.array(S[nm][r], "f8") + Z["r_" + nm][j] * dfl
        g = np.isfinite(Fc) & okexp & ~Z["satur"][j]
        a_cat, e_cat, _ = shape_fit(Fc / cm, shape, g); a_cat /= EE[nm]
        # as for real survivors (07_vet.py): on date B only the exposures within max(110, 8 half-widths) of the peak are used
        hw_ = float(getattr(e, "hwhm", np.nan)); hw_ = hw_ if np.isfinite(hw_) else float(inev.sum()) / 2
        W_ = int(max(110, 8 * hw_)); lo_, hi_ = max(0, int(e.i0) - W_), min(ne, int(e.i0) + W_ + 1)
        if date == 1 and (hi_ - lo_) < 0.8 * ne and os.path.basename(os.path.dirname(os.path.abspath(__file__))) == "lmcshort":
            cube[:lo_] = np.nan; cube[hi_:] = np.nan
        o, PD, Din, direct = pixel_stats(cube, bad, px, py, cm, okexp & ~Z["satur"][j], shape, a_cat, origin=org)
        # the moving-object statistics of V6 on an event that does not move (added 2026-12-12T05:10Z)
        try:
            o.update(mover_stats(PD["D"].astype("f8"), shape, np.isfinite(PD["dF"]) & okexp & ~Z["satur"][j], float(e.i0), hw_, o["dF_diff_nJy"] * 0.80, Din))
        except Exception as ex_:      # noqa
            o["mover_error"] = repr(ex_)[:100]
        # V2 neighbours within 3 arcsec: catalogue PSF flux of each neighbour plus its image-level response
        d = np.hypot(ref.x_psf.values - ref.x_psf.values[r], ref.y_psf.values - ref.y_psf.values[r])
        nb = np.where((d < 3.0 / PIX) & (d > 0))[0]
        nbs = dict(zip([int(s) for s in Z["nb_sid"][j]], range(len(Z["nb_sid"][j]))))
        worst = 0.0; fail = False; rmax = 0.0
        for k in nb:
            Fj = np.array(S["psf"][k], "f8")
            kk = nbs.get(int(ref.sid.values[k]))
            if kk is not None:
                Fj = Fj + Z["nb_resp"][j][kk][0] * dfl; rmax = max(rmax, float(np.nanmax(Z["nb_resp"][j][kk][0])))
            gj = np.isfinite(Fj) & okexp
            aj, eaj, _ = shape_fit(Fj / cm_psf, shape, gj)
            if np.isfinite(aj) and eaj > 0:
                if abs(aj / eaj) > abs(worst): worst = aj / eaj
                if abs(aj / eaj) >= 5 and abs(aj) >= 0.3 * abs(a_cat): fail = True
        o.update(inj_index=j, sid=int(Z["sid"][j]), mag=float(me.mag), nn=float(me.nn), tE_h=float(Z["tE_h"][j]), u0_inj=float(Z["u0_inj"][j]), dF_cat_nJy=a_cat,
                 dF_true_nJy=float(Z["fstar"][j]) * float(pspl_A(max(Z["u0_inj"][j], 1e-3)) - 1), n_neighbours_3as=int(len(nb)), nb_max_snr=float(worst), nb_max_response=rmax,
                 V2_neighbours_ok=not fail)
        rows.append(o)
        if len(rows) % 25 == 0: print("vet", det, date, len(rows), "of", len(ev), flush=True)
    V = pd.DataFrame(rows)
    V.to_csv(os.path.join(OUTD, f"vet_img_{det}_d{date}.csv"), index=False)
    if len(V):
        print(f"{det} date {date}: {len(V)} image-level events that pass E: pixel-confirmed (V4) {V.V4_pixel_confirms.mean():.3f}, on star (V4b) {V.V4b_on_star.mean():.3f}, "
              f"neighbours ok (V2) {V.V2_neighbours_ok.mean():.3f}, not a fixed pixel (V7) {V.V7_not_fixed_pixel.mean():.3f}, "
              f"all four {(V.V4_pixel_confirms & V.V4b_on_star & V.V2_neighbours_ok & V.V7_not_fixed_pixel).mean():.3f}", flush=True)
        if "V6_not_mover" in V and V.V6_not_mover.notna().any():
            v6 = V[V.V6_not_mover.notna()]
            print(f"{det} date {date}: moving-object test V6 on {len(v6)} injected events, which do not move: pass {v6.V6_not_mover.astype(bool).mean():.3f} "
                  f"(shift-and-stack part {v6.V6_stack_part_ok.astype(bool).mean():.3f}, half-shift part {v6.V6_half_shift_part_ok.astype(bool).mean():.3f})", flush=True)
    return V


def var_response(det, date, row0, listfile, search_dir):
    """Real periodic variables inside the strip: amplitude at the known period in the three catalogue flux types
    and in pixel aperture photometry (r = 3 pixels) of the strip.  listfile: CSV with ra, dec, period_h (or
    period_min / freq_cpd)."""
    data, dq, J = SP.open_strip(det, date, row0); data, dq = in_ram(data, dq)
    S = load_set(det, date, names=("psf", "ap02", "ap04", "dx", "dy", "iflag", "pflag"))
    ref, inf, t = S["ref"], S["inf"], S["t"]; ne = len(t)
    ep = pd.read_csv(os.path.join(search_dir, f"{det}_d{date}_epochs.csv")); okexp = ~ep.bad.values
    L = pd.read_csv(listfile)
    if "period_h" not in L:
        L["period_h"] = L["period_min"] / 60.0 if "period_min" in L else 24.0 / L["freq_cpd"]
    rows_in = strip_rows(S, J)
    cd = np.cos(np.radians(ref.dec.values[rows_in].mean()))
    out = []
    for v in L.itertuples():
        d = np.hypot((ref.ra.values[rows_in] - v.ra) * cd, ref.dec.values[rows_in] - v.dec) * 3600
        if not len(d) or d.min() > 0.15: continue
        r = int(rows_in[np.argmin(d)])
        w_ = 2 * np.pi * t / v.period_h
        B = np.c_[np.ones(ne), np.sin(w_), np.cos(w_), np.sin(2 * w_), np.cos(2 * w_)]
        def amp(y, g):
            g = g & np.isfinite(y)
            if g.sum() < 0.5 * ne: return np.nan, np.nan
            c, *_ = np.linalg.lstsq(B[g], y[g], rcond=None); res = y[g] - B[g] @ c
            m = B @ c
            return float(m.max() - m.min()), float(1.4826 * np.median(np.abs(res - np.median(res))))
        o = dict(ra=v.ra, dec=v.dec, period_h=v.period_h, sid=int(ref.sid.values[r]), nn=float(ref.nn_distance.values[r]))
        for nm in FLUXES:
            F = np.array(S[nm][r], "f8") / (1 + ep[f"cm_{nm}"].values)
            g = okexp & ((np.asarray(S["iflag"][r]) & 1) == 0)
            if nm == "psf": g &= (np.asarray(S["pflag"][r]) & BAD_PFLAG) == 0
            a_, s_ = amp(F, g); o[f"amp_{nm}_nJy"] = a_ / EE[nm]; o[f"rms_{nm}_nJy"] = s_ / EE[nm]; o[f"med_{nm}_nJy"] = float(np.nanmedian(F)) / EE[nm]
        Xm, Ym = positions(S, np.array([r]))
        cube, bad, px, py, _ = strip_cube(data, dq, row0, Xm[0], Ym[0])
        S_ = cube.shape[1]; yy, xx = np.mgrid[0:S_, 0:S_]
        Fp = np.full(ne, np.nan)
        for i in np.where(okexp)[0]:
            if not np.isfinite(cube[i]).all(): continue
            rr = np.hypot(xx - px[i], yy - py[i]); w = ap_w(xx - px[i], yy - py[i], 3.0)
            if bad[i][w > 0].any(): continue
            Fp[i] = ((cube[i] - np.median(cube[i][(rr > 7) & (rr < 11.5)])) * w).sum() / (1 + ep["cm_ap04"].values[i])
        a_, s_ = amp(Fp, okexp); o["amp_pix_nJy"] = a_ / 0.80; o["rms_pix_nJy"] = s_ / 0.80; o["med_pix_nJy"] = float(np.nanmedian(Fp)) / 0.80
        out.append(o)
    R = pd.DataFrame(out)
    R.to_csv(os.path.join(OUTD, f"var_response_{det}_d{date}.csv"), index=False)
    print(f"{det} date {date}: {len(R)} listed variables inside the strip", flush=True)
    return R


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode"); ap.add_argument("--det", required=True); ap.add_argument("--date", type=int, required=True)
    ap.add_argument("--row0", type=int, default=1900); ap.add_argument("--n", type=int, default=3000); ap.add_argument("--seed", type=int, default=31)
    ap.add_argument("--search", default=os.path.join(WORK, "search")); ap.add_argument("--evaluated", default=""); ap.add_argument("--list", default="")
    ap.add_argument("--nmax", type=int, default=400)
    a = ap.parse_args()
    os.makedirs(OUTD, exist_ok=True)
    if a.mode == "psf": build_epsf(a.det, a.date, a.row0)
    elif a.mode == "prepare": prepare(a.det, a.date, a.row0, a.n, a.seed + 100 * a.date + int(a.det[3:]), os.path.join(a.search, f"{a.det}_d{a.date}_stars.parquet"))
    elif a.mode == "vet": vet(a.det, a.date, a.row0, a.evaluated, a.search, a.nmax)
    elif a.mode == "response": var_response(a.det, a.date, a.row0, a.list, a.search)
