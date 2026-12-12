"""Pixel-level tools (copy of code/m13/pixlib.py; cutouts are cached in work/lmcshort/cut) for vetting candidates: cutouts of the calibrated (L2) images for many targets
per exposure with HTTP range requests (each 4 MiB image chunk (about 256 detector rows) is fetched once and
shared by all targets in it; nothing but the small cutouts is kept), aperture photometry and
difference imaging.

Difference images need no interpolation:
  date 1 (staring; pointing jitter 0.02 pix): reference = median of the out-of-event frames;
  date 0 (72-step sub-pixel dither cycle repeated 10 times; per-position repeatability 0.02-0.03 pix):
          reference for a frame = median of the out-of-event frames taken at the SAME dither position.
"""
import os, re, struct, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from common import *
from calcut import _block_header, _read_chunks, _read_block_all, NX, CHUNK
from lcsearch import load_set, star_xy, DITHER_PERIOD
from concurrent.futures import ThreadPoolExecutor

CUTDIR = os.path.join(WORK, "cut")
BADDQ = 1 | (1 << 1) | (1 << 10) | (1 << 30)       # DO_NOT_USE, SATURATED, (bit 10), OTHER_BAD_PIXEL


def fetch_multi(key, xy, half=12, want_dq=True):
    """Cutouts (2*half+1 square) centred on the integer pixels in `xy` (list of (xc, yc)) from one cal file.
    Returns dict(data (n, S, S) float32 DN/s, dq (n, S, S), njy_per_dn, start_time)."""
    head = http_range(key, 0, 120000)
    i = head.find(b"\xd3BLK")
    tail = None
    if i < 0:
        tail = http_range(key, suffix=4096)
        j0 = tail.find(b"#ASDF BLOCK INDEX"); first = int(re.findall(rb"\n- (\d+)", tail[j0:])[0])
        head = http_range(key, 0, first + 3); i = first
    yaml = head[:i].decode("utf8", "replace")
    src = {}
    for m in re.finditer(r"\n  (\w+): !core/ndarray-[\d.]+\s*\n?\s*\{?([^\n]*(?:\n    [^\n]*){0,6})", yaml):
        s = re.search(r"source: (\d+)", m.group(2))
        if s: src[m.group(1)] = int(s.group(1))
    conv = float(re.search(r"conversion_megajanskys: ([-\d.eE+]+)", yaml).group(1))
    parea = float(re.search(r"pixel_area: ([-\d.eE+]+)", yaml).group(1))
    st = re.search(r"start_time: !time/time-[\d.]+ ['\"]?([\dT:.\-]+)", yaml)
    if tail is None: tail = http_range(key, suffix=4096)
    j = tail.find(b"#ASDF BLOCK INDEX")
    offs = [int(v) for v in re.findall(rb"\n- (\d+)", tail[j:])]
    S = 2 * half + 1; n = len(xy)
    data = np.full((n, S, S), np.nan, "f4"); dq = np.zeros((n, S, S), "u4")
    start, comp, used, datasz = _block_header(key, offs[src["data"]])
    RB = NX * 4                                   # bytes per detector row (chunks are NOT row-aligned)
    need = set()
    for xc, yc in xy:
        y0, y1 = max(0, yc - half), min(NX - 1, yc + half)
        for k in range((y0 * RB) // CHUNK, ((y1 + 1) * RB - 1) // CHUNK + 1): need.add(k)
    ks = sorted(need); runs = []
    for k in ks:
        if runs and k == runs[-1][1] + 1: runs[-1][1] = k
        else: runs.append([k, k])
    bufs = []                                     # (first byte, bytes) of each contiguous run of chunks
    for k0, k1 in runs:
        if comp[:3] == b"lz4":
            raw = _read_chunks(key, start, used, datasz, k0, k1)
        else:
            raw = http_range(key, start + k0 * CHUNK, min(start + (k1 + 1) * CHUNK, start + datasz) - 1)
        bufs.append((k0 * CHUNK, raw))
    full_dq = None
    if want_dq:
        full_dq = np.frombuffer(_read_block_all(key, offs[src["dq"]]), "<u4").reshape(NX, NX)
    for t, (xc, yc) in enumerate(xy):
        x0, x1 = max(0, xc - half), min(NX - 1, xc + half)
        for yy in range(max(0, yc - half), min(NX - 1, yc + half) + 1):
            b = yy * RB
            for b0, raw in bufs:
                if b0 <= b and b + RB <= b0 + len(raw):
                    row = np.frombuffer(raw, "<f4", count=NX, offset=b - b0); break
            else:
                raise IOError("row not in fetched chunks")
            data[t, yy - (yc - half), x0 - (xc - half):x1 - (xc - half) + 1] = row[x0:x1 + 1]
            if full_dq is not None:
                dq[t, yy - (yc - half), x0 - (xc - half):x1 - (xc - half) + 1] = full_dq[yy, x0:x1 + 1]
    return dict(data=data, dq=dq, njy_per_dn=conv * parea * 1e15, start_time=st.group(1) if st else None)


def get_cutouts(det, date, sids, half=12, nthreads=6, exp_sel=None, tag=None, want_dq=True):
    """Cutouts of all exposures (or of the exposure indices `exp_sel`; then give a `tag` for the cache name)
    of (det, date) for the reference stars `sids`.  One npz per star in work/m13/cut/ (re-used if present).  Each cutout is centred on the rounded predicted position of the
    star in that exposure (affine alignment of the light-curve builder + the star's median offset).
    Returns {sid: dict(data, dq, x0, y0, px, py, zp, ok)} with px, py the star position inside the cutout."""
    os.makedirs(CUTDIR, exist_ok=True)
    S = load_set(det, date, names=("dx", "dy"))
    ref, inf = S["ref"], S["inf"]; ne = len(inf)
    out = {}; todo = []
    for sid in sids:
        f = os.path.join(CUTDIR, f"cut_{det}_d{date}_{sid}{'_' + tag if tag else ''}.npz")
        if os.path.exists(f):
            out[sid] = dict(np.load(f, allow_pickle=True))
        else:
            todo.append(sid)
    if not todo: return out
    rows = np.array([int(ref[ref.sid == s].index[0]) for s in todo])
    X, Y = star_xy(ref, inf, rows)
    mdx = np.array([np.nanmedian(np.array(S["dx"][r], "f8")) for r in rows]); mdy = np.array([np.nanmedian(np.array(S["dy"][r], "f8")) for r in rows])
    X = X + np.nan_to_num(mdx)[:, None]; Y = Y + np.nan_to_num(mdy)[:, None]
    xc = np.round(X).astype(int); yc = np.round(Y).astype(int)
    Sx = 2 * half + 1
    data = np.full((len(todo), ne, Sx, Sx), np.nan, "f4"); dq = np.zeros((len(todo), ne, Sx, Sx), "u4"); zp = np.full(ne, np.nan); err = [""] * ne
    sel = np.arange(ne) if exp_sel is None else np.asarray(exp_sel)

    def one(i):
        try:
            c = fetch_multi(cal_key(inf.exp.values[i], det), [(int(xc[t, i]), int(yc[t, i])) for t in range(len(todo))], half=half, want_dq=want_dq)
            return i, c, ""
        except Exception as e:      # noqa
            return i, None, repr(e)
    with ThreadPoolExecutor(nthreads) as p:
        for i, c, e in p.map(one, sel):
            if c is not None:
                data[:, i] = c["data"]; dq[:, i] = c["dq"]; zp[i] = c["njy_per_dn"]
            err[i] = e
    for t, sid in enumerate(todo):
        d = dict(data=data[t], dq=dq[t], x0=xc[t] - half, y0=yc[t] - half, px=X[t] - (xc[t] - half), py=Y[t] - (yc[t] - half), zp=zp,
                 err=np.array(err), mjd=inf.mjd_mid.values, half=half)
        np.savez_compressed(os.path.join(CUTDIR, f"cut_{det}_d{date}_{sid}{'_' + tag if tag else ''}.npz"), **d)
        out[sid] = d
    return out


def ap_weights(n, cx, cy, r, sub=5):
    o = (np.arange(sub) + 0.5) / sub - 0.5
    yy, xx = np.mgrid[0:n, 0:n]; w = np.zeros((n, n))
    for dy in o:
        for dx in o:
            w += ((xx + dx - cx) ** 2 + (yy + dy - cy) ** 2) <= r * r
    return w / sub ** 2


def recentre(im, sx, sy, fill=np.nan):
    """Shift an image by integer (sx, sy): out[y, x] = im[y + sy, x + sx]."""
    S = im.shape[0]; out = np.full_like(im, fill)
    ys = slice(max(0, sy), min(S, S + sy)); yd = slice(max(0, -sy), min(S, S - sy))
    xs = slice(max(0, sx), min(S, S + sx)); xd = slice(max(0, -sx), min(S, S - sx))
    out[yd, xd] = im[ys, xs]
    return out


def diff_series(C, date, cm, okexp, ref_mask, r_ap=3.0):
    """Aperture and difference photometry of one star from its cutouts.
    C: cutout dict; cm: per-exposure common-mode factor (1 + cm); okexp: usable exposures; ref_mask: exposures
    allowed as difference-image references (out of event / all).  Every frame is first re-centred (integer shift)
    so that the star sits on the central pixel; the reference for frame i is the median of the reference frames
    with the same dither position (date 0) or of all reference frames (date 1), excluding frame i itself.
    Returns dict(F_ap (nJy), dF (nJy), D (ne, S, S) difference cube in nJy/pix, fx, fy sub-pixel position)."""
    data = C["data"].astype("f8"); ne, S, _ = data.shape; c0 = S // 2
    zp = C["zp"]; px, py = C["px"], C["py"]
    bad = (C["dq"] & BADDQ) != 0
    cen = np.full((ne, S, S), np.nan); cbad = np.ones((ne, S, S), bool)
    fx = px - np.round(px); fy = py - np.round(py)
    yy, xx = np.mgrid[0:S, 0:S]
    F = np.full(ne, np.nan)
    good = okexp & np.isfinite(zp) & np.isfinite(data).reshape(ne, -1).any(1)
    for i in np.where(good)[0]:
        sx = int(np.round(px[i])) - c0; sy = int(np.round(py[i])) - c0
        im = recentre(data[i] * zp[i] / cm[i], sx, sy); cen[i] = im
        cbad[i] = recentre(bad[i].astype("f8"), sx, sy, fill=1.0) > 0
        rr = np.hypot(xx - (c0 + fx[i]), yy - (c0 + fy[i]))
        ann = (rr > 7) & (rr < min(11.0, c0 - 0.5)) & np.isfinite(im)
        if ann.sum() < 20: continue
        bkg = np.median(im[ann])
        w = ap_weights(S, c0 + fx[i], c0 + fy[i], r_ap)
        if np.isfinite(im[w > 0]).all(): F[i] = ((im - bkg) * w).sum()
    D = np.full((ne, S, S), np.nan); dF = np.full(ne, np.nan)
    grp = (np.arange(ne) % DITHER_PERIOD) if date == 0 else np.zeros(ne, int)
    for g in np.unique(grp):
        idx = np.where((grp == g) & good)[0]
        rpool = idx[ref_mask[idx]]
        if len(rpool) < 3: continue
        stack = cen[rpool]
        med_all = np.nanmedian(stack, axis=0)
        for i in idx:
            if date == 0 or not ref_mask[i]:
                refim = np.nanmedian(cen[rpool[rpool != i]], axis=0) if (i in rpool and len(rpool) > 3) else med_all
            else:
                refim = med_all            # date 1: 700 references; leaving frame i in changes the median negligibly
            d = cen[i] - refim
            D[i] = d
            rr = np.hypot(xx - (c0 + fx[i]), yy - (c0 + fy[i]))
            ann = (rr > 6) & (rr < min(11.0, c0 - 0.5)) & np.isfinite(d)
            w = ap_weights(S, c0 + fx[i], c0 + fy[i], r_ap)
            if ann.sum() >= 20 and np.isfinite(d[w > 0]).all(): dF[i] = ((d - np.median(d[ann])) * w).sum()
    return dict(F_ap=F, dF=dF, D=D, cen=cen, fx=fx, fy=fy, good=good, cbad=cbad)


def centroid(im, r=3.5, sign=1.0):
    """Flux-weighted centroid (pixels from the cutout centre) of the positive part of sign*im within radius r,
    and the fraction of that flux in the brightest pixel."""
    S = im.shape[0]; c0 = S // 2
    yy, xx = np.mgrid[0:S, 0:S]
    v = np.where((np.hypot(xx - c0, yy - c0) <= r) & np.isfinite(im), sign * im, 0.0)
    v = np.clip(v, 0, None); s = v.sum()
    if s <= 0: return np.nan, np.nan, np.nan
    return float((v * xx).sum() / s - c0), float((v * yy).sum() / s - c0), float(v.max() / s)
