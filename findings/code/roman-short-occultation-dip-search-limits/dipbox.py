"""Box-dip matched filter and per-candidate metrics (muse_occulters).

Sign convention: mode 'dip' looks for -sum(z); mode 'inv' looks for +sum(z)
(brightenings through identical code). All metrics are stored sign-adjusted:
sz = -z for dips, +z for inverted, so a dip has sz>0, depth_frac>0.
"""
import numpy as np

WS = (1, 2, 3)


def _cumsum0(a):
    return np.concatenate([np.zeros((a.shape[0], 1), a.dtype), np.cumsum(a, axis=1)], axis=1)


def best_box(z, t_h, sign=-1, clip=30.0):
    """z: (n, ne) float with NaN invalid. Returns Sbest, Wbest, startbest.
    Requires all W points valid; for W>1 the box time span must be
    <= (W+1)*3*median_dt (guards against boxes spanning big gaps)."""
    n, ne = z.shape
    valid = np.isfinite(z)
    zc = np.clip(np.nan_to_num(z) * sign, -clip, clip)  # positive = dip-like
    zc[~valid] = 0.0
    cs = _cumsum0(zc)
    cv = _cumsum0(valid.astype("f4"))
    med_dt = np.median(np.diff(t_h)) if ne > 1 else 1.0
    Sbest = np.full(n, -np.inf, "f4"); Wbest = np.zeros(n, "i2"); Ibest = np.full(n, -1, "i4")
    for W in WS:
        if ne < W:
            continue
        ssum = cs[:, W:] - cs[:, :-W]
        nval = cv[:, W:] - cv[:, :-W]
        S = ssum / np.sqrt(float(W))
        S[nval < W] = -np.inf
        if W > 1:
            span = t_h[W - 1:] - t_h[:ne - W + 1]
            bad = span > (W + 1) * 3.0 * med_dt
            if bad.any():
                S[:, bad] = -np.inf
        k = S.argmax(1); v = S[np.arange(n), k]
        upd = v > Sbest
        Sbest[upd] = v[upd]; Wbest[upd] = W; Ibest[upd] = k[upd]
    return Sbest, Wbest, Ibest


def second_box_S(zrow, t_h, sign, i0, W0, excl=6):
    """Best box S on one row excluding starts whose box comes within `excl`
    exposures of the main box [i0, i0+W0)."""
    ne = len(zrow)
    valid = np.isfinite(zrow)
    zc = np.clip(np.nan_to_num(zrow) * sign, -30, 30); zc[~valid] = 0.0
    cs = np.concatenate([[0.0], np.cumsum(zc)])
    cv = np.concatenate([[0.0], np.cumsum(valid.astype("f8"))])
    med_dt = np.median(np.diff(t_h)) if ne > 1 else 1.0
    best = -np.inf
    for W in WS:
        if ne < W:
            continue
        S = (cs[W:] - cs[:-W]) / np.sqrt(float(W))
        nv = cv[W:] - cv[:-W]
        S[nv < W] = -np.inf
        starts = np.arange(len(S))
        near = (starts + W > i0 - excl) & (starts < i0 + W0 + excl)
        S[near] = -np.inf
        if W > 1:
            span = t_h[W - 1:] - t_h[:ne - W + 1]
            S[span > (W + 1) * 3.0 * med_dt] = -np.inf
        if len(S):
            best = max(best, float(S.max()))
    return best


def metrics(zrow, rrow, zaprow, raprow, t_h, i0, W, sign=-1, win=30, dxrow=None, dyrow=None):
    """Detailed metrics for one candidate box. Returns dict (sign-adjusted)."""
    ne = len(zrow)
    sz = (-1.0 if sign < 0 else 1.0) * np.asarray(zrow, "f8")
    r = np.asarray(rrow, "f8")
    lo = max(0, i0 - win); hi = min(ne, i0 + W + win)
    in_idx = np.arange(i0, i0 + W)
    before = np.arange(lo, i0); after = np.arange(i0 + W, hi)
    out_base = np.concatenate([before, after]) if before.size or after.size else np.array([], int)
    def med_of(arr_idx, a):
        v = a[arr_idx]; v = v[np.isfinite(v)]
        return float(np.median(v)) if v.size else np.nan
    def nval(arr_idx, a):
        return int(np.isfinite(a[arr_idx]).sum()) if arr_idx.size else 0
    r_in = r[in_idx]; r_in = r_in[np.isfinite(r_in)]
    med_out = med_of(out_base, r)
    depth = float(-(np.mean(r_in) - med_out)) if r_in.size and np.isfinite(med_out) else np.nan
    # for inverted mode callers pass sign=+1 and want depth>0 for brightening:
    if sign > 0:
        depth = float((np.mean(r_in) - med_out)) if r_in.size and np.isfinite(med_out) else np.nan
    sz_in = sz[in_idx]
    sz_in_v = sz_in[np.isfinite(sz_in)]
    base_z = sz[out_base]; base_z = base_z[np.isfinite(base_z)]
    mad_out = float(1.4826 * np.median(np.abs(base_z - np.median(base_z)))) if base_z.size > 5 else np.nan
    mb = med_of(before, r); ma = med_of(after, r)
    # aperture confirmation on the same box
    sap = np.nan; depth_ap = np.nan
    if zaprow is not None:
        sza = (-1.0 if sign < 0 else 1.0) * np.asarray(zaprow, "f8")[in_idx]
        if np.isfinite(sza).all():
            sap = float(sza.sum() / np.sqrt(float(W)))
        rap_in = np.asarray(raprow, "f8")[in_idx]; rap_in = rap_in[np.isfinite(rap_in)]
        med_out_ap = med_of(out_base, np.asarray(raprow, "f8"))
        if rap_in.size and np.isfinite(med_out_ap):
            depth_ap = float(-(np.mean(rap_in) - med_out_ap)) if sign < 0 else float(np.mean(rap_in) - med_out_ap)
    def cent(a):
        if a is None:
            return np.nan, np.nan
        a = np.asarray(a, "f8")
        inn = a[in_idx]; inn = inn[np.isfinite(inn)]
        bas = a[out_base]; bas = bas[np.isfinite(bas)]
        if inn.size == 0 or bas.size < 10:
            return np.nan, np.nan
        medb = np.median(bas); mad = 1.4826 * np.median(np.abs(bas - medb))
        sh = float(np.median(inn) - medb)
        err = 1.2533 * mad * np.sqrt(1.0 / inn.size + 1.0 / bas.size) if mad > 0 else np.nan
        return sh, float(sh / err) if err and np.isfinite(err) else np.nan
    cdx, cdx_sig = cent(dxrow); cdy, cdy_sig = cent(dyrow)
    return dict(
        cdx=cdx, cdx_sig=cdx_sig, cdy=cdy, cdy_sig=cdy_sig,
        depth_frac=depth, depth_ap_frac=depth_ap,
        ap_ratio=float(depth_ap / depth) if (np.isfinite(depth_ap) and np.isfinite(depth) and depth != 0) else np.nan,
        S_ap=sap,
        n_before=nval(before, r), n_after=nval(after, r),
        base_step_frac=float(abs(ma - mb)) if np.isfinite(ma) and np.isfinite(mb) else np.nan,
        mad_out_z=mad_out,
        sz_in_mean=float(np.mean(sz_in_v)) if sz_in_v.size else np.nan,
        sz_in_min=float(np.min(sz_in_v)) if sz_in_v.size else np.nan,
        sz_in_med=float(np.median(sz_in_v)) if sz_in_v.size else np.nan,
        n_sz_ge3=int((sz_in_v >= 3).sum()),
        z_in_list=";".join(f"{v:.2f}" for v in sz_in_v),
    )


def passes_cuts(m, S, W, min_base):
    """Frozen catalogue cuts (RULES.md). m: metrics dict. Returns (ok, stage) where
    stage names the first failed cut group, for cutflow accounting."""
    met = dict(m)
    # Amendment A1 thresholds (2026-12-12T07:05Z; see RULES.md)
    if W == 1:
        if not (S >= 18 and met["depth_frac"] >= 0.06):
            return False, "trigger_W1"
    elif W == 2:
        if not (S >= 12 and met["depth_frac"] >= 0.05 and met["n_sz_ge3"] >= 2):
            return False, "trigger_W2"
    else:
        if not (S >= 10.5 and met["depth_frac"] >= 0.04 and met["n_sz_ge3"] >= 2 and met["sz_in_med"] >= 3):
            return False, "trigger_W3"
    if met["n_before"] < min_base or met["n_after"] < min_base:
        return False, "baseline_count"
    if not (met["base_step_frac"] <= 0.5 * met["depth_frac"]):
        return False, "baseline_step"
    if not (met["mad_out_z"] <= 1.35):
        return False, "mad_out"
    sap_min = {1: 8.0, 2: 7.0, 3: 6.0}[W]
    if not (np.isfinite(met["S_ap"]) and met["S_ap"] >= sap_min and 0.4 <= met["ap_ratio"] <= 2.5):
        return False, "aperture"
    if not (np.isfinite(met.get("cdx_sig", np.nan)) and abs(met["cdx_sig"]) < 3 and abs(met["cdy_sig"]) < 3
            and abs(met["cdx"]) < 0.25 and abs(met["cdy"]) < 0.25):
        return False, "centroid"
    if not (met["S_second"] < 8):
        return False, "repeating"
    return True, "pass"
