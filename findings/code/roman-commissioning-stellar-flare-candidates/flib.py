"""Flare-search library for the Roman commissioning time series (rules: work/flare/RULES_2026-12-12.md).

Light-curve matrices and the detrending chain are those of the earlier searches (code/exoplanet/tlib.py is
imported read-only).  Conventions: z = detrended fractional residual / per-star robust scatter; the search time
coordinate is the exposure index; a "mode" is real, inv (-z), rev (time-reversed), invrev, or scr (exposure
order permuted, one permutation per set).
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, json, warnings
import numpy as np
warnings.simplefilter("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
WORK = os.path.join(ROOT, "work", "flare")
# Version switches (environment).  Defaults = the pipeline as frozen in amendment 3/4 ("v1").
#   FLARE_FITSEED=1 : amendment 6, the fit is also seeded at the brightest point of the window (see RULES)
#   FLARE_TAG=v2    : outputs go to work/flare/search_v2 and results_v2
FITSEED = os.environ.get("FLARE_FITSEED", "0") == "1"
TAG = os.environ.get("FLARE_TAG", "")
SEARCH_DIR = os.path.join(WORK, "search" + ("_" + TAG if TAG else ""))
RES_DIR = os.path.join(WORK, "results" + ("_" + TAG if TAG else ""))
sys.path.insert(0, os.path.join(ROOT, "code", "exoplanet"))
import tlib as T                                   # noqa: E402  (earlier agent's library, read-only)

DETS = T.DETS
DATASETS = T.DATASETS
DECOR = {"lmc": {0: "fourier", 1: "fourier"}, "m13": {0: "dmed", 1: None}, "s1092": {0: None}}
MODES = ("real", "inv", "rev", "invrev", "scr")
MODE_SIGN = {"real": 1, "inv": -1, "rev": 1, "invrev": -1, "scr": 1}
MODE_REV = {"real": False, "inv": False, "rev": True, "invrev": True, "scr": False}

# ---- rule constants (RULES_2026-12-12.md)
TH_BANK = np.array([0.5, 1, 2, 4, 8, 16, 32, 64.0])           # trigger t_half, cadences
TH_GRID = np.geomspace(0.25, 96.0, 24)                        # fit grid, cadences
S_PRE = 6.5
ZCLIP = 10.0
SPIKE = 3.0
MAG_MIN = 16.0
EDGE = 20
QUAL_FRAC = 0.9
SAT_MAX = 0.1
TMPL_INT = 1.827                                              # integral of the unit template in t_half units

# Davenport et al. (2014) template coefficients (checked against the public AltaiPony source, aflare)
_FR = (1.00000, 1.94053, -0.175084, -2.24588, -1.12498)
_FD = (0.689008, -1.60053, 0.302963, -0.278318)


def dav(tau):
    """Unit-peak flare template; tau = (t - t_peak) / t_half."""
    tau = np.asarray(tau, "f8")
    rise = _FR[0] + tau * (_FR[1] + tau * (_FR[2] + tau * (_FR[3] + tau * _FR[4])))
    tp = np.clip(tau, 0, 700.0)
    dec = _FD[0] * np.exp(_FD[1] * tp) + _FD[2] * np.exp(_FD[3] * tp)
    return np.where(tau < -1, 0.0, np.where(tau <= 0, rise, dec))


def tmpl(dt, th, half_exp, shape="flare", nsub=5):
    """Exposure-averaged template at offsets dt (same unit as th) from the peak; half_exp = half the exposure
    length in that unit.  shape: flare, rev (time-reversed), gauss (FWHM = th)."""
    dt = np.asarray(dt, "f8"); th = np.asarray(th, "f8")
    if nsub > 1 and half_exp > 0:
        o = (np.arange(nsub) + 0.5) / nsub * 2 - 1
        acc = 0.0
        for oo in o:
            acc = acc + _shape((dt + oo * half_exp) / th, shape)
        return acc / nsub
    return _shape(dt / th, shape)


def _shape(tau, shape):
    if shape == "flare": return dav(tau)
    if shape == "rev": return dav(-tau)
    return np.exp(-0.5 * (tau * 2.3548) ** 2)


# ----------------------------------------------------------------------------- trigger bank
def kernel_bank(ne, duty):
    """Template matrix TM (ntemp, ne) (unit norm, zero mean over each kernel support) and table (th, phase, ip)."""
    rows, tab = [], []
    i = np.arange(ne, dtype="f8")
    for th in TH_BANK:
        nb = 12 if th <= 8 else 30
        L = int(min(np.ceil(8 * th), ne // 2))
        pre = nb + int(np.ceil(th))
        for ph in ((0.0, 0.5) if th <= 2 else (0.0,)):
            off = np.arange(-pre, L + 1, dtype="f8")
            k = tmpl(off - ph, th, 0.5 * duty)
            for ip in range(ne):
                lo = ip - pre; hi = ip + L + 1
                a = max(lo, 0); b = min(hi, ne)
                kk = k[a - lo:b - lo]
                if len(kk) < 6 or kk.max() <= 0: continue
                kk = kk - kk.mean()
                nrm = np.sqrt((kk ** 2).sum())
                if nrm <= 0: continue
                r = np.zeros(ne, "f4"); r[a:b] = kk / nrm
                rows.append(r); tab.append((th, ph, ip))
    return np.array(rows, "f4"), np.array(tab, "f8")


def prefilter(z):
    """NaN -> 0, clip at +-ZCLIP, and a point may exceed its larger neighbour by at most SPIKE."""
    zz = np.clip(np.nan_to_num(np.asarray(z, "f4")), -ZCLIP, ZCLIP)
    left = np.zeros_like(zz); left[..., 1:] = zz[..., :-1]
    right = np.zeros_like(zz); right[..., :-1] = zz[..., 1:]
    return np.minimum(zz, np.maximum(left, right) + SPIKE)


def to_mode(z, mode, perm=None):
    y = z * MODE_SIGN[mode]
    if MODE_REV[mode]: y = y[..., ::-1]
    if mode == "scr": y = y[..., perm]
    return y


def trigger(y, TM, block=4000):
    """Max over the bank of prefilter(y) . template.  Returns S, k (template index)."""
    n = y.shape[0]
    S = np.zeros(n, "f4"); K = np.zeros(n, "i4")
    TMt = np.ascontiguousarray(TM.T)
    for s in range(0, n, block):
        P = prefilter(y[s:s + block]) @ TMt
        K[s:s + block] = P.argmax(1); S[s:s + block] = P.max(1)
    return S, K


def iso_frac(z, thr=5.0, nb=3.0):
    a = np.abs(np.nan_to_num(z))
    left = np.zeros_like(a); left[:, 1:] = a[:, :-1]
    right = np.zeros_like(a); right[:, :-1] = a[:, 1:]
    return ((a > thr) & (left < nb) & (right < nb)).sum(1) / np.maximum(np.isfinite(z).sum(1), 1)


# ----------------------------------------------------------------------------- per-event fit
_TCACHE = {}
_TOFF = 1024


def _tmpl_cached(shape, th, frac, half_exp):
    """Template on integer offsets -_TOFF.._TOFF from a peak at fractional index `frac` (multiple of 0.25)."""
    k = (shape, round(float(th), 6), round(float(frac), 2), round(float(half_exp), 4))
    v = _TCACHE.get(k)
    if v is None:
        off = np.arange(-_TOFF, _TOFF + 1, dtype="f8")
        v = tmpl(off - frac, th, half_exp, shape, nsub=5 if th < 4 else 1)
        _TCACHE[k] = v
    return v


def _tmpl_rows(ti_int, tps, th, half_exp, shape):
    """Templates (len(tps), len(ti_int)) for peaks at tps (multiples of 0.25) on the integer index grid ti_int."""
    tps = np.asarray(tps, "f8")
    b = np.floor(tps); fr = np.round((tps - b) * 4).astype(int)
    G = np.empty((len(tps), len(ti_int)))
    for f in np.unique(fr):
        m = fr == f
        v = _tmpl_cached(shape, th, f / 4.0, half_exp)
        idx = ti_int[None, :] - b[m].astype(int)[:, None] + _TOFF
        np.clip(idx, 0, 2 * _TOFF, out=idx)
        G[m] = v[idx]
    return G


def _grid_fit(tw, yw, ww, ip, th_trig, half_exp, shape):
    """Best (chi2, a, tp, th) of baseline(line) + a*shape over the grid, a > 0.  tw, yw: window arrays; ww 0/1.
    Peak times are on a 0.25-cadence lattice (templates are cached per fractional phase)."""
    g = ww > 0
    t = tw[g]; y = yw[g]; ti_int = t.astype(int)
    A = np.stack([np.ones(len(t)), (t - t.mean()) / max(np.ptp(t), 1.0)], 1)
    Q, _ = np.linalg.qr(A)
    yp = y - Q @ (Q.T @ y)
    c0 = float(yp @ yp)
    ip = np.round(ip * 4) / 4
    best = (c0, 0.0, float(ip), float(th_trig))
    offs = np.arange(-4.0, 4.01, 0.25) if th_trig > 4 else np.arange(-2.0, 2.01, 0.25)
    if FITSEED and len(y) >= 5:
        # amendment 6: the trigger works on light curves clipped at +-10 sigma, so for a flare far above the clip it
        # can point several cadences late; also try peak times around the brightest point (3-point running median)
        sm = np.median(np.stack([y[:-2], y[1:-1], y[2:]]), axis=0)
        im = float(t[1:-1][int(np.argmax(sm))])
        if abs(im - ip) > 2: offs = np.unique(np.concatenate([offs, np.round((im - ip) * 4) / 4 + np.arange(-3.0, 3.01, 0.25)]))
    for th in TH_GRID:
        extra = np.round(th * np.array([-1.5, -1.0, -0.5, 0.5, 1.0, 1.5]) * 4) / 4 if shape != "flare" else np.array([])
        tps = ip + np.unique(np.concatenate([offs, extra]))
        G = _tmpl_rows(ti_int, tps, th, half_exp, shape)      # (ntp, nw)
        Gp = G - (G @ Q) @ Q.T
        ss = (Gp * Gp).sum(1); sy = Gp @ yp
        ok = (ss > 1e-9) & (sy > 0)
        c2 = np.where(ok, c0 - sy * sy / np.maximum(ss, 1e-9), c0)
        j = int(np.argmin(c2))
        if c2[j] < best[0]:
            best = (float(c2[j]), float(sy[j] / ss[j]), float(tps[j]), float(th))
    return best + (c0,)


def _lin3(t, y, g):
    """LSQ of y = b0 + b1*(t - mean) + a*g; returns a, e_a, b0, b1, tmean, chi2."""
    tm = t.mean()
    A = np.stack([g, np.ones(len(t)), t - tm], 1)
    cov = np.linalg.inv(A.T @ A + 1e-12 * np.eye(3))
    p = cov @ (A.T @ y)
    return float(p[0]), float(np.sqrt(max(cov[0, 0], 0))), float(p[1]), float(p[2]), float(tm), float(((y - A @ p) ** 2).sum())


def evaluate(y, ip, th_trig, duty, TM, t_sec=None, aux=None, S_trig_else=None):
    """All metrics of one triggered event.  y: light curve in the mode's frame (sigma units, NaN invalid);
    ip, th_trig: peak index and t_half of the triggering template; duty = exposure/cadence; t_sec: exposure mid
    times (s) in the mode's frame order (for the gap test; None -> uniform).  aux: dict(ya, sig, sig_ap, med, med_ap,
    dx, dy, jump) with arrays already in the mode's frame."""
    ne = len(y); ti = np.arange(ne, dtype="f8")
    w = np.isfinite(y).astype("f8"); y0 = np.nan_to_num(y).astype("f8")
    half_exp = 0.5 * duty
    lo = int(max(0, ip - 40 - np.ceil(th_trig))); hi = int(min(ne, ip + max(30, np.ceil(6 * th_trig)) + 1))
    tw, yw, ww = ti[lo:hi], y0[lo:hi], w[lo:hi]
    o = dict(win_lo=lo, win_hi=hi, n_win=int(ww.sum()))
    if ww.sum() < 12:
        o["fit_ok"] = False; return o
    c2, a, tp, th, c0 = _grid_fit(tw, yw, ww, ip, th_trig, half_exp, "flare")
    o.update(fit_ok=True, chi2_line=c0, chi2_flare=c2, dchi2=c0 - c2, tp=tp, th=th)
    if a <= 0:
        o["fit_ok"] = False; return o
    g = ww > 0
    gfull = _tmpl_rows(ti.astype(int), np.array([tp]), th, half_exp, "flare")[0]
    a, ea, b0, b1, tm, _ = _lin3(tw[g], yw[g], gfull[lo:hi][g])
    o.update(a=a, e_a=ea, b0=b0, b1=b1)
    base = b0 + b1 * (ti - tm)
    d = np.where(w > 0, y0 - base, np.nan)
    # F3: run of consecutive valid exposures >= 2.5 sigma, and one-point dominance
    j0 = int(max(0, np.floor(tp - 1))); j1 = int(min(ne, np.ceil(tp + 6 * th) + 1))
    run = 0; mx = 0
    for j in range(j0, j1):
        if w[j] > 0:
            if d[j] >= 2.5: run += 1; mx = max(mx, run)
            else: run = 0
    o["n_run"] = mx
    o["n3"] = int(np.nansum(d[j0:j1] >= 3.0))
    seg = np.where(np.isfinite(d[j0:j1]), d[j0:j1], -np.inf)
    jt = j0 + int(np.argmax(seg)) if len(seg) else int(round(tp))
    o["peak_z"] = float(seg.max()) if len(seg) else np.nan
    g1 = g.copy()
    if lo <= jt < hi: g1[jt - lo] = False
    if g1.sum() >= 10:
        A0 = np.stack([np.ones(g1.sum()), tw[g1] - tw[g1].mean()], 1)
        p0, *_ = np.linalg.lstsq(A0, yw[g1], rcond=None)
        c0d = float(((yw[g1] - A0 @ p0) ** 2).sum())
        c1d = _lin3(tw[g1], yw[g1], gfull[lo:hi][g1])[5]
        o["drop1"] = (c0d - c1d) / max(o["dchi2"], 1e-9)
    else:
        o["drop1"] = 0.0
    # F4: time-reversed and symmetric alternatives (same window, same grids)
    c2r = _grid_fit(tw, yw, ww, ip, th_trig, half_exp, "rev")[0]
    c2g = _grid_fit(tw, yw, ww, ip, th_trig, half_exp, "gauss")[0]
    o["dchi2_rev"] = c2r - c2; o["dchi2_sym"] = c2g - c2
    # F5: containment
    onset = tp - th
    o["n_pre"] = int(w[max(0, int(np.ceil(onset - 12))):max(0, int(np.ceil(onset)))].sum())
    o["n_post"] = int(w[min(ne, int(np.ceil(tp + 4 * th))):].sum())
    a_i = int(max(0, np.floor(onset - 3))); b_i = int(min(ne - 1, np.ceil(tp + 2 * th)))
    if t_sec is not None and b_i > a_i:
        dts = np.abs(np.diff(t_sec[a_i:b_i + 1])); cad = np.median(np.abs(np.diff(t_sec)))
        o["max_gap"] = float(dts.max() / cad) if len(dts) else 1.0
    else:
        o["max_gap"] = 1.0
    # residual scatter in the window
    res = (yw - (b0 + b1 * (tw - tm)) - a * gfull[lo:hi])[g]
    o["mad_win"] = float(1.4826 * np.median(np.abs(res - np.median(res))))
    inm = (tw[g] >= tp - 1) & (tw[g] <= tp + 3 * th)
    o["chi2_in_red"] = float((res[inm] ** 2).mean()) if inm.any() else np.nan
    # F6: other structure outside the event window (event window set to the baseline level)
    # (amendment 2: the fitted flare is subtracted over the whole series and the level and scatter are measured
    #  outside the event window, so that a strong or long flare does not count against its own star)
    m0 = int(max(0, np.floor(onset - 5))); m1 = int(min(ne, np.ceil(tp + 6 * th) + 1))
    ysub = y0 - a * gfull
    vout = (w > 0); vout[m0:m1] = False
    med_out = float(np.median(ysub[vout])) if vout.sum() > 10 else 0.0
    o["mad_out"] = float(1.4826 * np.median(np.abs(ysub[vout] - med_out))) if vout.sum() > 10 else np.nan
    o["n_out"] = int(vout.sum())
    ym = np.where(w > 0, ysub - med_out, 0.0); ym[m0:m1] = 0.0
    TMt = TM.T
    o["S_opp_else"] = float(max((prefilter(-ym) @ TMt).max(), (prefilter(-ym[::-1]) @ TMt).max()))
    o["S_same_else"] = float((prefilter(ym) @ TMt).max())
    o["S_rev_else"] = float((prefilter(ym[::-1]) @ TMt).max())
    if aux is not None:
        ya = aux["ya"]; wa = np.isfinite(ya[lo:hi])
        if wa.sum() >= 10:
            aa, eaa, *_ = _lin3(tw[wa], np.nan_to_num(ya[lo:hi])[wa].astype("f8"), gfull[lo:hi][wa])
            o["ap_snr"] = aa / max(eaa, 1e-9)
            dFa = aa * aux["sig_ap"] * aux["med_ap"]; dFp = a * aux["sig"] * aux["med"]
            o["ap_ratio"] = float(dFa / dFp) if dFp > 0 else np.nan
        else:
            o["ap_snr"] = np.nan; o["ap_ratio"] = np.nan
        outm = np.ones(ne, bool); outm[m0:m1] = False
        inm2 = (ti >= tp - 0.5) & (ti <= tp + max(1.0, th))
        for nm in ("dx", "dy"):
            dd = np.asarray(aux[nm], "f8"); gg = np.isfinite(dd)
            gi = gg & inm2; gb = gg & outm
            if gi.sum() >= 1 and gb.sum() >= 10:
                sh = np.median(dd[gi]) - np.median(dd[gb])
                esh = 1.2533 * 1.4826 * np.median(np.abs(dd[gb] - np.median(dd[gb]))) * np.sqrt(1.0 / gi.sum() + 1.0 / gb.sum())
                o[f"c{nm}"] = float(sh); o[f"c{nm}_sig"] = float(sh / max(esh, 1e-6))
            else:
                o[f"c{nm}"] = np.nan; o[f"c{nm}_sig"] = np.nan
        jf = np.asarray(aux["jump"], "f8")
        o["jump_in"] = float(jf[inm2].mean()) if inm2.any() else np.nan
        o["jump_out"] = float(jf[outm].mean()) if outm.any() else np.nan
    return o


# ----------------------------------------------------------------------------- cuts
def load_cuts():
    with open(os.path.join(os.path.dirname(__file__), "cuts.json")) as f:
        return json.load(f)


def apply_cuts(df, C, cluster=True):
    """Sequential cut flags F0..F8 on an evaluated-event table (one mode).  Returns (df with ok_F* and npass, list of names)."""
    import pandas as pd
    d = df.copy()
    f = lambda s: s.fillna(False).astype(bool)
    d["ok_F0"] = f(d.qual)
    d["ok_F1"] = f(d.S >= C["S_trig"])
    d["ok_F2"] = f(d.fit_ok.astype(bool) & (d.dchi2 >= C["dchi2_min"]) & (d.a >= C["a_min"]))
    d["ok_F3"] = f((d.n_run >= C["n_run_min"]) & (d.drop1 * d.dchi2 >= C["dchi2_drop1_min"]))
    d["ok_F4"] = f((d.dchi2_rev >= np.maximum(C["dchi2_rev_min"], C.get("dchi2_rev_frac", 0.0) * d.dchi2)) &
                   (d.dchi2_sym >= np.maximum(C["dchi2_sym_min"], C.get("dchi2_sym_frac", 0.0) * d.dchi2)))
    d["ok_F5"] = f((d.n_pre >= C["n_pre_min"]) & (d.n_post >= C["n_post_min"]) & (d.th <= C["th_max_cad"]) & (d.max_gap <= C["max_gap"]))
    d["sig_ratio_out"] = d.sig_ratio * d.mad_out.where(d.mad_out.notna(), 1.0)       # scatter outside the event window / typical at that magnitude
    d["ok_F6"] = f((d.sig_ratio_out <= C["sig_ratio_max"]) & (d.S_opp_else < np.maximum(C["S_trig"], C.get("opp_frac", 0.0) * d.S)) & (d.iso_frac <= C["iso_frac_max"]))
    d["ok_F7"] = f((d.ap_snr >= C["ap_snr_min"]) & (d.ap_ratio >= C["ap_ratio_min"]) & (d.ap_ratio <= C["ap_ratio_max"]))
    names = [f"ok_F{i}" for i in range(8)]
    pre = np.ones(len(d), bool)
    for n in names: pre &= d[n].values
    d["pass_F0_7"] = pre
    d["n_cluster"] = 0
    if cluster and pre.any():
        s = d[pre]
        for (ds, det, date), gdf in s.groupby(["ds", "det", "date"]):
            tp = gdf.tp.values
            nn = (np.abs(tp[:, None] - tp[None, :]) <= C["cluster_tol"]).sum(1) - 1
            d.loc[gdf.index, "n_cluster"] = nn
    d["ok_F8"] = d.n_cluster < C["n_cluster_max"]
    d["pass_all"] = d.pass_F0_7 & d.ok_F8
    return d, names + ["ok_F8"]


# ----------------------------------------------------------------------------- set-level detrending helpers
def detrend_set(ds, det, date, fluxes=("psf", "ap02")):
    """Ensemble products for each flux type and the full PSF-flux detrending.  Returns dict."""
    S = T.load_set(ds, det, date, names=fluxes + ("dx", "dy", "iflag", "pflag"))
    ref, inf = S["ref"], S["inf"]
    decor = DECOR[ds][date]
    out = dict(S=S, ref=ref, inf=inf, decor=decor)
    for fx in fluxes:
        F = T.valid_flux(S, fx)
        if fx != "psf": F[~np.isfinite(out["F_psf"])] = np.nan
        E = T.ensemble(F, ref)
        sub = E["sub"]
        rs, _ = T.residuals(F[sub], E, ref, sub)
        f0 = T.finish(rs, ref.iloc[sub], inf, decor, good=None, cm_med=E["cm_med"])
        out["F_" + fx] = F; out["E_" + fx] = E; out["sexp_" + fx] = f0["s_exp"]; out["bad_" + fx] = f0["bad_exp"]
    return out


def detrend_rows(D, fx, rows, F=None, chunk=20000):
    """Detrend the given rows of flux type fx (or of the replacement matrix F, row-aligned with rows)."""
    ref, inf = D["ref"], D["inf"]
    zs, rs, sg, md = [], [], [], []
    for s in range(0, len(rows), chunk):
        rr = rows[s:s + chunk]
        Fr = D["F_" + fx][rr] if F is None else F[s:s + chunk]
        r, med = T.residuals(Fr, D["E_" + fx], ref, rr)
        fin = T.finish(r, ref.iloc[rr], inf, D["decor"], s_exp=D["sexp_" + fx], bad_exp=D["bad_" + fx])
        zs.append(fin["z"]); rs.append(fin["r"]); sg.append(fin["sigma"]); md.append(med)
    return dict(z=np.concatenate(zs), r=np.concatenate(rs), sigma=np.concatenate(sg), med=np.concatenate(md))


def sigma_ratio(mag, sigma, qual, mag_q=None, sig_q=None):
    """sigma / median sigma of quality stars within +-0.25 mag (running median on a 0.1 mag grid)."""
    if mag_q is None: mag_q, sig_q = mag[qual], sigma[qual]
    grid = np.arange(15.0, 27.01, 0.1)
    med = np.full(len(grid), np.nan)
    for i, m in enumerate(grid):
        s = sig_q[np.abs(mag_q - m) <= 0.25]
        if len(s) >= 10: med[i] = np.median(s)
    ok = np.isfinite(med)
    if ok.sum() < 2: return np.full(len(mag), np.nan), (grid, med)
    ref = np.interp(mag, grid[ok], med[ok])
    return sigma / ref, (grid[ok], med[ok])
