"""Extract 1-D spectra at predicted traces from the cached dispersed frames (rules S3, S7 of work/highz/RULES_followup_2026-12-12.md).
For every object of <objects.csv> (cid, ra, dec, kind, m_f106, m_f129, m_f158, m_f184) in every frame of <coverage.csv> that holds it:
  trace from the detector field model (46_spec_fieldmodel.py): column x0 + a + b t, rows t = y - y0, wavelength from (t_ref, k);
  per row: sum over the 2h+1 columns nearest the trace (h = ceil(2 sigma)), minus (2h+1) x the median of the columns 12-60 px on either side;
  the same at 16 blank offsets (+-14, 20, ..., 56 px); per offset and row, the magnitude of the brightest catalogue
  source (< 24.5) whose own trace lies within h + 3 px (cmag_off; contam = any such source); rows where the effective area is below 5% of
  its peak are not calibrated;
  for kind 'target': a 41-column rectified cutout, and a second pass with artificial lines (2-D Gaussians of the local width; 2, 4, 8 and
  16 e-17 erg s-1 cm-2 at offsets +26, -26, +44, -44 px; 1100, 1250, 1400, 1550, 1700, 1850 nm) added to the strip before extraction.
Output: work/highz/spec/ext/<element>/<cid>__<exposure>.npz.     usage: 47_spec_extract.py <objects.csv> <coverage.csv> <element> [i/n]"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, importlib.util, numpy as np, pandas as pd
sys.path.insert(0, "code/muse_grism"); import speclib as L
def _design(u, v, kind):
    if kind == "const": return np.ones_like(u)[:, None]
    if kind == "x": return np.c_[np.ones_like(u), u]
    if kind == "lin": return np.c_[np.ones_like(u), u, v]
    if kind == "deg2": return np.c_[np.ones_like(u), u, v, u * u, u * v, v * v]
    raise ValueError(kind)
def evalk(mod, x0, y0):
    x0 = np.atleast_1d(np.asarray(x0, float)); y0 = np.atleast_1d(np.asarray(y0, float))
    u = (x0 - 2044) / 2044; v = (y0 - 2044) / 2044
    return _design(u, v, mod["kind"]) @ np.array(mod["coef"])
def par(m, x0, y0, exp):
    p = {q: float(evalk(m[q], x0, y0)[0]) for q in ("b", "k", "sig", "logK")}
    p["a"] = float(evalk(m["a"], x0, y0)[0]) + m["a_off"].get(exp, 0.0)
    p["t_ref"] = float(evalk(m["t_ref"], x0, y0)[0]) + m["t_ref_off"].get(exp, 0.0)
    return p
OFF = np.array([0] + [s * o for o in range(14, 57, 6) for s in (1, -1)]); HC = 6.62607015e-34 * 2.99792458e8
INJ = {26: 2e-17, -26: 4e-17, 44: 8e-17, -44: 16e-17}; INJL = (1100.0, 1250.0, 1400.0, 1550.0, 1700.0, 1850.0); LRANGE = dict(GRISM=(985.0, 1945.0), PRISM=(745.0, 1830.0))
def trows(el, p, y0):
    """integer detector rows of the trace and their wavelengths"""
    yy = np.arange(max(int(y0) - 700, 4), min(int(y0) + 800, 4084)); lam = L.lam_of_t(el, yy - y0, p["t_ref"], p["k"]); ok = np.isfinite(lam) & (lam >= LRANGE[el][0]) & (lam <= LRANGE[el][1]); return yy[ok], lam[ok]
def line_dn(flux_cgs, lam, sca, el, K):
    """DN/s of a line of flux (erg s-1 cm-2) at lam (nm)"""
    w, a = L.aeff(sca, el); return flux_cgs * 1e-3 * np.interp(lam, w, a) * (lam * 1e-9) / HC * K
def sums(strip, xc_rel, h):
    """sum over 2h+1 columns nearest xc_rel (per row), NaN if any pixel is NaN"""
    n = strip.shape[0]; ci = np.rint(xc_rel).astype(int); out = np.full(n, np.nan)
    for i in range(n):
        lo = ci[i] - h; hi = ci[i] + h + 1
        if lo >= 0 and hi <= strip.shape[1]: out[i] = strip[i, lo:hi].sum()
    return out
if __name__ == "__main__":
    O = pd.read_csv(sys.argv[1]); C = pd.read_csv(sys.argv[2]); el = sys.argv[3]; C = C[(C.element == el) & C.cid.isin(O.cid)]; FM = json.load(open(L.W + "hiermodel.json"))
    exps = sorted(C.exposure.unique())
    if len(sys.argv) > 4: i, n = [int(v) for v in sys.argv[4].split("/")]; exps = exps[i::n]
    S = pd.read_parquet(L.W + "sources.parquet"); os.makedirs(L.W + "ext/" + el, exist_ok=True); O = O.set_index("cid"); nd = 0
    for exp in exps:
        det = int(exp.split("_wfi")[1][:2]); key = "%s_%d_%02d" % (el, int(exp[1:6]), det)
        if key not in FM or not FM[key]["usable"] or exp not in FM[key].get("a_off", {}) or not os.path.exists(L.frame_path(exp)): print("SKIP", exp, "no usable hiermodel/offset or no frame", flush=True); continue
        m = FM[key]; d, meta = L.load_frame(exp); d = d - L.background(d); w = L.wcs_of(exp)
        xs, ys = w.invert(S.ra.values, S.dec.values); near = np.isfinite(xs) & (xs > -80) & (xs < 4170) & (ys > -1000) & (ys < 5100); Sx = S[near].assign(x0=xs[near], y0=ys[near])
        Sx = Sx.assign(a=evalk(m["a"], Sx.x0, Sx.y0) + m["a_off"].get(exp, 0.0), b=evalk(m["b"], Sx.x0, Sx.y0), tr=evalk(m["t_ref"], Sx.x0, Sx.y0) + m["t_ref_off"].get(exp, 0.0), kk=evalk(m["k"], Sx.x0, Sx.y0)); Sx["mb"] = Sx[["m_f129", "m_f158"]].min(axis=1)
        for r in C[C.exposure == exp].itertuples():
            o = O.loc[r.cid]; p = par(m, r.x0, r.y0, exp); h = int(np.ceil(2 * p["sig"])); yy, lam = trows(el, p, r.y0)
            if len(yy) < 30: continue
            t = yy - r.y0; xc = r.x0 + p["a"] + p["b"] * t; X0 = int(np.floor(xc.min())) - 75; X1 = int(np.ceil(xc.max())) + 76
            if X0 < 4 or X1 > 4084: continue
            strip = d[yy[0]:yy[-1] + 1, X0:X1].astype(np.float64); xr = xc - X0; cols = np.arange(X1 - X0)[None, :] - xr[:, None]
            side = (np.abs(cols) >= 12) & (np.abs(cols) <= 60); bg = np.nanmedian(np.where(side, strip, np.nan), axis=1); st = strip - bg[:, None]
            spec = np.array([sums(st, xr + of, h) for of in OFF])
            # traces of catalogue sources near this trace: flag rows of each offset, and the brightest magnitude on the target trace
            con = np.zeros(spec.shape, bool); cmag = np.full(len(yy), 99.0); cmo = np.full(spec.shape, 99.0, np.float32); nb = Sx[(np.abs(Sx.x0 + Sx.a - (r.x0 + p["a"])) < 75) & (np.abs(Sx.y0 - r.y0) < 1500) & (np.hypot(Sx.x0 - r.x0, Sx.y0 - r.y0) > 3)]
            for s in nb.itertuples():
                ts = yy - s.y0; ls = L.lam_of_t(el, ts, s.tr, s.kk); on = np.isfinite(ls) & (ls >= LRANGE[el][0] - 15) & (ls <= LRANGE[el][1] + 15); xsrc = s.x0 + s.a + s.b * ts
                for j, of in enumerate(OFF):
                    hit = on & (np.abs(xsrc - (xc + of)) <= h + 3); con[j] |= hit; cmo[j][hit] = np.minimum(cmo[j][hit], s.mb)
                    if j == 0: cmag[hit] = np.minimum(cmag[hit], s.mb)
            K = float(np.exp(p["logK"])); wv, av = L.aeff(det, el); ae = np.interp(lam, wv, av); ae = np.where(ae >= 0.05 * av.max(), ae, np.nan); dl = np.abs(L.dlam_dt(el, t, p["t_ref"], p["k"]))
            out = dict(lam=lam, t=t, spec=spec.astype(np.float32), contam=con, cmag=cmag.astype(np.float32), cmag_off=cmo.astype(np.float16), off=OFF, h=h, K=K, aeff=ae, dlam=dl, exptime=float(meta["exptime"]), start=str(meta["start"]), quality=str(meta["quality"]),
                       x0=r.x0, y0=r.y0, **{q: p[q] for q in ("a", "b", "t_ref", "k", "sig")})
            if o["kind"] in ("target", "cand"):
                ci = np.rint(xr).astype(int); out["cut"] = np.array([st[i, ci[i] - 20:ci[i] + 21] for i in range(len(yy))], np.float32)
                if el == "GRISM":
                    st2 = st.copy(); cc = np.arange(st.shape[1])[None, :]; rr = np.arange(st.shape[0])[:, None]
                    for of, fl in INJ.items():
                        for li in INJL:
                            j = int(np.argmin(np.abs(lam - li)))
                            if abs(lam[j] - li) > 3: continue
                            st2 += line_dn(fl, li, det, el, K) * np.exp(-0.5 * (((cc - (xr[j] + of)) / p["sig"]) ** 2 + ((rr - j) / p["sig"]) ** 2)) / (2 * np.pi * p["sig"] ** 2)
                    out["inj"] = np.array([sums(st2, xr + of, h) for of in INJ]).astype(np.float32); out["inj_off"] = np.array(list(INJ)); out["inj_flux"] = np.array(list(INJ.values()))
            np.savez(L.W + "ext/%s/%s__%s.npz" % (el, r.cid, exp), **out); nd += 1
        print(exp, "done; total extractions", nd, flush=True)
