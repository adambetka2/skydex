"""Stack the extractions of 47_spec_extract.py (rules S4, S7, S8 of work/highz/RULES_followup_2026-12-12.md).
GRISM, per object: line flux at each wavelength = sum over +-w rows (w = h) of [spectrum - running median over +-40 rows outside
+-(w + 3)], in erg s-1 cm-2 through the detector's star calibration; exposures combined by an inverse-variance weighted mean (variance per
exposure from its blank offsets) after a 4-sigma clip against the median over exposures (>= 6 exposures); noise = 1.4826 x MAD of the 16
stacked blank offsets within +-25 nm (blank rows under the trace of a catalogue source brighter than 21.0 are dropped, amendment F1).  Also: two halves by time, the stack of the frames with artificial lines, continuum f_nu.
PRISM, per object: f_nu per row, averaged in the bins B 800-950, J 1050-1250, H 1300-1600 nm per exposure and offset, stacked the same way.
usage: 49_spec_stack.py <objects.csv> GRISM|PRISM [kinds, e.g. target,vstar]   -> work/highz/spec/stack/<element>_<cid>.npz, stack_<element>.csv"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0, "code/muse_grism"); import speclib as L
BLANKMAG = 21.0          # amendment F1: blank offsets are dropped only under traces of sources brighter than this (rule S3 said 24.5)
HC = 6.62607015e-34 * 2.99792458e8; LG = np.arange(1000.0, 1930.1, 1.0); BINS = dict(B=(800, 950), J=(1050, 1250), H=(1300, 1600))
def mad(a, axis=None): return 1.4826 * np.nanmedian(np.abs(a - np.nanmedian(a, axis=axis, keepdims=True)), axis=axis)
def linesum(s, w):
    """s: (noff, n) -> continuum-subtracted box sums over +-w rows"""
    n = s.shape[1]; pad = np.pad(s, ((0, 0), (40, 40)), constant_values=np.nan); win = np.lib.stride_tricks.sliding_window_view(pad, 81, axis=1).copy(); win[:, :, 40 - w - 3:40 + w + 4] = np.nan
    cont = np.nanmedian(win, axis=2); r = s - cont; padr = np.pad(r, ((0, 0), (w, w)), constant_values=np.nan); box = np.lib.stride_tricks.sliding_window_view(padr, 2 * w + 1, axis=1)
    nn = np.isnan(box).sum(axis=2); out = np.nansum(box, axis=2) * (2 * w + 1) / np.maximum(2 * w + 1 - nn, 1); out[nn > max(1, w // 2)] = np.nan; return out, cont
def regrid(lam, a):
    """rows -> LG (nearest valid within 1.2 nm, linear otherwise)"""
    out = np.full((a.shape[0], len(LG)), np.nan)
    for j in range(a.shape[0]):
        ok = np.isfinite(a[j])
        if ok.sum() > 10:
            v = np.interp(LG, lam[ok], a[j][ok], left=np.nan, right=np.nan); near = np.abs(lam[ok][np.clip(np.searchsorted(lam[ok], LG), 0, ok.sum() - 1)] - LG) < 2.5; out[j] = np.where(near, v, np.nan)
    return out
def combine(X, var):
    """X: (nexp, noff, nl); var: (nexp,) -> weighted mean with one 4-sigma clip against the median over exposures"""
    X = np.where(np.isfinite(X), X, np.nan); sd = np.sqrt(var)[:, None, None]
    if X.shape[0] >= 6: X[np.abs(X - np.nanmedian(X, axis=0)) > 4 * sd] = np.nan
    wgt = np.where(np.isfinite(X), 1 / var[:, None, None], 0.0); n = (wgt > 0).sum(axis=0); return np.where(n > 0, np.nansum(np.nan_to_num(X) * wgt, axis=0) / np.maximum(wgt.sum(axis=0), 1e-300), np.nan), n
def noise(blank):
    """blank: (16, nl) stacked blank offsets -> sigma(lambda) from the MAD within +-25 grid points"""
    pad = np.pad(blank, ((0, 0), (25, 25)), constant_values=np.nan); win = np.lib.stride_tricks.sliding_window_view(pad, 51, axis=1); return mad(win.transpose(1, 0, 2).reshape(blank.shape[1], -1), axis=1)
def grism(cid, files):
    E = []
    for f in files:
        z = np.load(f, allow_pickle=False); lam = z["lam"]; w = int(z["h"]); conv = HC / (lam * 1e-9) / (float(z["K"]) * z["aeff"]) * 1e3          # erg s-1 cm-2 per DN/s
        s = z["spec"].astype(np.float64); ls, cont = linesum(s, w); ls[1:][z["cmag_off"][1:].astype(np.float32) < BLANKMAG] = np.nan; F = regrid(lam, ls * conv)
        fn = regrid(lam, s[:1] / (float(z["K"]) * L.PHOT * z["aeff"] * z["dlam"] / lam)); cm = np.interp(LG, lam, z["cmag"], left=99, right=99); e = dict(F=F, fnu=fn[0], cmag=cm, start=str(z["start"]), sig=float(z["sig"]), var=float(mad(np.where(np.isfinite(F[1:]), F[1:], np.nan)) ** 2))
        if "inj" in z.files:
            li, _ = linesum(z["inj"].astype(np.float64), w); e["inj"] = regrid(lam, li * conv); e["inj_off"] = z["inj_off"]; e["inj_flux"] = z["inj_flux"]
        if np.isfinite(e["var"]) and e["var"] > 0: E.append(e)
    if len(E) < 3: return None
    E.sort(key=lambda e: e["start"]); X = np.array([e["F"] for e in E]); var = np.array([e["var"] for e in E]); st, n = combine(X, var); sg = noise(st[1:]); out = dict(lam=LG, flux=st[0], sigma=sg, nexp=n[0], blank=st[1:], cmag=np.min([e["cmag"] for e in E], axis=0), n_frames=len(E), sig_px=np.median([e["sig"] for e in E]))
    hlf = len(E) // 2
    for nm, sl in (("h1", slice(0, hlf)), ("h2", slice(hlf, None))):
        s2, _ = combine(X[sl], var[sl]); out[nm] = s2[0]; out[nm + "_sigma"] = noise(s2[1:])
    fn = np.array([e["fnu"] for e in E]); out["fnu"] = np.nanmedian(fn, axis=0)
    if all("inj" in e for e in E):
        XI = np.array([e["inj"] for e in E]); si, _ = combine(XI, var); offs = list(np.load(files[0])["off"]); out["inj"] = np.array([si[k] - st[offs.index(o)] for k, o in enumerate(E[0]["inj_off"])]); out["inj_off"] = E[0]["inj_off"]; out["inj_flux"] = E[0]["inj_flux"]
    return out
def prism(cid, files):
    E = []
    for f in files:
        z = np.load(f, allow_pickle=False); lam = z["lam"]; s = z["spec"].astype(np.float64); s[1:][z["contam"][1:]] = np.nan; fn = s / (float(z["K"]) * L.PHOT * z["aeff"] * z["dlam"] / lam); v = {}
        for b, (l0, l1) in BINS.items():
            k = (lam >= l0) & (lam < l1); ok = np.isfinite(fn[:, k]).mean(axis=1) >= 0.6 if k.sum() >= 4 else np.zeros(len(fn), bool); v[b] = np.where(ok, np.nanmean(fn[:, k], axis=1) if k.sum() else np.nan, np.nan)
        E.append(dict(v=v, start=str(z["start"]), prog=os.path.basename(f).split("__")[1][1:6], cmag=float(np.nanmin(z["cmag"]))))
    if len(E) < 2: return None
    out = dict(n_frames=len(E), cmag=min(e["cmag"] for e in E))
    for b in BINS:
        X = np.array([e["v"][b] for e in E]); var = mad(X[:, 1:], axis=1) ** 2; ok = np.isfinite(var) & (var > 0) & np.isfinite(X[:, 0])
        if ok.sum() < 2: out[b] = np.nan; out["e" + b] = np.nan; continue
        st, n = combine(X[ok][:, :, None], var[ok]); out[b] = float(st[0, 0]); out["e" + b] = float(mad(st[1:, 0])); out["n" + b] = int(ok.sum())
    return out
if __name__ == "__main__":
    O = pd.read_csv(sys.argv[1]); el = sys.argv[2]; kinds = sys.argv[3].split(",") if len(sys.argv) > 3 else list(O.kind.unique()); os.makedirs(L.W + "stack", exist_ok=True); rows = []
    O = O[O.kind.isin(kinds)]
    shard = ""
    if len(sys.argv) > 4:
        i, n = [int(v) for v in sys.argv[4].split("/")]; O = O.iloc[i::n]; shard = "_shard%dof%d" % (i, n)
    for o in O.itertuples():
        files = sorted(glob.glob(L.W + "ext/%s/%s__*.npz" % (el, o.cid)))
        if not files: continue
        r = grism(o.cid, files) if el == "GRISM" else prism(o.cid, files)
        if r is None: continue
        if el == "GRISM":
            np.savez(L.W + "stack/GRISM_%s.npz" % o.cid, **r); sn = r["flux"] / r["sigma"]; k = (LG >= 1020) & (LG <= 1900) & np.isfinite(sn)
            if k.sum() < 10: continue
            bsn = (r["blank"] / r["sigma"])[:, k]
            mags = dict(m_f106=o.m_f106, m_f129=o.m_f129, m_f158=o.m_f158, m_f184=o.m_f184); cat = L.fnu_njy(mags, LG); q = r["fnu"] / cat; kk = (LG >= 1050) & (LG <= 1850)
            rows.append(dict(cid=o.cid, kind=o.kind, n_frames=r["n_frames"], sigma_med_1e17=round(float(np.nanmedian(r["sigma"][k]) * 1e17), 3), max_sn=round(float(np.nanmax(sn[k])), 2) if o.kind != "target" else np.nan, lam_max_sn=float(LG[k][np.nanargmax(sn[k])]) if o.kind != "target" else np.nan,
                             blank_sn_sd=round(float(mad(bsn)), 3), blank_n_gt4=int((bsn > 4).sum()), blank_n=int(np.isfinite(bsn).sum()), fnu_ratio_med=round(float(np.nanmedian(q[kk])), 3), fnu_ratio_blue=round(float(np.nanmedian(q[(LG >= 1050) & (LG < 1300)])), 3), fnu_ratio_red=round(float(np.nanmedian(q[(LG >= 1500) & (LG <= 1850)])), 3)))
        else: rows.append(dict(cid=o.cid, kind=o.kind, **{k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}))
    R = pd.DataFrame(rows)
    if len(R)==0: R=pd.DataFrame(columns=["cid","kind","n_frames","sigma_med_1e17","max_sn","lam_max_sn","blank_sn_sd","blank_n_gt4","blank_n","fnu_ratio_med","fnu_ratio_blue","fnu_ratio_red"])
    R.to_csv(L.W + "stack_%s_%s%s.csv" % (el, "_".join(kinds), shard), index=False); print(R.groupby("kind").size().to_dict() if len(R) else "no stacks")
