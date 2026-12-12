"""Profile test for single-epoch candidates (PREREG-techno D9; labels only, can only lower a stage).

usage: profile_fit.py TARGETDIR OUTDIR (i:k [i:k ...] | --vet2) -> OUTDIR/profile_fit.json

Light that passed through the spectrograph is at least as broad as the LSF (FWHM 4.3 km/s = 4.6 px). For the residual
d of epoch i around pixel k we fit (a) one Gaussian with FWHM fixed at the LSF and free centre/amplitude, and
(b) the same with FWHM free; we report chi2/dof of (a) on +-8 px using the pipeline weights, and the fitted FWHM of (b).
Known answer: the same fits on an LSF Gaussian of the candidate's fitted amplitude injected into the same epoch
at 40 px either side of k (that epoch's real noise). A candidate is 'sub-LSF / not light' if its chi2/dof exceeds
the larger injected value by a factor > 3 or its free FWHM < 0.5 LSF.
"""
import sys, json, pathlib
import numpy as np
from scipy.optimize import curve_fit
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from core import *  # noqa

SIG = FWHM / 2.3548
W8 = 8


def g(x, A, x0, s):
    return A * np.exp(-0.5 * ((x - x0) / s) ** 2)


def fit(d, w, j):
    x = np.arange(j - W8, j + W8 + 1); y = d[x]; ww = w[x]
    m = np.isfinite(y) & (ww > 0)
    x, y, ww = x[m], y[m], ww[m]
    if len(x) < 10:
        return None
    sd = 1 / np.sqrt(ww)
    pa, _ = curve_fit(lambda xx, A, x0: g(xx, A, x0, SIG), x, y, p0=[max(y.max(), 1e-3), j], sigma=sd, maxfev=5000)
    chi_a = float(np.sum(((y - g(x, pa[0], pa[1], SIG)) / sd) ** 2) / (len(x) - 2))
    try:
        pb, _ = curve_fit(g, x, y, p0=[pa[0], pa[1], SIG], sigma=sd, bounds=([0, j - 4, 0.3], [10, j + 4, 10]), maxfev=5000)
        fw = float(pb[2] * 2.3548 / FWHM)
    except Exception:
        fw = float("nan")
    return dict(A=float(pa[0]), chi2dof_lsf=chi_a, fwhm_free_over_lsf=fw)


def main():
    T = Target(sys.argv[1]); od = pathlib.Path(sys.argv[2])
    out = []
    args = sys.argv[3:]
    if args == ["--vet2"]:  # every S1c candidate that reached rules 7-8
        args = [f"{v['i']}:{v['k']}" for v in json.load(open(od / "vet2.json")) if v["ch"] == "S1c"]
    for arg in args:
        i, k = (int(x) for x in arg.split(":"))
        lo = (k // RB) * RB; hi = min(T.k, lo + RB)
        ch = T.load(lo, hi); a = ch["a"]
        P = prep(ch)
        d, w = P["d"][i].astype(float), P["w"][i].astype(float)
        j = k - a
        c = fit(d, w, j)
        if c is None:
            out.append(dict(epoch=i, k=k, lam=float(T.wave[k]), cand=None, injected=[], sub_lsf=False, note="too few valid pixels"))
            continue
        inj = []
        for off in (-40, 40, -60, 60, -80, 80):
            if len(inj) == 2:
                break
            dd = d + g(np.arange(len(d)), c["A"], j + off, SIG)
            if not (0 <= j + off - W8 and j + off + W8 < len(d)):
                continue
            ri = fit(dd, w, j + off)
            if ri is not None:
                inj.append(ri)
        ref = max([r["chi2dof_lsf"] for r in inj], default=np.nan)
        sub = bool((np.isfinite(ref) and c["chi2dof_lsf"] > 3 * ref) or c["fwhm_free_over_lsf"] < 0.5)
        r = dict(epoch=i, k=k, lam=float(T.wave[k]), cand=c, injected=inj, sub_lsf=sub)
        out.append(r)
        print(f"{T.wave[k]:.3f} ep {i}: A {c['A']:.3f} chi2/dof(LSF) {c['chi2dof_lsf']:.1f} FWHM_free/LSF {c['fwhm_free_over_lsf']:.2f} | "
              f"injected chi2/dof {[round(x['chi2dof_lsf'], 1) for x in inj]} FWHM {[round(x['fwhm_free_over_lsf'], 2) for x in inj]} -> sub_lsf {sub}")
    json.dump(out, open(od / "profile_fit.json", "w"), indent=1)


if __name__ == "__main__":
    main()
