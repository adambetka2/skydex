"""Close look at single-epoch candidates: same-night epochs, BERV of re-detections, profiles. usage: deeplook.py TARGETDIR OUTDIR i:k [i:k ...]"""
import sys, json, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from core import *  # noqa
FW = int(round(FWHM))
T = Target(sys.argv[1]); od = pathlib.Path(sys.argv[2])
sE = vshift(T.berv)
for arg in sys.argv[3:]:
    i, k = (int(x) for x in arg.split(":"))
    lo = (k // RB) * RB; hi = min(T.k, lo + RB)
    ch = T.load(lo, hi); a = ch["a"]
    P = prep(ch); num, den = P["w"] * P["d"], P["w"]
    S = mf(num, den); Sp = S[:, lo - a:hi - a] / robust_scale(S, a, lo, hi, den > 0)
    q = Sp[:, k - lo - FW:k - lo + FW + 1].max(1)
    same = np.flatnonzero((np.abs(T.bjd - T.bjd[i]) < 0.5))
    print(f"\n== epoch {i} k {k} lam_bary {T.wave[k]:.3f} BJD {T.bjd[i]:.4f} BERV {T.berv[i]:.2f} S'={q[i]:.1f}")
    print(" same-night epochs (dt hours, S'):", [(round((T.bjd[m]-T.bjd[i])*24, 2), round(float(q[m]), 1)) for m in same])
    other = np.abs(T.bjd - T.bjd[i]) > 0.5
    rd = np.flatnonzero(other & (q >= 3))
    print(" re-detections S'>=3:", len(rd), "BERV of those: pct", np.percentile(T.berv[rd], [0, 25, 50, 75, 100]).round(1) if len(rd) else None,
          " all-epoch BERV median", np.median(T.berv).round(1))
    if len(rd):
        # compare S' at same stellar pixel vs at same topocentric pixel for the re-detecting epochs
        print(" re-detecting epochs: mean S' at stellar k", q[rd].mean().round(2))
    j = k - a
    print(" d profile (epoch):", P["d"][i, j - 6:j + 7].round(3))
    print(" sky/flux (epoch):", (ch["sky"][i, j - 6:j + 7] / ch["f"][i, j - 6:j + 7]).round(4))
    print(" qual:", ch["qual"][i, j - 6:j + 7], " atm:", ch["atm"][i, j - 6:j + 7].round(3))
    print(" T template:", P["T"][j - 6:j + 7].round(3))
    print(" e/f (epoch):", (ch["e"][i, j - 6:j + 7] / ch["f"][i, j - 6:j + 7]).round(4))
    m = T.meta[i]
    print(" meta:", {x: m[x] for x in ("dp_id", "mjd", "exptime", "snr", "airm", "procsoft")})
