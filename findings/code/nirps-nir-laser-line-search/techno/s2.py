"""Channel S2 (PREREG-techno §3): persistent stellar-frame lines, target stack vs reference-star stack.

usage: s2.py TARGET_OUT REF_OUT   (each holds main.npz from search.py) -> TARGET_OUT/s2.npz, peaks in s2_peaks.json
"""
import sys, json, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from core import *  # noqa
from scipy.ndimage import correlate1d

THR = 6.0


def align_ref(Href, vsys_t, vsys_r):
    """Reference stack on the target's pixel grid (both in their own stellar frames)."""
    s = int(np.rint(np.log((1 + vsys_t / C) / (1 + vsys_r / C)) / DLN))
    out = np.full_like(Href, np.nan)
    if s >= 0:
        out[s:] = Href[:len(Href) - s]
    else:
        out[:s] = Href[-s:]
    return out, s


def s2_stat(H, Hr, a, lo, hi):
    """S2 statistic on the slice [a, b) of full-length arrays H, Hr (already aligned); returns S' over core [lo,hi)."""
    with np.errstate(all="ignore"):
        valid = np.isfinite(H) & np.isfinite(Hr) & (H > TMIN) & (Hr > TMIN) & (H != 0)
    R = np.zeros_like(H)
    for j in range(a // S2B, -(-(a + len(H)) // S2B)):
        s0, s1 = max(a, j * S2B) - a, min(a + len(H), (j + 1) * S2B) - a
        m = valid[s0:s1].copy()
        if m.sum() < 50:
            continue
        x, y = Hr[s0:s1], H[s0:s1]
        for _ in range(3):
            A = np.vstack([np.ones(m.sum()), x[m]]).T
            coef, *_ = np.linalg.lstsq(A, y[m], rcond=None)
            r = y - (coef[0] + coef[1] * x)
            sd = 1.4826 * np.nanmedian(np.abs(r[m] - np.nanmedian(r[m])))
            m = valid[s0:s1] & (np.abs(r) < 3 * sd)
        R[s0:s1] = np.where(valid[s0:s1], r, 0.0)
    W = valid.astype(float)
    S = mf(R * W, W)
    sc = robust_scale(S, a, lo, hi, valid)
    return S[lo - a:hi - a] / sc, R


def main():
    to, ro = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    zt, zr = np.load(to / "main.npz"), np.load(ro / "main.npz")
    H = np.where(zt["W"] > 0, zt["H"], np.nan).astype(float)
    Hr0 = np.where(zr["W"] > 0, zr["H"], np.nan).astype(float)
    Hr, s = align_ref(Hr0, float(zt["vsys"]), float(zr["vsys"]))
    K = len(H)
    Sp = np.zeros(K, np.float32)
    Rr = np.zeros(K, np.float32)
    for lo in range(0, K, 5 * RB):
        hi = min(K, lo + 5 * RB)
        a, b = max(0, lo - MARGIN), min(K, hi + MARGIN)
        sp, R = s2_stat(H[a:b], Hr[a:b], a, lo, hi)
        Sp[lo:hi] = np.nan_to_num(sp)
        Rr[lo:hi] = R[lo - a:hi - a]
    pk = {}
    for nm, sg in (("S2", 1), ("S2_neg", -1)):
        p, v = peaks(sg * Sp, THR, 0, 0, K)
        pk[nm] = [dict(k=int(x), S=float(sg * y)) for x, y in zip(p, v)]
    np.savez(to / "s2.npz", S2=Sp, R=Rr, shift=s, ref=str(ro))
    json.dump(pk, open(to / "s2_peaks.json", "w"))
    print("S2 shift", s, "px; counts", {k: len(v) for k, v in pk.items()})


if __name__ == "__main__":
    main()
