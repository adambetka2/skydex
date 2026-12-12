"""Searched-pixel coverage, and the pixels where the post-hoc D8 test would hide a real persistent line.

usage: d8loss.py OUT [OUT_JSON]      (OUT = run.sh's out/ directory; needs OUT/<target>/main.npz and summary.json)

Coverage: fraction of the full wavelength grid with non-zero stack weight W (searched pixels).

D8 (s2diag.py) classes an S2 survivor as `ref-absorption-mismatch` (natural) when the target stack does not rise
above 1 + 3*noise of its local upper envelope and the aligned reference stack has a line >= 10% deep. A real
steady line of amplitude A (fraction of local flux) is hidden the same way at pixel k when
    H[k] * (1 + A) / env_T[k] <= 1 + 3 * noise[k]   and   1 - H_ref[k] / env_R[k] >= 0.10.
This mirrors s2diag.py (envelope = 95th percentile over +-300 px; noise = robust scatter of H/env over +-300 px),
with the envelope and noise sampled every 25 px and interpolated, and the peak taken at the pixel itself rather than
the max/min over +-3 px. A is the S2 A50 and A90 from summary.json. Not a pre-registered quantity.
"""
import sys, json, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from s2 import align_ref  # noqa

REF = {"proxima": "barnard", "gj581": "barnard", "gj317": "barnard", "l98-59": "barnard", "barnard_all": "proxima"}


def local(x, fn, step=25, w=300):
    K = len(x); c = np.arange(0, K, step); v = np.full(len(c), np.nan)
    for j, k in enumerate(c):
        s = x[max(0, k - w):k + w]; s = s[np.isfinite(s)]
        if len(s) > 20:
            v[j] = fn(s)
    g = np.isfinite(v)
    return np.interp(np.arange(K), c[g], v[g])


def main():
    O = pathlib.Path(sys.argv[1]).expanduser()
    res = {}
    for t, r in REF.items():
        zt, zr = np.load(O / t / "main.npz"), np.load(O / r / "main.npz")
        lim = json.load(open(O / t / "summary.json"))["limits"]["S2"]["Y"]
        ok = zt["W"] > 0
        H = np.where(ok, zt["H"], np.nan).astype(float)
        Hr, _ = align_ref(np.where(zr["W"] > 0, zr["H"], np.nan).astype(float), float(zt["vsys"]), float(zr["vsys"]))
        rel = H / local(H, lambda s: np.percentile(s, 95))
        noise = local(rel, lambda s: 1.4826 * np.median(np.abs(np.diff(s))) / np.sqrt(2))
        rd = 1 - Hr / local(Hr, lambda s: np.percentile(s, 95))
        m = ok & np.isfinite(rel) & np.isfinite(rd)
        w = zt["wave"]
        out = dict(ref=r, grid_um=[round(float(w.min()) / 1e4, 4), round(float(w.max()) / 1e4, 4)],
                   searched_frac=round(float(ok.mean()), 4),
                   searched_um=[round(float(w[ok].min()) / 1e4, 4), round(float(w[ok].max()) / 1e4, 4)],
                   n_tested=int(m.sum()), ref_line10_frac=round(float((rd[m] >= 0.10).mean()), 3))
        for key in ("A50", "A90"):
            A = lim[key]
            hid = (rel * (1 + A) <= 1 + 3 * noise) & (rd >= 0.10)
            out[key] = round(A, 4); out["hidden_frac_" + key] = round(float(hid[m].mean()), 3)
        res[t] = out
        print(t, json.dumps(out))
    if len(sys.argv) > 2:
        json.dump(res, open(sys.argv[2], "w"), indent=1)


if __name__ == "__main__":
    main()
