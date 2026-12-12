"""Diagnostic (not a pre-registered rule; see PREREG-techno D8): what an S2 survivor looks like in the stacks.

usage: s2diag.py TARGET_OUT REF_OUT -> TARGET_OUT/s2diag.json

For each S2 candidate that passed rules 2-6 ('pass16' in vet.json):
  t_rel  = target stack H at the peak / local upper envelope of H (95th pct over +-300 px)
  r_depth = 1 - aligned reference stack at the peak / its local upper envelope
Classes:
  supra-continuum          t_rel > 1 + 3*noise  (an emission line rising above the target's own continuum)
  ref-absorption-mismatch  not supra-continuum and r_depth >= 0.10 (the reference has a line the target lacks
                           or has weaker; S2 is a difference of stacks, so this reads as a positive residual)
  other                    neither
"""
import sys, json, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from core import HALF  # noqa
from s2 import align_ref


def env(x, k, w=300):
    s = x[max(0, k - w):k + w]
    s = s[np.isfinite(s)]
    return np.percentile(s, 95) if len(s) > 20 else np.nan


def main():
    to, ro = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    zt, zr = np.load(to / "main.npz"), np.load(ro / "main.npz")
    H = np.where(zt["W"] > 0, zt["H"], np.nan).astype(float)
    Hr0 = np.where(zr["W"] > 0, zr["H"], np.nan).astype(float)
    Hr, s = align_ref(Hr0, float(zt["vsys"]), float(zr["vsys"]))
    V = json.load(open(to / "vet.json"))
    out = []
    for c in V["cands"]:
        if c["ch"] != "S2" or c["fail"] != "pass16":
            continue
        k = c["k"]
        et, er = env(H, k), env(Hr, k)
        tp = np.nanmax(H[k - 3:k + 4]); rp = np.nanmin(Hr[k - 3:k + 4])
        loc = H[max(0, k - 300):k + 300] / et
        noise = 1.4826 * np.nanmedian(np.abs(np.diff(loc[np.isfinite(loc)]))) / np.sqrt(2)
        t_rel = float(tp / et); r_depth = float(1 - rp / er)
        cls = "supra-continuum" if t_rel > 1 + 3 * noise else ("ref-absorption-mismatch" if r_depth >= 0.10 else "other")
        out.append(dict(k=k, lam_bary=float(zt["wave"][k]), S=c["S"], t_rel=t_rel, noise=float(noise), r_depth=r_depth, cls=cls))
    json.dump(out, open(to / "s2diag.json", "w"), indent=1)
    from collections import Counter
    print("S2 survivors", len(out), dict(Counter(o["cls"] for o in out)))
    for o in out:
        print(f"{o['lam_bary']:.3f} S {o['S']:.1f} t_rel {o['t_rel']:.3f} (noise {o['noise']:.3f}) r_depth {o['r_depth']:.2f} {o['cls']}")


if __name__ == "__main__":
    main()
