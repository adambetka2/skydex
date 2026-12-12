"""Recompute each candidate's statistics and BOTH controls from lightcurves.csv (numpy + pandas only).
Run from the repository root:  python3 findings/code/roman-1054-bulge-ir-variables/recompute.py

Controls:
  point shuffle - every exposure shuffled independently (too easy: breaks the visit-group structure)
  group shuffle - the 10 visit groups (5,5,5,5,5,2,2,2,2,2 exposures) permuted as blocks; this is the control
                  the claim rests on. Cut ETA_CUT = 0.390 gives <= 1.0 false positive per permutation over the
                  15,781 field stars (see the draft's Evidence section).
"""
import pathlib
import numpy as np
import pandas as pd

here = pathlib.Path(__file__).parent
lc = pd.read_csv(here / "lightcurves.csv").sort_values(["star", "mjd_mid"])
rng = np.random.default_rng(42)
ETA_CUT = 0.390


def eta(m):
    return np.mean(np.diff(m) ** 2) / np.var(m)


rows = []
for star, s in lc.groupby("star"):
    m = s.mag_cal.to_numpy()
    grp = np.concatenate([[0], np.cumsum(np.diff(s.mjd_mid.to_numpy()) * 86400 > 600)])
    blocks = [m[grp == g] for g in np.unique(grp)]
    gshuf = [eta(np.concatenate([blocks[i] for i in rng.permutation(len(blocks))])) for _ in range(1000)]
    pshuf = [eta(rng.permutation(m)) for _ in range(1000)]
    rows.append(dict(star=star, n=len(m), groups=len(blocks), p2p_5_95=np.percentile(m, 95) - np.percentile(m, 5),
                     eta=eta(m), frac_group_shuffles_below=np.mean(np.array(gshuf) < eta(m)),
                     frac_point_shuffles_below=np.mean(np.array(pshuf) < eta(m))))
out = pd.DataFrame(rows)
print(out.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
print(f"\nAll rows have eta < {ETA_CUT}: {bool((out.eta < ETA_CUT).all())}")
