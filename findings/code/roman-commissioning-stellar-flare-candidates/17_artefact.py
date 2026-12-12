#!/usr/bin/env python
"""The cosmic-ray example: pixel values through the event of the real-mode survivor M13 wfi10 (date 1) star 2343.

Reads the cutouts stored by 07_pixvet.py, fetches the few exposures inside the event window that the pixel test
did not use (the buffer around the fitted peak), and writes, for the detector pixel whose value rises most in an event
exposure and for the neighbour that rises most with it, the value in every exposure with the data-quality word, next to
the value of the detector pixel that is the star's brightest before the event.
Output: work/flare/final/artefact_<name>.csv

Usage: 17_artefact.py [ds det date sid]
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import pix as P

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
ds, det, date, sid = (sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else ("m13", "wfi10", 1, 2343)
name = f"{ds}_{det}_d{date}_{sid}"
z = np.load(os.path.join(ROOT, "work", "flare", "vet", f"pix_{name}.npz"), allow_pickle=True)
kind0 = {int(e): str(k) for e, k in zip(z["exps"], z["kind"])}
st = pd.read_parquet(os.path.join(ROOT, "work", "flare", "search", ds, f"{det}_d{date}_stars.parquet"))
row = int(st.index[st.sid == sid][0]) if "sid" in st else sid
X, Y, ref, inf = P.positions(ds, det, date, [row])
lo, hi = int(min(kind0)), int(max(kind0))
exps = np.arange(lo, hi + 1)
data, dq, px, py, errs = P.fetch(ds, det, inf, exps, X, Y, half=20, nthreads=4)
data, dq = data[0].astype(float), dq[0]
xc = np.round(X[0, exps]).astype(int); yc = np.round(Y[0, exps]).astype(int)          # detector pixel at the cutout centre
kind = np.array([kind0.get(int(e), "not used by the pixel test") for e in exps])
ok = np.array([e == "" for e in errs])


def at(k, xd, yd):
    """Value and DQ of detector pixel (xd, yd) in exposure k."""
    i, j = yd - (yc[k] - 20), xd - (xc[k] - 20)
    return (float(data[k, i, j]), int(dq[k, i, j])) if ok[k] and 0 <= i < 41 and 0 <= j < 41 else (np.nan, -1)


pre = np.where((kind == "pre") & ok)[0]; ev = np.where((kind != "pre") & (kind != "post") & ok)[0]
# detector-pixel grid of 9 x 9 around the star: median before the event, largest rise in any exposure of the window
x0d, y0d = int(np.median(xc)), int(np.median(yc))
best = None; star = None
for dy in range(-4, 5):
    for dx in range(-4, 5):
        v = np.array([at(k, x0d + dx, y0d + dy)[0] for k in range(len(exps))])
        m = np.nanmedian(v[pre]); r = np.nanmax(v[ev] - m)
        if best is None or r > best[0]: best = (r, x0d + dx, y0d + dy, m)
        if abs(dx) <= 2 and abs(dy) <= 2 and (star is None or m > star[0]): star = (m, x0d + dx, y0d + dy)
_, xh, yh, mh = best
khit = int(np.nanargmax([at(k, xh, yh)[0] - mh if k in ev else -np.inf for k in range(len(exps))]))
nb = [(xh + dx, yh + dy) for dy in (-1, 0, 1) for dx in (-1, 0, 1) if (dx or dy)]
xn, yn = max(nb, key=lambda p: at(khit, p[0], p[1])[0] - np.nanmedian([at(k, p[0], p[1])[0] for k in pre]))
_, xs, ys = star
rows = []
for k, e in enumerate(exps):
    h, hq = at(k, xh, yh); n, nq = at(k, xn, yn); s, sq = at(k, xs, ys)
    rows.append(dict(exposure=int(e), exposure_id=str(inf.exp.values[e]), kind=kind[k], mjd_mid=float(inf.mjd_mid.values[e]),
                     hit_pixel=h, hit_pixel_dq=hq, neighbour_pixel=n, neighbour_pixel_dq=nq, star_peak_pixel=s, star_peak_pixel_dq=sq,
                     star_x_minus_hit_x=float(X[0, e] - xh), star_y_minus_hit_y=float(Y[0, e] - yh)))
o = pd.DataFrame(rows)
out = os.path.join(ROOT, "work", "flare", "final", f"artefact_{name}.csv")
dist = float(np.hypot(np.median(X[0, exps]) - xh, np.median(Y[0, exps]) - yh))
with open(out, "w") as f:
    f.write(f"# {name}: values of three detector pixels (nJy per pixel, calibrated L2 exposures) through the event; DQ bit 4 is the jump flag\n")
    f.write(f"# hit pixel: detector (x,y)=({xh},{yh}), {dist:.2f} pixels from the star's predicted position; neighbour (x,y)=({xn},{yn}); star's brightest pixel (x,y)=({xs},{ys})\n")
    f.write(f"# median before the event: hit pixel {mh:.1f}, neighbour {np.nanmedian([at(k, xn, yn)[0] for k in pre]):.1f}, star's brightest pixel {star[0]:.1f}\n")
    f.write(f"# exposures that could not be fetched: {int((~ok).sum())}\n")
    o.round({"mjd_mid": 5, "hit_pixel": 1, "neighbour_pixel": 1, "star_peak_pixel": 1, "star_x_minus_hit_x": 2, "star_y_minus_hit_y": 2}).to_csv(f, index=False)
print(open(out).read())
