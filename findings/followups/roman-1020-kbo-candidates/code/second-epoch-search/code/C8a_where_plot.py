"""Chart for the second-epoch-search follow-up: where the orbit families of SH-R1020-007 are on 2021-02-17 (the night of the six
deep HSC exposures), seen from Mauna Kea, and which of the test orbits sent to the CADC image search fall on those exposures.
Families: 3000 samples each of T and B from the ranging clouds, N-body (orbfit) to the middle of the HSC sequence; M is T with
e <= 0.6. The HSC marks are the positions the search service returned for its hits (its footprints are bounding boxes).
usage: C8a_where_plot.py -> work/satellite/C/where_to_look_2021-02-17.webp (and .csv with the plotted points)"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, "code/movers")
import clib, orbfit
from astropy.time import Time
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
W = "work/satellite/C"; OBJ = "SH-R1020-007"; NS = 3000; rng = np.random.default_rng(20261214)
IMG = {"hsc02091": ["HSCA25382200", "HSCA25386400"], "hsc02121": ["HSCA25382600", "HSCA25386800"], "hsc02152": ["HSCA25383000", "HSCA25387200"]}
F = pd.read_csv(W + "/frames_ssois_mc.csv"); F = F[F["Image"].isin(sum(IMG.values(), []))]; tmid = (F.MJD.min() + F.MJD.max()) / 2 + 240 / 2 / 86400.0
pts = {}
for tag in ("T", "B"):
    c = dict(np.load("%s/%s_cloud_%s.npz" % (W, OBJ, tag))); t0 = float(c["t0"]); k = rng.choice(len(c["e"]), NS, replace=False); ps, vs = clib.sun_bary(np.array([t0]))
    rh, vh = clib.kepler(c["r"][k], c["v"][k], t0 - c["temit"][k]); eph = orbfit.Ephem(tmid - 5, t0 + 5); tt = Time([tmid], format="mjd", scale="utc"); Rs, _ = orbfit.site_bary("568", tt)
    ra, dec, rho = orbfit.observe(eph, rh + ps, vh + vs, Time(t0, format="mjd", scale="utc").tdb.mjd, tt.tdb.mjd, Rs); pts[tag] = (np.degrees(ra[0]), np.degrees(dec[0]), c["e"][k])
INK = "#1f1f1f"; SUB = "#6b6b6b"; C_T = "#b9b9b9"; C_M = "#257de0"; C_B = "#f47230"   # neutral context, then categorical slots 1 and 2 of the reference palette
fig, ax = plt.subplots(figsize=(10.24, 5.12), dpi=100); fig.patch.set_facecolor("white")
ra, dec, e = pts["T"]; m = e <= 0.6
ax.plot(ra[~m], dec[~m], ".", ms=2.5, color=C_T, label="T, e > 0.6 (%d of %d samples)" % ((~m).sum(), NS), zorder=1)
ax.plot(ra[m], dec[m], ".", ms=4, color=C_M, label="M: T with e <= 0.6", zorder=2)
rb, db, eb = pts["B"]; ax.plot(rb, db, ".", ms=2.5, color=C_B, alpha=0.6, label="B: e <= 0.3", zorder=3)
for (name, ims), mk in zip(IMG.items(), ("s", "^", "o")):
    g = F[F["Image"].isin(ims)].drop_duplicates(["set", "k"]); ax.plot(g.Object_RA, g.Object_Dec, mk, ms=8, mfc="none", mec=INK, mew=1.1, ls="none", label="test orbits on HSC field %s (%d)" % (name, len(g)), zorder=4)
ax.set_xlim(151.2, 145.8); ax.set_ylim(11.3, 13.7); ax.set_aspect(1 / np.cos(np.radians(12.5)))
ax.set_xlabel("right ascension (deg, J2000)", color=INK); ax.set_ylabel("declination (deg)", color=INK); ax.tick_params(colors=SUB, labelsize=9)
for s in ax.spines.values(): s.set_color("#d0d0d0")
ax.grid(color="#ececec", lw=0.6); ax.set_axisbelow(True)
ax.set_title("SH-R1020-007: orbit families on 2021-02-17 07:40 UT (Mauna Kea), and the six deep HSC exposures", fontsize=10.5, color=INK, loc="left")
ax.annotate("B centre 148.09 +12.58\nmoving 2.91 W, 1.07 N arcsec/h", xy=(148.09, 12.58), xytext=(147.9, 13.4), fontsize=9, color=INK, arrowprops=dict(arrowstyle="-", color=SUB, lw=0.8))
ax.annotate("T continues east to RA 155\n(nearer, more eccentric orbits)", xy=(151.0, 11.52), xytext=(149.6, 11.45), fontsize=9, color=SUB, arrowprops=dict(arrowstyle="-", color=SUB, lw=0.8))
leg = ax.legend(loc="upper left", fontsize=8.5, frameon=True, framealpha=0.95, edgecolor="#d0d0d0", markerscale=0.8); [t.set_color(INK) for t in leg.get_texts()]
fig.tight_layout(); fig.savefig(W + "/where_to_look_2021-02-17.png", dpi=100); plt.close(fig)
im = Image.open(W + "/where_to_look_2021-02-17.png").convert("RGB"); im.save(W + "/where_to_look_2021-02-17.webp", "WEBP", quality=82, method=6); os.remove(W + "/where_to_look_2021-02-17.png")
rows = [dict(kind="T", ra=a, dec=d, e=x) for a, d, x in zip(*pts["T"])] + [dict(kind="B", ra=a, dec=d, e=x) for a, d, x in zip(*pts["B"])]
pd.DataFrame(rows).round(5).to_csv(W + "/where_to_look_2021-02-17.csv", index=False)
print("mid time MJD %.5f; M share of the T samples %.3f; image size" % (tmid, m.mean()), im.size, os.path.getsize(W + "/where_to_look_2021-02-17.webp"), "bytes")
for name, ims in IMG.items():
    g = F[F["Image"].isin(ims)]; print(name, {i: int((g["Image"] == i).sum()) for i in ims}, "RA %.2f-%.2f Dec %.2f-%.2f" % (g.Object_RA.min(), g.Object_RA.max(), g.Object_Dec.min(), g.Object_Dec.max()))
