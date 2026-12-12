"""Where the orbit families of SH-R1020-007 are at the times of the deep HSC frames that hold them (SSOIS list), for whoever can
retrieve those frames: N-body positions seen from Mauna Kea (MPC code 568) of T, of M (T with e <= 0.6) and of B: centre, 1-sigma
ellipse, area holding 95%, sky rate and its spread, and how well the rate at a given place is fixed by the family (scatter of the
rate about a smooth function of position), which is what a two-exposure detection would be tested against.
usage: C7_hsc_2021.py -> work/satellite/C/C7_hsc_nights.txt, C7_hsc_nights.csv"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, "code/movers")
import clib, orbfit
from astropy.time import Time
W = "work/satellite/C"; OBJ = "SH-R1020-007"; out = open(W + "/C7_hsc_nights.txt", "w")
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
F = pd.read_csv(W + "/ssois_frames_cover.csv"); F = F[(F.tel == "Subaru/HSC") & F.deep & (F.exptime >= 150)].sort_values("mjd")
N = F.groupby(F.date.str[:10]).agg(mjd0=("mjd", "min"), mjd1=("mjd", "max"), n=("image", "size"), filt=("filt", lambda x: ",".join(sorted(set(x)))), exp=("exptime", "median"), targets=("target", lambda x: ",".join(sorted(set(x)))), images=("image", lambda x: " ".join(x))).reset_index()
T = dict(np.load("%s/%s_cloud_T.npz" % (W, OBJ))); B = dict(np.load("%s/%s_cloud_B.npz" % (W, OBJ))); t0 = float(T["t0"]); ps, vs = clib.sun_bary(np.array([t0])); eph = orbfit.Ephem(F.mjd.min() - 5, t0 + 5); rows = []
sets = {"T": (T, np.ones(len(T["e"]), bool)), "M": (T, T["e"] <= 0.6), "B": (B, np.ones(len(B["e"]), bool))}; st = {}
for tag in ("T", "B"):
    c = sets[tag][0]; rh, vh = clib.kepler(c["r"], c["v"], t0 - c["temit"]); tm = np.concatenate([[r.mjd0 - 1 / 24.0, (r.mjd0 + r.mjd1) / 2, r.mjd1 + 1 / 24.0] for r in N.itertuples()]); tt = Time(tm, format="mjd", scale="utc"); Rs, _ = orbfit.site_bary("568", tt)
    ra, dec, rho = orbfit.observe(eph, rh + ps, vh + vs, Time(t0, format="mjd", scale="utc").tdb.mjd, tt.tdb.mjd, Rs); st[tag] = (np.degrees(ra), np.degrees(dec), rho, tm)
for i, r in enumerate(N.itertuples()):
    say("\n%s, HSC %s, %d deep frames of %.0f s, %s to %s UT, fields %s" % (r.date, r.filt, r.n, r.exp, Time(r.mjd0, format="mjd").isot[11:16], Time(r.mjd1, format="mjd").isot[11:16], r.targets)); say("  images: " + r.images)
    for tag, (c, sel) in sets.items():
        ra, dec, rho, tm = st["B" if tag == "B" else "T"]; a0, a1, a2 = ra[3 * i][sel], ra[3 * i + 1][sel], ra[3 * i + 2][sel]; d0, d1, d2 = dec[3 * i][sel], dec[3 * i + 1][sel], dec[3 * i + 2][sel]; dt = (tm[3 * i + 2] - tm[3 * i]) * 24
        cd = np.cos(np.radians(np.median(d1))); rE = (a2 - a0) * cd * 3600 / dt; rN = (d2 - d0) * 3600 / dt; c0, dd0, sa, sb, pa = clib.ellipse(a1, d1); ar = clib.area95(a1, d1)
        x = (a1 - c0) * cd * 3600; y = (d1 - dd0) * 3600; A_ = np.c_[np.ones(len(x)), x, y, x * x, x * y, y * y]; sE = (rE - A_ @ np.linalg.lstsq(A_, rE, rcond=None)[0]).std(); sN = (rN - A_ @ np.linalg.lstsq(A_, rN, rcond=None)[0]).std()
        say("  %s (%5d samples): centre %.4f %+.4f; 1-sigma %.3f x %.3f deg at PA %.0f; 95%% area %.3f deg2; RA %.3f to %.3f, Dec %.3f to %.3f; rate east %.2f (%.2f to %.2f), north %.2f (%.2f to %.2f) arcsec/h; scatter of the rate at a given place %.3f east, %.3f north; distance %.1f to %.1f au" % (
            tag, sel.sum(), c0, dd0, sa, sb, pa, ar, a1.min(), a1.max(), d1.min(), d1.max(), np.median(rE), rE.min(), rE.max(), np.median(rN), rN.min(), rN.max(), sE, sN, rho[3 * i + 1][sel].min(), rho[3 * i + 1][sel].max()))
        rows.append(dict(date=r.date, family=tag, ra=c0, dec=dd0, semi_major_deg=sa, semi_minor_deg=sb, pa=pa, area95_deg2=ar, rate_E=np.median(rE), rate_N=np.median(rN), rate_scatter_E=sE, rate_scatter_N=sN))
pd.DataFrame(rows).round(5).to_csv(W + "/C7_hsc_nights.csv", index=False); out.close()
