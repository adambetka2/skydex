"""Adjudication of the single edge-straddling near-miss (2026-12-12 amendment):
52P/Harrington-Abell in exposure r0108601001004001004_0003 (f106, det7):
MPC position 0.49 arcsec outside the detector-7 s_region, while the JPL
sb_ident ephemeris (N-body, Roman as observer via xobs-hel from the exposure
header ephemeris) places it 2.14 arcsec away, inside det7. Horizons vector
ephemeris queries for 52P failed under all designation forms tried in 03
(recorded there); SBDB two-body elements from the 2016 epoch are ~19 arcmin
off over a decade and cannot adjudicate an arcsecond edge case (03b).
This script re-runs the sb_ident query (one read-only request), verifies the
position against the det7 polygon, and appends the row (at the sb_ident
position) to exact_intersections.csv if not already present. Idempotent.
Outputs: sbident_52p_check.csv (also saved in exact_intersections.csv)."""
import os, sys, math, json
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[v]="1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, requests
import cometlib as C
from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u

L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)
EXP, FILT = "r0108601001004001004_0003", "f106"
near = pd.read_csv("work/muse_comets/exact_near.csv", dtype={"prog": str})
m = near[(near.exp == EXP) & (near.filt == FILT)].iloc[0]
P(f"MPC row: ra {float(m.ra):.6f} dec {float(m.dec):.6f} min_dist {float(m.min_dist_arcsec):.3f} arcsec best_det {int(m.best_det)}")
Fp = pd.read_csv("work/muse_comets/footprints_near.csv", dtype={"prog": str})
e = Fp[(Fp.exp == EXP) & (Fp.filt == FILT)].iloc[0]
daily = C.load_daily_states(float(e.mjd_mid), float(e.mjd_mid))
t_jd = Time(float(e.mjd_mid), format="mjd", scale="utc").tdb.jd
ps, vs = C.interp_state(daily[0], daily[3], daily[4], np.array([t_jd]))
dt = float(e.mjd_mid) - float(e.eph_time)
rb = np.array([e.rx, e.ry, e.rz]) + np.array([e.vx, e.vy, e.vz]) * dt * 86400.0
Rhel = (rb - ps[0]) / C.AU_KM; Vhel = (np.array([e.vx, e.vy, e.vz]) - vs[0]) / 86400.0 / C.AU_KM
t = Time(float(e.mjd_mid), format="mjd", scale="utc")
def hms(ra):
    h = (ra % 360) / 15 + 1e-9; return "%02d-%02d-%05.2f" % (int(h), int(h*60) % 60, (h*3600) % 60)
def dms(d):
    s = "M" if d < 0 else ""; d = abs(d) + 1e-9; return s + "%02d-%02d-%04.1f" % (int(d), int(d*60) % 60, (d*3600) % 60)
cache = "work/muse_comets/sb_ident_52p.json"
if os.path.exists(cache):
    J = json.load(open(cache)); P("using cached sb_ident response (sb_ident_52p.json)")
else:
    p = {"obs-time": t.strftime("%Y-%m-%d_%H:%M:%S"), "fov-ra-center": hms(float(m.ra)),
         "fov-dec-center": dms(float(m.dec)), "fov-ra-hwidth": 1.0, "fov-dec-hwidth": 1.0,
         "two-pass": "true", "suppress-first-pass": "true", "mag-required": "false",
         "xobs-hel": ",".join("%.12E" % v for v in list(Rhel) + list(Vhel))}
    r = requests.get("https://ssd-api.jpl.nasa.gov/sb_ident.api", params=p, headers=C.UA, timeout=(30, 600))
    r.raise_for_status(); J = r.json(); json.dump(J, open(cache, "w"))
rows52 = [o for o in (J.get("data_second_pass") or []) if o[0].startswith("52P")]
if not rows52:
    raise RuntimeError("52P not returned by sb_ident")
o = rows52[0]
c = SkyCoord(o[1], o[2].replace(chr(39), " ").replace(chr(34), ""), unit=(u.hourangle, u.deg))
ra_s, dec_s = float(c.ra.deg), float(c.dec.deg)
sep = float(C.sep_deg(ra_s, dec_s, float(m.ra), float(m.dec))) * 3600
P(f"sb_ident 52P row: {o[0]} {o[1]} {o[2]} V={o[6]} -> RA {ra_s:.6f} Dec {dec_s:.6f}; MPC-sb_ident offset {sep:.2f} arcsec")
dets = Fp[(Fp.exp == EXP) & (Fp.filt == FILT)]
best, bd = np.inf, None
for d in dets.itertuples():
    pr = C.parse_sregion(d.s_region); px, py = C.tan_project(pr[:,0], pr[:,1], ra_s, dec_s)
    dist = float(C.point_poly_dist_arcsec(np.array([0.0]), np.array([0.0]), np.c_[px, py])[0])
    if dist < best: best, bd = dist, int(d.det)
P(f"sb_ident position: nearest footprint det{bd} distance {best:.3f} arcsec -> inside={best == 0}")
chk = pd.DataFrame([dict(desig="52P/Harrington-Abell", exp=EXP, filt=FILT, ra_sbident=ra_s, dec_sbident=dec_s,
                         offset_from_mpc_arcsec=sep, det_inside_sbident=bd if best == 0 else None,
                         dist_sbident_arcsec=best, inside_sbident=bool(best == 0))])
chk.to_csv("work/muse_comets/sbident_52p_check.csv", index=False)
assert best == 0, "sb_ident position is NOT inside; not appending (see summary)"
inter = pd.read_csv("work/muse_comets/exact_intersections.csv", dtype={"prog": str})
key = (inter.exp == EXP) & (inter.desig == "52P/Harrington-Abell")
if key.any():
    P("row already present in exact_intersections.csv; not duplicating")
else:
    new = m.copy()
    new["ra"], new["dec"] = ra_s, dec_s
    new["inside"] = True; new["det_inside"] = str(bd); new["best_det"] = bd; new["min_dist_arcsec"] = 0.0
    inter = pd.concat([inter, pd.DataFrame([new])], ignore_index=True)
    inter.to_csv("work/muse_comets/exact_intersections.csv", index=False)
    P(f"appended 52P row at sb_ident position; intersections now {len(inter)}")
open("work/muse_comets/sbident_52p_summary.txt", "w").write("\n".join(L) + "\n")
print("wrote sbident_52p_check.csv; exact_intersections.csv updated")
