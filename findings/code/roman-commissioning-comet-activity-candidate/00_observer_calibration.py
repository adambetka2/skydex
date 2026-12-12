"""Observer sanity calibration (RULES R1/R2): Roman barycentric state from cached
visit-index headers (meta.ephemeris) vs the screen approximation
Earth + 0.0100 au anti-sunward (Horizons daily Earth/Sun, interpolated).
Also: geocentric-vs-Roman angular offset for a fiducial comet distance, and the
intra-visit pointing excursion bound E_seg from per-program exposure indexes.
Short/output: work/muse_comets/observer_calibration.txt (+ .csv of offsets).
No comet is measured here."""
import os, sys
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[v]="1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import cometlib as C
from astropy.time import Time

L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)

V = pd.read_csv("work/transients/followup/third/roman_visit_index.csv", dtype={"prog": str})
V = V[(V.error.fillna("") == "") & V.ra_ref.notna()].copy().reset_index(drop=True)
P(f"visit-index headers usable: {len(V)}; programs {V.prog.nunique()}; visits {V.visit.nunique()}; "
  f"mjd_mid {V.mjd_mid.min():.3f}..{V.mjd_mid.max():.3f} ({Time(V.mjd_mid.min(),format='mjd').iso} .. {Time(V.mjd_mid.max(),format='mjd').iso})")
daily = C.load_daily_states(V.mjd_mid.min(), V.mjd_mid.max())
# ephemeris epoch of each header is a TDB-ish MJD; convert mjd_mid(UTC)->TDB JD for Earth interp
t_eph_tdb_jd = Time(V.eph_time.values, format="mjd", scale="utc").tdb.jd
jds, pe, ve, ps, vs = daily
pos_e_km, _ = C.interp_state(jds, pe, ve, t_eph_tdb_jd)
pos_s_km, _ = C.interp_state(jds, ps, vs, t_eph_tdb_jd)
roman_km = V[["rx","ry","rz"]].values
earth_km = pos_e_km
d_es = earth_km - pos_s_km; u = d_es / np.linalg.norm(d_es, axis=1, keepdims=True)
screen_km = earth_km + 0.0100 * C.AU_KM * u
off_screen_au = np.linalg.norm(roman_km - screen_km, axis=1) / C.AU_KM
off_earth_au = np.linalg.norm(roman_km - earth_km, axis=1) / C.AU_KM
# angle between (Roman-Earth) and anti-sun direction
re_vec = roman_km - earth_km
cosang = (re_vec * -u).sum(1) / np.maximum(np.linalg.norm(re_vec, axis=1), 1e-9) * -1  # placeholder recomputed below
cosang = (re_vec * u).sum(1) / np.maximum(np.linalg.norm(re_vec, axis=1), 1e-9)
P(f"Roman(header ephemeris) minus Earth(Horizons interp): |offset| au median {np.median(off_earth_au):.5f} "
  f"p5 {np.percentile(off_earth_au,5):.5f} p95 {np.percentile(off_earth_au,95):.5f} max {off_earth_au.max():.5f}")
P(f"cos(angle(Roman-Earth, Earth-Sun anti-sunward dir)): median {np.median(cosang):.3f} p5 {np.percentile(cosang,5):.3f} p95 {np.percentile(cosang,95):.3f}")
for name, arr in (("Roman-screen", off_screen_au),):
    P(f"{name} offset (au): median {np.median(arr):.6f} p90 {np.percentile(arr,90):.6f} p99 {np.percentile(arr,99):.6f} max {arr.max():.6f}")
allow = float(np.ceil(arr.max() * 1000) / 1000 + 0.002)
P(f"RECOMMENDED parallax allowance for RULES R2: max offset {arr.max():.6f} au -> allowance {allow:.3f} au "
  f"(max + 0.002 buffer, rounded up to 0.001). Frozen value was 0.006 au.")
# parallax angle for fiducial deltas: geocentre vs Roman (control only) and screen error
for delta in (0.2, 0.5, 1.0, 2.0, 4.0):
    P(f" delta={delta:.1f} au: screen-error angle max {np.degrees(allow/delta):.3f} deg; "
      f"Roman-vs-geocentre angle ~{np.degrees(np.median(off_earth_au)/delta):.3f} deg (median offset)")
out = pd.DataFrame(dict(prog=V.prog, visit=V.visit, exp=V.exp, filt=V.filt, mjd_mid=V.mjd_mid,
                        off_roman_minus_earth_au=off_earth_au, off_roman_minus_screen_au=off_screen_au,
                        cosang_antisun=cosang))
out.to_csv("work/muse_comets/observer_offsets.csv", index=False)

# intra-visit excursion bound from full per-program exposure indexes
import glob
rows = []
for f in sorted(glob.glob("data/index/exposures_*.csv")):
    prog = f.split("_")[-1].replace(".csv", "")
    d = pd.read_csv(f)
    if "exp" not in d or "ra_ref" not in d: continue
    d["prog"] = prog; d["visit"] = d.exp.str[:20]
    rows.append(d[["prog","visit","exp","ra_ref","dec_ref"]])
E = pd.concat(rows, ignore_index=True); nvis = 0; es = []; en = []
for (prog, vis), g in E.groupby(["prog","visit"]):
    g = g.sort_values("exp")
    if len(g) < 2: continue
    nvis += 1
    ra0, dec0 = g.ra_ref.iloc[0], g.dec_ref.iloc[0]
    xi, eta = C.tan_project(g.ra_ref.values, g.dec_ref.values, ra0, dec0)
    a = np.array([xi[0], eta[0]]); b = np.array([xi[-1], eta[-1]])
    for k in range(1, len(g)-1):
        es.append(C.point_segment_dist(xi[k], eta[k], a, b) / 3600.0)
        en.append(min(np.hypot(xi[k]-a[0], eta[k]-a[1]), np.hypot(xi[k]-b[0], eta[k]-b[1])) / 3600.0)
es = np.array(es); en = np.array(en)
P(f"exposure indexes used: {E.prog.nunique()} programs, {len(E)} exposures, {nvis} visits with >=2 exposures; "
  f"intermediate exposures tested: {len(es)}")
if len(es):
    P(f"intermediate-pointing distance to first-last segment (deg): median {np.median(es):.3f} p99 {np.percentile(es,99):.3f} max {es.max():.3f}")
    P(f"intermediate-pointing distance to NEAREST endpoint (deg): median {np.median(en):.3f} p99 {np.percentile(en,99):.3f} max {en.max():.3f}")
    P(f"RECOMMENDED E_bound (to segment) = max {es.max():.3f} deg; (to nearest endpoint, more conservative) max {en.max():.3f} deg")
open("work/muse_comets/observer_calibration.txt", "w").write("\n".join(L) + "\n")
print("wrote work/muse_comets/observer_calibration.txt and observer_offsets.csv")
