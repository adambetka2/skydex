"""Horizons independent check (RULES R1) for every exact intersection and every
near approach within 0.2 deg outside a footprint.
Method: Horizons VECTORS, comet relative to Sun (CENTER '10'), ICRF, km-s, at the
light-time emission epoch (iterated with the MPC delta), sequential queries with a
generic User-Agent. Roman heliocentric state from the exposure wcs ephemeris record
(cached footprints_near.csv; Sun barycentric from Horizons daily cache in cometlib).
Outputs: horizons_check.csv, horizons_summary.txt, raw responses in horizons_raw/.
Also records the labelled geocentre control offset (Roman vs Earth centre) per row."""
import os, sys, math, json
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[v]="1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, requests
import cometlib as C
from astropy.time import Time

B = "https://ssd.jpl.nasa.gov/api/horizons.api"
os.makedirs("work/muse_comets/horizons_raw", exist_ok=True)
L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)

near = pd.read_csv("work/muse_comets/exact_near.csv", dtype={"prog": str})
targets = near[(near.inside) | (near.min_dist_arcsec < 0.2 * 3600)].copy()
P(f"exact intersections: {int(near.inside.sum()) if len(near) else 0}; Horizons targets (inside or <0.2deg outside): {len(targets)}")
Fp = pd.read_csv("work/muse_comets/footprints_near.csv", dtype={"prog": str})
Fp = Fp[Fp.error.fillna("") == ""]
daily = C.load_daily_states(near.mjd_mid.min(), near.mjd_mid.max()) if len(near) else None

def roman_helio(e_row):
    t_jd = Time(e_row.mjd_mid, format="mjd", scale="utc").tdb.jd
    dt = e_row.mjd_mid - e_row.eph_time
    rb = np.array([e_row.rx, e_row.ry, e_row.rz]) + np.array([e_row.vx, e_row.vy, e_row.vz]) * dt * 86400.0
    vb = np.array([e_row.vx, e_row.vy, e_row.vz])
    ps, vs = C.interp_state(daily[0], daily[3], daily[4], np.array([t_jd]))
    pe, _ = C.interp_state(daily[0], daily[1], daily[2], np.array([t_jd]))
    return (rb - ps[0]) / C.AU_KM, (vb - vs[0]) / 86400.0 / C.AU_KM, (pe[0] - ps[0]) / C.AU_KM

def horizons_helio_state(desig, t_tdb_mjd):
    """comet heliocentric equatorial state (au, au/d) at TDB MJD t from Horizons Sun-centred vectors."""
    jd = t_tdb_mjd + 2400000.5
    cache = f"work/muse_comets/horizons_raw/{desig.replace('/','_').replace(' ','_')}_{t_tdb_mjd:.5f}.txt"
    s = open(cache).read() if os.path.exists(cache) else ""
    if "$$SOE" not in s:   # cache miss or a cached failure response: (re)query with designation fallbacks
        base = desig.split(" (")[0].strip()
        cands = []
        for cand in (base, base.split("/")[0], base.split("-")[0]):
            if cand and cand not in cands: cands.append(cand)
        s = ""
        for cand in cands:
            r = requests.get(B, params=dict(format="text", COMMAND=f"'{cand};'", OBJ_DATA="NO", MAKE_EPHEM="YES",
                                            EPHEM_TYPE="VECTORS", CENTER="'500@10'", TLIST=f"'{jd:.6f}'",
                                            REF_PLANE="FRAME", REF_SYSTEM="ICRF", VEC_TABLE="2",
                                            OUT_UNITS="KM-S", CSV_FORMAT="YES"), headers=C.UA, timeout=300)
            s = r.text
            if "$$SOE" in s:
                break
        open(cache, "w").write(s)
        if "$$SOE" not in s:
            raise RuntimeError("Horizons no SOE for candidates %s: %s" % (cands, s[:300]))
    block = s[s.index("$$SOE") + 5:s.index("$$EOE")].strip().splitlines()
    p = [x.strip() for x in block[0].split(",")]
    vals = [float(x) for x in p[2:8]]
    return np.array(vals[:3]) / C.AU_KM, np.array(vals[3:]) / 86400.0 / C.AU_KM

rows = []
for r in targets.itertuples():
    e_rows = Fp[(Fp.exp == r.exp) & (Fp.filt == r.filt)]
    if not len(e_rows): 
        P(f"{r.desig} {r.exp}: no footprint row, skipped"); continue
    e = e_rows.iloc[0]
    R_hel, V_hel, Earth_hel = roman_helio(e)
    t_obs_tdb = Time(r.mjd_mid, format="mjd", scale="utc").tdb.mjd
    # iterate emission time
    lt = r.delta_au / C.CLIGHT
    rh = vh = None
    try:
        for _ in range(3):
            rh, vh = horizons_helio_state(r.desig, t_obs_tdb - lt)
            lt = np.linalg.norm(rh - R_hel) / C.CLIGHT
    except Exception as ex_:
        rows.append(dict(desig=r.desig, exp=r.exp, filt=r.filt, prog=str(r.prog), mjd_mid=r.mjd_mid,
                         ra_mpc=r.ra, dec_mpc=r.dec, ra_horizons=np.nan, dec_horizons=np.nan,
                         sep_mpc_minus_horizons_arcsec=np.nan, sep_roman_minus_geocentre_arcsec=np.nan,
                         inside_mpc=bool(r.inside), delta_au=np.nan, r_au=np.nan,
                         m_preset=float(r.m_pred) if pd.notna(r.m_pred) else np.nan))
        P(f"{r.desig} {r.exp} {r.filt}: HORIZONS FAILED ({ex_!r:.200}); recorded as failed row, MPC position retained")
        continue
    # apparent direction from Roman and from geocentre (control)
    def radec(Robs):
        u = (rh - Robs); u = u / np.linalg.norm(u)
        return math.degrees(math.atan2(u[1], u[0])) % 360, math.degrees(math.asin(u[2]))
    ra_h, dec_h = radec(R_hel)
    ra_g, dec_g = radec(Earth_hel)
    sep_h = float(C.sep_deg(ra_h, dec_h, r.ra, r.dec)) * 3600
    sep_geo_roman = float(C.sep_deg(ra_h, dec_h, ra_g, dec_g)) * 3600
    rows.append(dict(desig=r.desig, exp=r.exp, filt=r.filt, prog=str(r.prog), mjd_mid=r.mjd_mid,
                     ra_mpc=r.ra, dec_mpc=r.dec, ra_horizons=ra_h, dec_horizons=dec_h,
                     sep_mpc_minus_horizons_arcsec=sep_h,
                     sep_roman_minus_geocentre_arcsec=sep_geo_roman,
                     inside_mpc=bool(r.inside), delta_au=float(np.linalg.norm(rh - R_hel)),
                     r_au=float(np.linalg.norm(rh)), m_preset=float(r.m_pred) if pd.notna(r.m_pred) else np.nan))
    P(f"{r.desig} {r.exp} {r.filt}: MPC-Horizons offset {sep_h:.2f} arcsec; Roman-geocentre control {sep_geo_roman:.1f} arcsec; inside(MPC)={bool(r.inside)}")
O = pd.DataFrame(rows)
O.to_csv("work/muse_comets/horizons_check.csv", index=False)
if len(O):
    P(f"Horizons check done: {len(O)} rows; MPC-Horizons offset arcsec median {O.sep_mpc_minus_horizons_arcsec.median():.2f} max {O.sep_mpc_minus_horizons_arcsec.max():.2f}; "
      f"Roman-vs-geocentre control arcsec median {O.sep_roman_minus_geocentre_arcsec.median():.1f} max {O.sep_roman_minus_geocentre_arcsec.max():.1f} (control only, never used for matching)")
open("work/muse_comets/horizons_summary.txt", "w").write("\n".join(L) + "\n")
print("wrote horizons_check.csv / horizons_summary.txt")
