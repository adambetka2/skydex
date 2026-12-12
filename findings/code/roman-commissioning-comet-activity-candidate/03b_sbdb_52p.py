"""SBDB-element cross-check for the one near-miss that straddles a footprint edge:
52P/Harrington-Abell, MPC position 0.49 arcsec outside detector 7 in exposure
r0108601001004001004_0003 (f106, program 1086). Horizons ephemeris queries for
52P failed under all designation forms tried (recorded in 03); JPL SBDB does
list the comet. This script propagates the SBDB Keplerian elements (epoch mean
anomaly) with the same universal-Kepler code to the exposure emission epoch,
seen from Roman (header ephemeris), and tests the SBDB position against the
detector-7 s_region. Also checks the other 52P near exposures within 0.2 deg.
Output: sbdb_52p_check.csv / sbdb_52p_summary.txt. Read-only SBDB query."""
import os, sys, math, json
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[v]="1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, requests
import cometlib as C
from astropy.time import Time

L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)

r = requests.get("https://ssd-api.jpl.nasa.gov/sbdb.api", params=dict(sstr="52P", **{"full-prec": "true"}), headers=C.UA, timeout=120)
r.raise_for_status(); J = r.json()
open("work/muse_comets/sbdb_52P.json", "w").write(json.dumps(J)[:200000])
els = {e["name"]: float(e["value"]) for e in J["orbit"]["elements"]}
epoch_jd = float(J["orbit"]["epoch"])
P(f"SBDB 52P fullname={J['object'].get('fullname')} epoch JD {epoch_jd} elements {els}")
a, e, inc, Om, om, M0 = els["a"], els["e"], els["i"], els["om"], els["w"], els["ma"]
# state at epoch from classical elements
M = math.radians(M0); E = M
for _ in range(60):
    E = E - (E - e*math.sin(E) - M)/ (1 - e*math.cos(E))
nu = 2*math.atan2(math.sqrt(1+e)*math.sin(E/2), math.sqrt(1-e)*math.cos(E/2))
pr = a*(1-e*e); rr = pr/(1+e*math.cos(nu))
r_pf = np.array([rr*math.cos(nu), rr*math.sin(nu), 0.0])
v_pf = np.array([-math.sin(nu), e+math.cos(nu), 0.0]) * math.sqrt(C.MU/pr)
R = C.rot_Omega_i_omega(Om, inc, om)
r0 = C.ecl_to_eq(R @ r_pf); v0 = C.ecl_to_eq(R @ v_pf)
t_epoch_mjd_tdb = epoch_jd - 2400000.5
q_sbdb = a*(1-e)
P(f"SBDB perihelion q={q_sbdb:.5f} au (MPC CometEls row for 0052P checked in text)")

near = pd.read_csv("work/muse_comets/exact_near.csv", dtype={"prog": str})
sub = near[(near.desig.str.startswith("52P")) & (near.min_dist_arcsec < 720)].copy()
Fp = pd.read_csv("work/muse_comets/footprints_near.csv", dtype={"prog": str})
Fp = Fp[Fp.error.fillna("") == ""]
daily = C.load_daily_states(sub.mjd_mid.min(), sub.mjd_mid.max())
rows = []
for row in sub.itertuples():
    dets = Fp[(Fp.exp == row.exp) & (Fp.filt == row.filt)]
    e_row = dets.iloc[0]
    t_jd = Time(e_row.mjd_mid, format="mjd", scale="utc").tdb.jd
    dt = e_row.mjd_mid - e_row.eph_time
    rb = np.array([e_row.rx, e_row.ry, e_row.rz]) + np.array([e_row.vx, e_row.vy, e_row.vz]) * dt * 86400.0
    vb = np.array([e_row.vx, e_row.vy, e_row.vz])
    ps, vs = C.interp_state(daily[0], daily[3], daily[4], np.array([t_jd]))
    R_hel = (rb - ps[0]) / C.AU_KM
    t_obs = Time(e_row.mjd_mid, format="mjd", scale="utc").tdb.mjd
    lt = row.delta_au / C.CLIGHT
    for _ in range(3):
        rem, vem = C.kepler(r0[None, :], v0[None, :], np.array([(t_obs - lt) - t_epoch_mjd_tdb]))
        lt = np.linalg.norm(rem[0] - R_hel) / C.CLIGHT
    u = rem[0] - R_hel; u = u/np.linalg.norm(u)
    ra_s = math.degrees(math.atan2(u[1], u[0])) % 360; dec_s = math.degrees(math.asin(u[2]))
    sep = float(C.sep_deg(ra_s, dec_s, row.ra, row.dec)) * 3600
    best_det, best_dist = None, np.inf
    for d in dets.itertuples():
        poly_rd = C.parse_sregion(d.s_region)
        px, py = C.tan_project(poly_rd[:,0], poly_rd[:,1], ra_s, dec_s)
        dist = float(C.point_poly_dist_arcsec(np.array([0.0]), np.array([0.0]), np.c_[px, py])[0])
        if dist < best_dist: best_dist, best_det = dist, int(d.det)
    rows.append(dict(exp=row.exp, filt=row.filt, det_best_sbdb=best_det, dist_sbdb_arcsec=best_dist,
                     inside_sbdb=bool(best_dist == 0), ra_sbdb=ra_s, dec_sbdb=dec_s,
                     ra_mpc=float(row.ra), dec_mpc=float(row.dec), sep_mpc_minus_sbdb_arcsec=sep,
                     min_dist_mpc_arcsec=float(row.min_dist_arcsec), m_pred=float(row.m_pred)))
    P(f"{row.exp} {row.filt}: MPC-SBDB offset {sep:.2f} arcsec; SBDB position distance to nearest footprint {best_dist:.2f} arcsec (det {best_det}); inside(SBDB)={best_dist==0}")
O = pd.DataFrame(rows); O.to_csv("work/muse_comets/sbdb_52p_check.csv", index=False)
open("work/muse_comets/sbdb_52p_summary.txt", "w").write("\n".join(L) + "\n")
print("wrote sbdb_52p_check.csv")
