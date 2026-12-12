"""Stage-2 exact footprint test (RULES R2): for each screen-flagged comet-visit,
stream every detector _wcs.asdf of that visit (cached to footprints_near.csv),
take Roman's own ephemeris state per exposure, recompute the light-time-corrected
comet position at mid-exposure and test point-in-s_region per detector.
Outputs: exact_intersections.csv (inside any detector), exact_near.csv (all
flagged pairs with min distance to a footprint), footprints_near.csv (cache),
exact_summary.txt."""
import os, sys, io, re, math
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[v]="1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, requests
import cometlib as C
import asdf
from astropy.time import Time
from concurrent.futures import ThreadPoolExecutor

B = "https://stpubdata.s3.amazonaws.com/"
L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)

flags = pd.read_csv("work/muse_comets/screen_flags.csv", dtype={"prog": str})
df, comets = C.parse_cometels("work/muse_comets/CometEls_20261211.txt")
comet_by_idx = {i: c for i, c in enumerate(comets)}
P(f"screen-flagged pairs in: {len(flags)}; distinct visits {flags.visit.nunique() if len(flags) else 0}; "
  f"distinct comets {flags.desig.nunique() if len(flags) else 0}")
if not len(flags):
    open("work/muse_comets/exact_summary.txt", "w").write("\n".join(L) + "\nNO FLAGS\n")
    pd.DataFrame(columns=["desig","prog","visit","exp","filt","det","inside"]).to_csv("work/muse_comets/exact_intersections.csv", index=False)
    pd.DataFrame(columns=["desig","prog","visit","exp","filt","min_dist_arcsec"]).to_csv("work/muse_comets/exact_near.csv", index=False)
    print("no flags: wrote empty exact tables"); sys.exit(0)

# --- wcs keys for flagged visits ---
visits_set = set(flags.visit.unique())
keys = []
keys_path = "work/transients/followup/third/keys_wcs.tsv"
if not os.path.exists(keys_path):
    keys_path = "data/index/keys.tsv"
for line in open(keys_path):
    k = line.split("\t")[0]
    m = re.match(r"roman/public/(\d+)/L2/((r\d{19})_\d{4})_wfi(\d\d)_([a-z0-9]+)_wcs\.asdf$", k)
    if m and m.group(3) in visits_set:
        keys.append(k)
P(f"wcs keys for flagged visits: {len(keys)} (from {keys_path})")

FC = "work/muse_comets/footprints_near.csv"
done = pd.read_csv(FC, dtype={"prog": str}) if os.path.exists(FC) else pd.DataFrame(columns=["key"])
todo = [k for k in keys if k not in set(done.key)] if len(done) else keys
P(f"footprints to fetch: {len(todo)} (cached {len(done)})")

def one(k):
    m_ = re.match(r"roman/public/(\d+)/L2/((r\d{19})_\d{4})_wfi(\d\d)_([a-z0-9]+)_wcs\.asdf$", k)
    err = ""
    for attempt in range(4):
        try:
            r = requests.get(B + k, headers=C.UA, timeout=180); r.raise_for_status()
            with asdf.open(io.BytesIO(r.content)) as af:
                m = af["roman"]["meta"]; e = m["ephemeris"]
                t0 = Time(str(m["exposure"]["start_time"]), scale="utc"); t1 = Time(str(m["exposure"]["end_time"]), scale="utc")
                return dict(key=k, prog=m_.group(1), visit=m_.group(3), exp=m_.group(2), det=int(m_.group(4)),
                            filt=m_.group(5), mjd_mid=(t0.mjd+t1.mjd)/2, start=str(m["exposure"]["start_time"]),
                            exptime=float(m["exposure"].get("effective_exposure_time") or 0),
                            s_region=str(m["wcsinfo"]["s_region"]), eph_time=float(e["time"]),
                            rx=float(e["spatial_x"]), ry=float(e["spatial_y"]), rz=float(e["spatial_z"]),
                            vx=float(e["velocity_x"]), vy=float(e["velocity_y"]), vz=float(e["velocity_z"]), error="")
        except Exception as ex_:
            err = repr(ex_)[:120]
    return dict(key=k, error=err)

if todo:
    with ThreadPoolExecutor(2) as pool:
        res = list(pool.map(one, todo))
    done = pd.concat([done, pd.DataFrame(res)], ignore_index=True)
    done.to_csv(FC, index=False)
Fp = done[(done.error.fillna("") == "")].copy()
Fp = Fp[Fp.visit.isin(visits_set)].reset_index(drop=True)
P(f"footprints read: {len(Fp)} detector-exposures ({len(done)-len(Fp)} not ok/cached-other); exposures {Fp.drop_duplicates(['exp','filt']).shape[0]}")
if Fp["s_region"].notna().any():
    areas = [C.poly_area_deg2(C.parse_sregion(s)) for s in Fp.s_region.dropna().head(200)]
    P(f"detector s_region area (first 200): median {np.median(areas):.4f} deg2")

def roman_helio_state(row):
    """heliocentric au, au/d at mjd_mid from this exposure's ephemeris record + Horizons Sun (daily interp)."""
    daily = roman_helio_state.daily
    t_mid_tdb_jd = Time(row.mjd_mid, format="mjd", scale="utc").tdb.jd
    # Roman barycentric at mid: extrapolate from eph record (dt seconds, scale-free)
    dt = row.mjd_mid - row.eph_time
    rb_km = np.array([row.rx, row.ry, row.rz]) + np.array([row.vx, row.vy, row.vz]) * dt * 86400.0
    vb_km_s = np.array([row.vx, row.vy, row.vz])
    ps_km, vs_km = C.interp_state(daily[0], daily[3], daily[4], np.array([t_mid_tdb_jd]))
    R_hel = (rb_km - ps_km[0]) / C.AU_KM
    V_hel = (vb_km_s - vs_km[0]) / 86400.0 / C.AU_KM
    return R_hel, V_hel

daily = C.load_daily_states(Fp.mjd_mid.min(), Fp.mjd_mid.max())
roman_helio_state.daily = daily

rows_int = []; rows_near = []
for _, fr in flags.iterrows():
    comet = comet_by_idx[int(fr.comet_idx)]
    sub = Fp[Fp.visit == fr.visit]
    P(f"{comet.desig} x visit {fr.visit}: {len(sub)} detector-exposures, {sub.drop_duplicates(['exp','filt']).shape[0]} exposures")
    E = sub.drop_duplicates(["exp","filt"]).sort_values("mjd_mid")
    for e in E.itertuples():
        dets = sub[(sub.exp == e.exp) & (sub.filt == e.filt)]
        R_hel, V_hel = roman_helio_state(e)
        t_tdb = Time(e.mjd_mid, format="mjd", scale="utc").tdb.mjd
        o = C.apparent_rate(comet, np.array([t_tdb]), R_hel[None, :], V_hel[None, :])
        ra, dec = float(o["ra"][0]), float(o["dec"][0]); delta = float(o["delta"][0]); rhel = float(o["r_helio"][0])
        elong = float(o["elong"][0]); rate = math.hypot(float(o["rateE"][0] or 0), float(o["rateN"][0] or 0))
        H = comet.H
        m_pred = H + 5*math.log10(max(delta,1e-9)) + 10*math.log10(max(rhel,1e-9)) if np.isfinite(H) else np.nan
        best_det, best_dist = None, np.inf; inside_any = False; inside_dets = []
        for d in dets.itertuples():
            poly_rd = C.parse_sregion(d.s_region)
            px, py = C.tan_project(poly_rd[:,0], poly_rd[:,1], ra, dec)
            poly = np.c_[px, py]
            dist = float(C.point_poly_dist_arcsec(np.array([0.0]), np.array([0.0]), poly)[0])
            # point_poly_dist expects coords in same tangent plane: comet at (0,0)
            if dist < best_dist: best_dist, best_det = dist, int(d.det)
            if dist == 0.0:
                inside_any = True; inside_dets.append(int(d.det))
        rec = dict(desig=comet.desig, packed=comet.packed, comet_idx=int(fr.comet_idx), H=H,
                   prog=str(e.prog), visit=fr.visit, exp=e.exp, filt=e.filt, mjd_mid=float(e.mjd_mid),
                   start=str(e.start), exptime=float(e.exptime), ra=ra, dec=dec, delta_au=delta, r_au=rhel,
                   elong_deg=elong, rate_arcsec_h=rate, pa_motion_deg=float(o["pa_motion"][0]) if o["pa_motion"] is not None else np.nan,
                   pa_antisolar_deg=float(o["pa_antisolar"][0]), m_pred=m_pred,
                   inside=inside_any, det_inside=";".join(map(str, inside_dets)), best_det=best_det,
                   min_dist_arcsec=best_dist)
        rows_near.append(rec)
        if inside_any: rows_int.append(rec)
near = pd.DataFrame(rows_near); inter = pd.DataFrame(rows_int)
near.to_csv("work/muse_comets/exact_near.csv", index=False)
inter.to_csv("work/muse_comets/exact_intersections.csv", index=False)
P(f"exact tests: {len(near)} (comet,exposure); INTERSECTIONS (inside any detector): {len(inter)}")
if len(inter):
    P(inter.to_string(index=False))
    P(f"distinct comets intersecting: {inter.desig.nunique()}; distinct exposures: {inter.exp.nunique()}; "
      f"programs: {sorted(inter.prog.unique())}")
if len(near):
    nn = near.nsmallest(10, "min_dist_arcsec")
    P("nearest non-intersecting (comet,exposure) approaches:"); P(nn.to_string(index=False))
open("work/muse_comets/exact_summary.txt", "w").write("\n".join(L) + "\n")
print("wrote exact_intersections.csv / exact_near.csv / exact_summary.txt")
