"""Stage-1 screen (RULES R2): all MPC CometEls comets x all Roman visits.
Coarse daily pass (unit-vector dot products) then per flagged comet-visit an
exact-propagation separation to the visit first-last pointing segment with the
frozen margin R_pair. Outputs: screen_flags.csv, screen_summary.txt,
comets_parsed.csv. Observer: screen Roman (Earth+0.0100au anti-sun, Horizons daily).
Reads allowance/E_bound from observer_calibration.txt values given as CLI args
with defaults from the frozen rules (allowance_au, E_bound_deg)."""
import os, sys, math
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[v]="1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import cometlib as C
from astropy.time import Time

ALLOW_AU = float(sys.argv[1]) if len(sys.argv) > 1 else 0.006
E_BOUND = float(sys.argv[2]) if len(sys.argv) > 2 else None   # deg; filled from calibration file if None
L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)

df, comets = C.parse_cometels("work/muse_comets/CometEls_20261211.txt")
df.to_csv("work/muse_comets/comets_parsed.csv", index=False)
P(f"comets parsed: {len(df)} (designation prefixes: {df.desig.str[0].value_counts().to_dict()}); "
  f"H finite: {df.H.notna().sum()}; e>=1: {(df.e>=1).sum()}; q range {df.q.min():.3f}..{df.q.max():.3f} au")

V = pd.read_csv("work/transients/followup/third/roman_visit_index.csv", dtype={"prog": str})
V = V[(V.error.fillna("") == "") & V.ra_ref.notna() & ~V.filt.str.lower().eq("dark")].copy()
daily = C.load_daily_states(V.mjd_mid.min(), V.mjd_mid.max())
jds_daily = daily[0]

# visits: group first/last headers
visits = []
for (prog, vis), g in V.groupby(["prog","visit"]):
    g = g.sort_values("mjd_mid")
    visits.append(dict(prog=prog, visit=vis, filt=",".join(sorted(g.filt.unique())),
                       t_start=g.mjd_mid.iloc[0], t_end=g.mjd_mid.iloc[-1],
                       ra_first=g.ra_ref.iloc[0], dec_first=g.dec_ref.iloc[0],
                       ra_last=g.ra_ref.iloc[-1], dec_last=g.dec_ref.iloc[-1],
                       n_headers=len(g)))
VS = pd.DataFrame(visits)
P(f"visits (first/last headers): {len(VS)}; programs {VS.prog.nunique()}; "
  f"window MJD {VS.t_start.min():.2f}..{VS.t_end.max():.2f} "
  f"({Time(VS.t_start.min(),format='mjd').iso[:10]}..{Time(VS.t_end.max(),format='mjd').iso[:10]}); "
  f"duration days {(VS.t_end.max()-VS.t_start.min()):.1f}")

if E_BOUND is None:
    # measure E_bound here from exposure indexes (segment distance, as in 00)
    import glob
    rows = []
    for f in sorted(glob.glob("data/index/exposures_*.csv")):
        prog = f.split("_")[-1].replace(".csv", "")
        d = pd.read_csv(f)
        if "exp" not in d or "ra_ref" not in d: continue
        d["prog"] = prog; d["visit"] = d.exp.str[:20]
        rows.append(d[["prog","visit","exp","ra_ref","dec_ref"]])
    E = pd.concat(rows, ignore_index=True); es = []
    for (prog, vis), g in E.groupby(["prog","visit"]):
        g = g.sort_values("exp")
        if len(g) < 3: continue
        xi, eta = C.tan_project(g.ra_ref.values, g.dec_ref.values, g.ra_ref.iloc[0], g.dec_ref.iloc[0])
        a = np.array([xi[0], eta[0]]); b = np.array([xi[-1], eta[-1]])
        for k in range(1, len(g)-1):
            es.append(C.point_segment_dist(xi[k], eta[k], a, b) / 3600.0)
    E_BOUND = float(np.max(es)) if es else 1.0
    P(f"E_bound measured from exposure indexes: max intermediate-to-segment {E_BOUND:.3f} deg over {len(es)} intermediates "
      f"({E.prog.nunique()} programs)")
P(f"screen parameters: ALLOW_AU={ALLOW_AU} au, E_BOUND={E_BOUND:.3f} deg, mosaic half-diagonal 1.00 deg, +0.05 deg MPC allowance")

# ---- daily coarse positions (screen observer, barycentric) ----
day_mjd = np.arange(math.floor(VS.t_start.min()) - 1, math.ceil(VS.t_end.max()) + 2, 1.0)   # UTC MJD nodes
jd_nodes = Time(day_mjd, format="mjd", scale="utc").tdb.jd
Rscr_bary, Vscr_bary, Earth_bary, Sun_bary = C.screen_roman_bary_au(jd_nodes, daily)   # au barycentric
Rscr_helio = Rscr_bary - Sun_bary
P(f"daily nodes: {len(day_mjd)} ({Time(day_mjd[0],format='mjd').iso[:10]}..{Time(day_mjd[-1],format='mjd').iso[:10]})")
# visit segment midpoints (unit vectors) and half-lengths
ra_mid = 0.5 * (VS.ra_first.values + ((VS.ra_last.values - VS.ra_first.values + 180) % 360 - 180))
# better: unit-vector mean
u_first = C.unit_vec(VS.ra_first.values, VS.dec_first.values); u_last = C.unit_vec(VS.ra_last.values, VS.dec_last.values)
u_mid = u_first + u_last; u_mid = u_mid / np.linalg.norm(u_mid, axis=1, keepdims=True)
seg_half_deg = np.degrees(0.5 * np.arccos(np.clip((u_first * u_last).sum(1), -1, 1)))
visit_day_lo = np.floor(VS.t_start.values).astype(int); visit_day_hi = np.floor(VS.t_end.values).astype(int)

flags_coarse = []   # (comet_idx, visit_idx, day_idx, sep_deg, delta_au)
best_per_comet = np.full(len(comets), np.inf)
for ci, comet in enumerate(comets):
    o = C.observe(comet, Time(day_mjd, format="mjd", scale="utc").tdb.mjd, Rscr_helio)
    # note: C.observe expects TDB MJD observer times; day_mjd nodes are UTC MJD -> convert
    u = C.unit_vec(o["ra"], o["dec"])                     # (ndays,3)
    step = np.degrees(np.arccos(np.clip((u[1:] * u[:-1]).sum(1), -1, 1))) if len(u) > 1 else np.array([0.0])
    maxstep = np.pad(step, (0, 1), mode="edge")
    for di in range(len(day_mjd)):
        m = (visit_day_lo <= day_mjd[di]) & (visit_day_hi >= day_mjd[di] - 1)
        if not m.any(): continue
        cosang = u_mid[m] @ u[di]
        sep = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
        Rcoarse = 1.00 + E_BOUND + seg_half_deg[m] + np.degrees(ALLOW_AU / max(o["delta"][di], 0.01)) + maxstep[di] + 0.10
        hit = np.nonzero(sep < Rcoarse)[0]
        idxs = np.nonzero(m)[0]
        for h in hit:
            flags_coarse.append((ci, int(idxs[h]), di, float(sep[h]), float(o["delta"][di])))
            if sep[h] < best_per_comet[ci]: best_per_comet[ci] = float(sep[h])
    if (ci + 1) % 200 == 0:
        P(f"  coarse {ci+1}/{len(comets)} comets, flags so far {len(flags_coarse)}")
P(f"coarse flags (comet,visit,day): {len(flags_coarse)}; comets with >=1 coarse flag: {len(set(f[0] for f in flags_coarse))}")
np.save("work/muse_comets/screen_best_per_comet.npy", best_per_comet)

# ---- per flagged comet-visit: exact propagation at visit start/mid/end vs segment ----
pairs = sorted(set((f[0], f[1]) for f in flags_coarse))
P(f"unique comet-visit pairs to refine: {len(pairs)}")
# screen observer interpolation helper (cosmic: interp barycentric daily states)
def screen_state_at(mjd_utc):
    jd = Time(np.atleast_1d(np.asarray(mjd_utc, float)), format="mjd", scale="utc").tdb.jd
    Rb, Vb, Eb, Sb = C.screen_roman_bary_au(jd, daily)
    _, Vsun = C.interp_state(daily[0], daily[3], daily[4], jd)
    Vsun_au = Vsun / 86400.0 / C.AU_KM
    return Rb - Sb, Vb - Vsun_au

rows = []
for (ci, vi) in pairs:
    comet = comets[ci]; vs = VS.iloc[vi]
    t_start, t_end = vs.t_start, vs.t_end
    ts = np.array([t_start, 0.5 * (t_start + t_end), t_end])
    Rhel, Vhel = screen_state_at(ts)
    o = C.apparent_rate(comet, Time(ts, format="mjd", scale="utc").tdb.mjd, Rhel, Vhel)
    # tangent plane at segment midpoint (ra/dec from u_mid)
    ra0 = math.degrees(math.atan2(u_mid[vi,1], u_mid[vi,0])) % 360; dec0 = math.degrees(math.asin(u_mid[vi,2]))
    xf, yf = C.tan_project([vs.ra_first], [vs.dec_first], ra0, dec0)
    xl, yl = C.tan_project([vs.ra_last], [vs.dec_last], ra0, dec0)
    a = np.array([xf[0], yf[0]]); b = np.array([xl[0], yl[0]])
    xc, yc = C.tan_project(o["ra"][1], o["dec"][1], ra0, dec0)
    d_mid = float(C.point_segment_dist(xc, yc, a, b)) / 3600.0
    xs, ys = C.tan_project(o["ra"][0], o["dec"][0], ra0, dec0)
    xe, ye = C.tan_project(o["ra"][2], o["dec"][2], ra0, dec0)
    d_start = float(np.hypot(xs-xf[0], ys-yf[0])) / 3600.0
    d_end = float(np.hypot(xe-xl[0], ye-yl[0])) / 3600.0
    d_min = min(d_mid, d_start, d_end)
    delta = float(o["delta"][1]); rhel = float(o["r_helio"][1])
    rate = math.hypot(float(o["rateE"][1] or 0), float(o["rateN"][1] or 0))   # arcsec/h
    dur_d = max(t_end - t_start, 0.0)
    R_pair = (1.00 + math.degrees(ALLOW_AU / max(delta, 0.01)) + E_BOUND
              + (rate / 3600.0) * (dur_d / 2.0 + 60.0/86400.0) + 0.05)
    H = comet.H
    m_pred = (H + 5*math.log10(max(delta,1e-6)) + 10*math.log10(max(rhel,1e-6))) if np.isfinite(H) else np.nan
    rows.append(dict(comet_idx=ci, desig=comet.desig, packed=comet.packed, H=H, prog=vs.prog, visit=vs.visit,
                     filt=vs.filt, t_start=t_start, t_end=t_end, t_mid=ts[1],
                     ra_mid=float(o["ra"][1]), dec_mid=float(o["dec"][1]), delta_au=delta, r_au=rhel,
                     elong_deg=float(o["elong"][1]), rate_arcsec_h=rate, m_pred=m_pred,
                     d_seg_mid_deg=d_mid, d_min_deg=d_min, R_pair_deg=R_pair,
                     flagged=bool(d_min < R_pair)))
R = pd.DataFrame(rows)
R.to_csv("work/muse_comets/screen_pairs.csv", index=False)
F = R[R.flagged]
F.to_csv("work/muse_comets/screen_flags.csv", index=False)
P(f"refined pairs: {len(R)}; FLAGGED (d_min < R_pair): {len(F)}")
if len(F):
    P(F.sort_values(["m_pred"]).to_string(index=False))
else:
    P("(no flagged pairs; nearest refined pairs by d_min-R_pair:)")
    if len(R):
        P(R.assign(margin=R.d_min_deg - R.R_pair_deg).nsmallest(15, "margin").to_string(index=False))
# coverage bookkeeping
n_exp_total = int(V.drop_duplicates(["exp","filt"]).shape[0])
n_vis = len(VS); ndays = float(VS.t_end.max() - VS.t_start.min())
P(f"COVERAGE: comets {len(comets)}; visits {n_vis}; exposure headers in index {n_exp_total} exposures (exp,filt); "
  f"window {ndays:.1f} d; comet-days searched {len(comets)*ndays:.0f} (population x window span); "
  f"comet-exposures tested (screen, visit-header level) {len(comets)*n_exp_total}; "
  f"comets with a coarse daily flag: {len(set(f[0] for f in flags_coarse))}")
open("work/muse_comets/screen_summary.txt", "w").write("\n".join(L) + "\n")
print("wrote screen_flags.csv / screen_pairs.csv / screen_summary.txt")
