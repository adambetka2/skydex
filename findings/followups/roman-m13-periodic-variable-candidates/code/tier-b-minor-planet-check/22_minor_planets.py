#!/usr/bin/env python
"""Minor-planet check for the M13 tier B periodic candidates and the near-miss positions (rules:
leftover_rules.json, MINOR_PLANETS).  JPL small-body identification with Roman's own heliocentric state
(image-header ephemeris of the exposure nearest in time, minus the Sun from astropy's built-in ephemeris),
ONE request at a time, generic client name, no identifying detail in any request.

  22_minor_planets.py control     Ceres control (must pass first)
  22_minor_planets.py run         field-wide boxes at start/middle/end of each date + near-miss boxes

Outputs (work/m13/results/): minor_planets_control.txt, minor_planets_queries.csv, minor_planets_objects.csv,
minor_planets_targets.csv, minor_planets.txt; raw answers cached in work/m13/ext/sbident/.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_k] = "1"
import sys, re, json, time, datetime
import numpy as np, pandas as pd, requests
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel, SkyCoord
import astropy.units as u
sys.path.insert(0, os.path.dirname(__file__))
from common import *

RES = os.path.join(WORK, "results"); CACHE = os.path.join(WORK, "ext", "sbident"); os.makedirs(CACHE, exist_ok=True)
H = {"User-Agent": "python-requests"}
AU_KM = 149597870.7
API = "https://ssd-api.jpl.nasa.gov/sb_ident.api"
TIERB = [("R279888", 250.15207, 36.54810, 0), ("R206548", 250.72209, 36.39620, 0), ("R299428", 249.95337, 36.50208, 0),
         ("R370521", 250.50467, 36.45110, 1), ("R200756", 250.79549, 36.24420, 0), ("R344388", 250.93328, 36.85630, 1)]
utc = lambda: datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ")


def header_state(key):
    """Spacecraft barycentric state (km, km/s) and its epoch from the YAML header of a cal file."""
    h = http_range(key, 0, 120000)
    i = h.find(b"\xd3BLK"); y = h[:i if i > 0 else len(h)].decode("utf8", "replace")
    j = y.find("ephemeris:"); blk = y[j:j + 900]
    g = lambda nm: float(re.search(nm + r": ([-\d.eE+]+)", blk).group(1))
    return dict(r_km=[g("spatial_x"), g("spatial_y"), g("spatial_z")], v_kms=[g("velocity_x"), g("velocity_y"), g("velocity_z")], eph_mjd=g("time"))


def helio(meta, t):
    dt = (t.mjd - meta["eph_mjd"]) * 86400.0
    rb = np.array(meta["r_km"]) + np.array(meta["v_kms"]) * dt
    ps, vs = get_body_barycentric_posvel("sun", t)
    return (rb - ps.xyz.to_value("km")) / AU_KM, (np.array(meta["v_kms"]) - vs.xyz.to_value("km/s")) * 86400.0 / AU_KM


def _hms(a): h = (a % 360) / 15 + 1e-9; return "%02d-%02d-%05.2f" % (int(h), int(h * 60) % 60, (h * 3600) % 60)
def _dms(d): s = "M" if d < 0 else ""; d = abs(d) + 1e-9; return s + "%02d-%02d-%04.1f" % (int(d), int(d * 60) % 60, (d * 3600) % 60)


def ident(tag, ra, dec, t, hw, extra):
    """One sb_ident request (cached).  Returns (status, DataFrame name/ra/dec/V/ra_rate/dec_rate [arcsec/h])."""
    f = os.path.join(CACHE, tag + ".json")
    if os.path.exists(f): j = json.load(open(f))
    else:
        p = {"obs-time": t.strftime("%Y-%m-%d_%H:%M:%S"), "fov-ra-center": _hms(ra), "fov-dec-center": _dms(dec), "fov-ra-hwidth": hw, "fov-dec-hwidth": hw,
             "two-pass": "true", "suppress-first-pass": "true", "mag-required": "false"}
        p.update(extra)
        j = None; err = ""
        for attempt in range(2):
            try:
                r = requests.get(API, params=p, headers=H, timeout=(30, 900))
                if r.status_code != 200: err = "HTTP %d %s" % (r.status_code, r.text[:150]); time.sleep(15); continue
                j = r.json(); break
            except Exception as e:     # noqa
                err = repr(e)[:150]; time.sleep(15)
        if j is None: return "FAILED " + err, pd.DataFrame()
        j["_query_time_utc"] = utc(); j["_params"] = p; json.dump(j, open(f, "w"))
    rows = []; fl = lambda s: float(s) if s not in ("n.a.", "", None) else np.nan
    for o in j.get("data_second_pass") or []:
        c = SkyCoord(o[1], o[2].replace("'", " ").replace('"', ""), unit=(u.hourangle, u.deg))
        rows.append(dict(name=o[0], ra=c.ra.deg, dec=c.dec.deg, V=fl(o[6]), ra_rate=fl(o[7]) if len(o) > 7 else np.nan, dec_rate=fl(o[8]) if len(o) > 8 else np.nan))
    return "ok " + j.get("_query_time_utc", ""), pd.DataFrame(rows, columns=["name", "ra", "dec", "V", "ra_rate", "dec_rate"])


def control(t_iso="2026-10-02T12:00:00"):
    out = []
    def say(*x):
        s = " ".join(str(v) for v in x); print(s, flush=True); out.append(s)
    t = Time(t_iso, scale="utc")
    say("sb_ident control run", utc(), "for epoch", t_iso)
    r = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api", headers=H, timeout=120, params={
        "format": "text", "COMMAND": "'1;'", "OBJ_DATA": "NO", "MAKE_EPHEM": "YES", "EPHEM_TYPE": "OBSERVER", "CENTER": "'500@399'",
        "TLIST": "'%.6f'" % t.jd, "QUANTITIES": "'1'", "ANG_FORMAT": "DEG", "CSV_FORMAT": "YES"})
    m = re.search(r"\$\$SOE(.*?)\$\$EOE", r.text, re.S)
    ok = False
    if r.status_code != 200 or not m:
        say("Horizons: FAILED", r.status_code, r.text[:200])
    else:
        f = [x.strip() for x in m.group(1).strip().split(",")]; ra, dec = float(f[3]), float(f[4])
        say(f"Horizons: Ceres geocentric astrometric RA {ra:.5f} Dec {dec:.5f}")
        st, a = ident("control_a_" + t_iso.replace(":", ""), ra, dec, t, 0.05, {"mpc-code": "500"})
        ca = any("Ceres" in n for n in a.name) if len(a) else False
        say("(a) geocentre by observatory code 500:", st, list(a.name)[:4], "-> Ceres:", ca)
        pe, ve = get_body_barycentric_posvel("earth", t)
        R, V = helio(dict(eph_mjd=t.mjd, r_km=list(pe.xyz.to_value("km")), v_kms=list(ve.xyz.to_value("km/s"))), t)
        xo = {"xobs-hel": ",".join("%.12E" % v for v in list(R) + list(V))}
        st, b = ident("control_b_" + t_iso.replace(":", ""), ra, dec, t, 0.05, xo)
        cb = any("Ceres" in n for n in b.name) if len(b) else False
        sep = float(np.hypot((b.ra[b.name.str.contains("Ceres")].values[0] - ra) * np.cos(np.radians(dec)), b.dec[b.name.str.contains("Ceres")].values[0] - dec) * 3600) if cb else np.nan
        say("(b) geocentre as explicit heliocentric state (the path used for Roman):", st, list(b.name)[:4], "-> Ceres:", cb, "offset from Horizons %.2f arcsec" % sep)
        st, c = ident("control_c_" + t_iso.replace(":", ""), ra + 1.0 / np.cos(np.radians(dec)), dec, t, 0.05, xo)
        cc = any("Ceres" in n for n in c.name) if len(c) else False
        say("(c) negative control, one degree east:", st, "n =", len(c), "-> Ceres:", cc)
        ok = ca and cb and not cc and st.startswith("ok")
    say("CONTROL", "PASSED" if ok else "FAILED")
    open(os.path.join(RES, "minor_planets_control.txt"), "w").write("\n".join(out) + "\n")
    return ok


def run():
    ctl = open(os.path.join(RES, "minor_planets_control.txt")).read() if os.path.exists(os.path.join(RES, "minor_planets_control.txt")) else ""
    if "CONTROL PASSED" not in ctl: sys.exit("control has not passed; no target result is used")
    e = load_exposures()
    nm = pd.read_csv(os.path.join(ROOT, "skydex", "m13null", "near_misses.csv"))
    tg = [dict(name=n, ra=ra, dec=dec, date=d, kind="tier B", mjd=np.nan) for n, ra, dec, d in TIERB]
    tg += [dict(name=f"{r.det}_d{r.date}_{r.sid}", ra=r.ra, dec=r.dec, date=int(r.date), kind="near-miss", mjd=float(r.mjd_centre)) for r in nm.itertuples()]
    tg = pd.DataFrame(tg)
    qlog = []; objs = []
    states = {}
    def state_at(mjd, date):
        ed = e[e.date == date]; k = int(np.argmin(np.abs(ed.mjd_mid.values - mjd))); ex = ed.exp.values[k]
        if ex not in states: states[ex] = header_state(cal_key(ex, "wfi02" if date == 0 else "wfi14"))
        return helio(states[ex], Time(mjd, format="mjd", scale="utc")), ex
    for date in (0, 1):
        ed = e[e.date == date]; t0, t1 = ed.mjd_mid.min(), ed.mjd_mid.max()
        cra, cdec = float(ed.ra_ref.median()), float(ed.dec_ref.median())
        tgd = tg[tg.date == date]
        # box centre: middle of the targets and the pointing; half-width 0.6 deg covers all of them
        cra = 0.5 * (tgd.ra.min() + tgd.ra.max()); cdec = 0.5 * (tgd.dec.min() + tgd.dec.max())
        for lab, mjd in (("start", t0), ("middle", 0.5 * (t0 + t1)), ("end", t1)):
            (R, V), ex = state_at(mjd, date); t = Time(mjd, format="mjd", scale="utc")
            st, d = ident(f"field_d{date}_{lab}", cra, cdec, t, 0.6, {"xobs-hel": ",".join("%.12E" % v for v in list(R) + list(V))})
            qlog.append(dict(query=f"field_d{date}_{lab}", ra=cra, dec=cdec, hw_deg=0.6, mjd=mjd, state_from_exposure=ex, status=st, n_objects=len(d)))
            print(qlog[-1], flush=True)
            if len(d): d["query"] = f"field_d{date}_{lab}"; d["mjd"] = mjd; d["date"] = date; objs.append(d)
            time.sleep(2)
    for r in tg[tg.kind == "near-miss"].itertuples():
        (R, V), ex = state_at(r.mjd, r.date); t = Time(r.mjd, format="mjd", scale="utc")
        st, d = ident(f"nearmiss_{r.name}", r.ra, r.dec, t, 0.05, {"xobs-hel": ",".join("%.12E" % v for v in list(R) + list(V))})
        qlog.append(dict(query=f"nearmiss_{r.name}", ra=r.ra, dec=r.dec, hw_deg=0.05, mjd=r.mjd, state_from_exposure=ex, status=st, n_objects=len(d)))
        print(qlog[-1], flush=True)
        if len(d): d["query"] = f"nearmiss_{r.name}"; d["mjd"] = r.mjd; d["date"] = r.date; objs.append(d)
        time.sleep(2)
    q = pd.DataFrame(qlog); q.to_csv(os.path.join(RES, "minor_planets_queries.csv"), index=False)
    O = pd.concat(objs, ignore_index=True) if objs else pd.DataFrame(columns=["name", "ra", "dec", "V", "ra_rate", "dec_rate", "query", "mjd", "date"])
    O.to_csv(os.path.join(RES, "minor_planets_objects.csv"), index=False)
    # closest approach of every returned object to every target of the same date, linear motion over the date
    rows = []
    for r in tg.itertuples():
        ed = e[e.date == r.date]; t0, t1 = ed.mjd_mid.min(), ed.mjd_mid.max()
        tt = np.linspace(t0, t1, 400) if not np.isfinite(r.mjd) else np.array([r.mjd])
        best = (np.inf, "", np.nan, np.nan); nq = 0; okq = 0
        for qn in q["query"][q["query"].str.startswith(f"field_d{r.date}_") | (q["query"] == f"nearmiss_{r.name}")]:
            nq += 1; okq += int(str(q.status[q["query"] == qn].values[0]).startswith("ok"))
            for o in O[O["query"] == qn].itertuples():
                dth = (tt - o.mjd) * 24.0
                if np.abs(dth).min() > 9.0: continue                      # use the query nearest in time (boxes are 8 to 9 h apart)
                ra = o.ra + np.nan_to_num(o.ra_rate) * dth / 3600.0 / np.cos(np.radians(o.dec)); dec = o.dec + np.nan_to_num(o.dec_rate) * dth / 3600.0
                sep = np.hypot((ra - r.ra) * np.cos(np.radians(r.dec)), dec - r.dec) * 3600.0
                k = int(np.argmin(sep))
                if sep[k] < best[0]: best = (float(sep[k]), o.name, float(tt[k]), o.V)
        rows.append(dict(name=r.name, kind=r.kind, ra=r.ra, dec=r.dec, date=r.date, event_mjd=r.mjd, queries=nq, queries_ok=okq,
                         nearest_object=best[1], nearest_sep_arcsec=best[0], nearest_mjd=best[2], nearest_V=best[3],
                         possible_match=bool(best[0] <= 30.0), status="checked" if okq == nq and nq > 0 else "not checked (query failed)"))
    T = pd.DataFrame(rows); T.to_csv(os.path.join(RES, "minor_planets_targets.csv"), index=False)
    with open(os.path.join(RES, "minor_planets.txt"), "w") as f:
        f.write(ctl + "\n" + q.to_string(index=False) + "\n\nobjects returned: %d (unique names %d)\n\n" % (len(O), O.name.nunique() if len(O) else 0) + T.to_string(index=False) + "\n")
    print(T.to_string(index=False))


if __name__ == "__main__":
    if sys.argv[1] == "control": sys.exit(0 if control(*(sys.argv[2:3])) else 1)
    run()
