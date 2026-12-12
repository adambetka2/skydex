#!/usr/bin/env python
"""Positive control for the moving-object query used in 07_pixvet.py (JPL sb_ident with an explicit heliocentric
observer state, `xobs-hel`).

1. JPL Horizons gives the geocentric astrometric position of (1) Ceres at a time inside the Roman observations.
2. sb_ident is asked for that position and time (a) with the geocentre given as MPC code 500 and (b) with the
   geocentre's heliocentric state computed here exactly as 07_pixvet.py computes Roman's (barycentric state minus
   astropy's Sun), passed as `xobs-hel`.  Both must return Ceres; (b) tests the units and frame of the state vector.
3. The same field one degree away must not return Ceres (negative control).

Read-only public queries, generic User-Agent.   Output: work/flare/known/sb_control.txt
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, re, datetime, importlib.util
import numpy as np, requests
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("pv", os.path.join(HERE, "07_pixvet.py")); pv = importlib.util.module_from_spec(spec); spec.loader.exec_module(pv)
OUT = os.path.join(pv.L.WORK, "known"); os.makedirs(OUT, exist_ok=True)
H = {"User-Agent": "python-requests"}
out = []
def say(*x):
    s = " ".join(str(v) for v in x); print(s, flush=True); out.append(s)

t_iso = sys.argv[1] if len(sys.argv) > 1 else "2026-11-29T12:00:00"
t = Time(t_iso, scale="utc")
say("sb_ident control, run", datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%MZ"), "for epoch", t_iso)
r = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api", headers=H, timeout=120, params={
    "format": "text", "COMMAND": "'1;'", "OBJ_DATA": "NO", "MAKE_EPHEM": "YES", "EPHEM_TYPE": "OBSERVER", "CENTER": "'500@399'",
    "TLIST": "'%.6f'" % t.jd, "QUANTITIES": "'1'", "ANG_FORMAT": "DEG", "CSV_FORMAT": "YES"})
r.raise_for_status()
m = re.search(r"\$\$SOE(.*?)\$\$EOE", r.text, re.S)
if not m:
    say("Horizons: FAILED to parse", r.text[:300]); open(os.path.join(OUT, "sb_control.txt"), "w").write("\n".join(out) + "\n"); sys.exit(1)
f = [x.strip() for x in m.group(1).strip().split(",")]
ra, dec = float(f[3]), float(f[4])
say(f"Horizons: Ceres geocentric astrometric RA {ra:.5f} Dec {dec:.5f} deg")


def ident(ra, dec, extra):
    hms = lambda a: "%02d-%02d-%05.2f" % (int((a % 360) / 15), int((a % 360) / 15 * 60) % 60, ((a % 360) / 15 * 3600) % 60)
    def dms(d):
        s = "M" if d < 0 else ""; d = abs(d)
        return s + "%02d-%02d-%04.1f" % (int(d), int(d * 60) % 60, (d * 3600) % 60)
    p = {"obs-time": t.strftime("%Y-%m-%d_%H:%M:%S"), "fov-ra-center": hms(ra), "fov-dec-center": dms(dec), "fov-ra-hwidth": 0.05, "fov-dec-hwidth": 0.05,
         "two-pass": "true", "suppress-first-pass": "true", "mag-required": "false"}
    p.update(extra)
    q = requests.get("https://ssd-api.jpl.nasa.gov/sb_ident.api", params=p, headers=H, timeout=(30, 300))
    if q.status_code != 200: return "HTTP %d %s" % (q.status_code, q.text[:200]), []
    j = q.json()
    return "ok", [o[0] for o in (j.get("data_second_pass") or [])]

st, names = ident(ra, dec, {"mpc-code": "500"})
say("(a) geocentre as MPC code 500:", st, names[:5], "-> Ceres returned:", any("Ceres" in n for n in names))
pe, ve = get_body_barycentric_posvel("earth", t); ps, vs = get_body_barycentric_posvel("sun", t)
meta = dict(eph_mjd=t.mjd, r_km=list(pe.xyz.to_value("km")), v_kms=list(ve.xyz.to_value("km/s")))
res = pv.sb_ident(ra, dec, t_iso, meta)
say("(b) geocentre as xobs-hel through 07_pixvet.sb_ident:", res["sb_status"], res["sb_names"], "-> Ceres returned:", "Ceres" in str(res["sb_names"]))
res2 = pv.sb_ident(ra + 1.0 / np.cos(np.radians(dec)), dec, t_iso, meta)
say("(c) negative control, field 1 deg east:", res2["sb_status"], "n =", res2["sb_n"], res2["sb_names"], "-> Ceres returned:", "Ceres" in str(res2["sb_names"]))
open(os.path.join(OUT, "sb_control.txt"), "w").write("\n".join(out) + "\n")
