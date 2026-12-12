"""Shared helpers for muse_comets: MPC comet elements -> heliocentric state,
universal-variable Kepler propagation (pattern copied/adapted from
code/transients/l2lib.py), tangent-plane geometry, s_region parsing,
Horizons daily Earth/Sun states. Thread vars are set before numpy import."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import json, math, warnings, numpy as np
warnings.simplefilter("ignore")

AU_KM = 149597870.7
MU = 0.01720209895 ** 2          # au^3/day^2 (Gaussian constant squared)
CLIGHT = 173.1446326847          # au/day
RATE = 206264.806 / 24.0         # rad/day -> arcsec/h
EPS_DEG = 23.4392911             # obliquity J2000
UA = {"User-Agent": "RomanCometSearch/1.0 (public-data research)"}
WORK = "work/muse_comets"

def abmag(f_njy):
    f = np.asarray(f_njy, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return 31.4 - 2.5 * np.log10(f)

# ---------------- Kepler (adapted from code/transients/l2lib.py) ----------------
def _stumpff(z):
    C = np.empty_like(z); S = np.empty_like(z)
    p = z > 1e-6; n = z < -1e-6; o = ~(p | n)
    sz = np.sqrt(z[p]); C[p] = (1 - np.cos(sz)) / z[p]; S[p] = (sz - np.sin(sz)) / sz ** 3
    sn = np.sqrt(-z[n]); C[n] = (np.cosh(sn) - 1) / (-z[n]); S[n] = (np.sinh(sn) - sn) / sn ** 3
    C[o] = 0.5 - z[o] / 24; S[o] = 1 / 6.0 - z[o] / 120
    return C, S

def kepler(r0, v0, dt, mu=MU):
    """two-body propagation by universal variables; r0,v0 (N,3) au, au/d; dt (N,) days."""
    r0 = np.atleast_2d(r0).astype(float); v0 = np.atleast_2d(v0).astype(float)
    dt = np.broadcast_to(np.asarray(dt, float), (len(r0),)).copy()
    r0n = np.linalg.norm(r0, axis=1); vr0 = (r0 * v0).sum(1) / r0n
    alpha = 2 / r0n - (v0 * v0).sum(1) / mu; sm = np.sqrt(mu)
    chi = sm * np.abs(alpha) * dt
    chi = np.where(np.abs(alpha) < 1e-9, sm * dt / r0n, chi)
    for _ in range(80):
        z = alpha * chi ** 2; C, S = _stumpff(z)
        F = r0n * vr0 / sm * chi ** 2 * C + (1 - alpha * r0n) * chi ** 3 * S + r0n * chi - sm * dt
        dF = r0n * vr0 / sm * chi * (1 - z * S) + (1 - alpha * r0n) * chi ** 2 * C + r0n
        step = F / dF; chi = chi - step
        if len(step) == 0 or np.nanmax(np.abs(step)) < 1e-11:
            break
    z = alpha * chi ** 2; C, S = _stumpff(z)
    f = 1 - chi ** 2 / r0n * C; g = dt - chi ** 3 * S / sm
    r = f[:, None] * r0 + g[:, None] * v0; rn = np.linalg.norm(r, axis=1)
    fd = sm / (rn * r0n) * (alpha * chi ** 3 * S - chi); gd = 1 - chi ** 2 / rn * C
    return r, fd[:, None] * r0 + gd[:, None] * v0

def rot_Omega_i_omega(Om_deg, i_deg, om_deg):
    """R = Rz(Om) Rx(i) Rz(om), degrees -> rad (ecliptic perifocal->ecliptic)."""
    Om, i, om = map(math.radians, (Om_deg, i_deg, om_deg))
    RzO = np.array([[math.cos(Om), -math.sin(Om), 0], [math.sin(Om), math.cos(Om), 0], [0, 0, 1]])
    Rxi = np.array([[1, 0, 0], [0, math.cos(i), -math.sin(i)], [0, math.sin(i), math.cos(i)]])
    Rzo = np.array([[math.cos(om), -math.sin(om), 0], [math.sin(om), math.cos(om), 0], [0, 0, 1]])
    return RzO @ Rxi @ Rzo

def ecl_to_eq(v_ecl):
    """ecliptic J2000 vector (...,3) -> equatorial J2000."""
    e = math.radians(EPS_DEG); c, s = math.cos(e), math.sin(e)
    v = np.asarray(v_ecl, float)
    out = np.empty_like(v)
    out[..., 0] = v[..., 0]; out[..., 1] = c * v[..., 1] - s * v[..., 2]; out[..., 2] = s * v[..., 1] + c * v[..., 2]
    return out

def eq_to_ecl(v_eq):
    e = math.radians(EPS_DEG); c, s = math.cos(e), math.sin(e)
    v = np.asarray(v_eq, float); out = np.empty_like(v)
    out[..., 0] = v[..., 0]; out[..., 1] = c * v[..., 1] + s * v[..., 2]; out[..., 2] = -s * v[..., 1] + c * v[..., 2]
    return out

def state_at_perihelion(q, e, Om_deg, i_deg, om_deg):
    """heliocentric equatorial state (au, au/d) at perihelion passage from MPC elements."""
    p = q * (1 + e)
    r_pf = np.array([q, 0.0, 0.0]); v_pf = np.array([0.0, math.sqrt(MU * p) / q, 0.0])
    R = rot_Omega_i_omega(Om_deg, i_deg, om_deg)
    return ecl_to_eq(R @ r_pf), ecl_to_eq(R @ v_pf)

def elements_from_state(r_eq, v_eq):
    """(a,e,i_deg,q) ecliptic, for round-trip tests."""
    r = eq_to_ecl(np.atleast_2d(r_eq)); v = eq_to_ecl(np.atleast_2d(v_eq))
    rn = np.linalg.norm(r, axis=1); v2 = (v * v).sum(1)
    a = 1 / (2 / rn - v2 / MU); h = np.cross(r, v); ev = np.cross(v, h) / MU - r / rn[:, None]
    e = np.linalg.norm(ev, axis=1); inc = np.degrees(np.arccos(h[:, 2] / np.linalg.norm(h, axis=1)))
    return a, e, inc, a * (1 - e)

class Comet:
    __slots__ = ("packed", "desig", "t_peri_mjd", "q", "e", "om", "Om", "inc", "epoch", "H", "G", "r0", "v0", "t0")
    def __init__(self, packed, desig, t_peri_mjd, q, e, om, Om, inc, epoch, H, G):
        self.packed, self.desig = packed, desig
        self.t_peri_mjd, self.q, self.e, self.om, self.Om, self.inc = t_peri_mjd, q, e, om, Om, inc
        self.epoch, self.H, self.G = epoch, H, G
        self.r0, self.v0 = state_at_perihelion(q, e, Om, inc, om)
        self.t0 = t_peri_mjd   # MJD (TT/TDB scale of MPC element epoch; see RULES)

def parse_cometels(path):
    """Parse MPC CometEls.txt fixed-ish columns. Columns (verified on file):
    packed(0-10) year month day.frac(T) q e omega Omega i epoch(YYYYMMDD) H G designation..."""
    import pandas as pd
    from astropy.time import Time
    rows = []
    for line in open(path):
        if not line.strip():
            continue
        toks = line.split()
        # tokens: packed [fragment] year month dayfrac q e omega Omega i [epoch] H G desig...
        # (fragment rows have an extra letter token; some rows have a blank epoch field)
        packed = toks[0]; i = 1
        if i < len(toks) and not (len(toks[i]) == 4 and toks[i].isdigit()):
            packed = packed + toks[i]; i += 1
        y = int(toks[i]); mo = int(toks[i+1]); dfrac = float(toks[i+2]); i += 3
        q = float(toks[i]); e = float(toks[i+1]); om = float(toks[i+2]); Om = float(toks[i+3]); inc = float(toks[i+4]); i += 5
        epoch = ""
        if i < len(toks) and len(toks[i]) == 8 and toks[i].isdigit() and toks[i].startswith("20"):
            epoch = toks[i]; i += 1
        H = G = np.nan
        try:
            H = float(toks[i]); G = float(toks[i+1]); i += 2
        except Exception:
            pass
        desig = ""
        for j, t in enumerate(toks):
            if j < i: continue
            if "/" in t:
                # designation + following name tokens up to the reference token(s) at line end:
                # keep tokens until a token that looks like a reference (MPC/MPEC/number-list start after the name)
                parts = [t]
                for t2 in toks[j+1:]:
                    if t2.startswith("(") and not parts[-1].startswith("("):
                        parts.append(t2)
                        if t2.endswith(")"):
                            break
                        continue
                    if parts[-1].startswith("(") and not parts[-1].endswith(")"):
                        parts.append(t2)
                        if t2.endswith(")"):
                            break
                        continue
                    if t2.startswith("MPC") or t2.startswith("MPEC") or t2[0].isdigit():
                        break
                    parts.append(t2)
                desig = " ".join(parts)
                break
        if not desig and i < len(toks):
            desig = toks[i]
        t_peri = Time(f"{y:04d}-{mo:02d}-01T00:00:00", scale="tt").mjd + (dfrac - 1.0)
        rows.append(dict(packed=packed, desig=desig, t_peri_mjd=t_peri,
                         q=q, e=e, omega=om, Omega=Om, inc=inc, epoch=epoch, H=H, G=G))
    df = pd.DataFrame(rows)
    comets = [Comet(r.packed, r.desig, r.t_peri_mjd, r.q, r.e, r.omega, r.Omega, r.inc, r.epoch, r.H, r.G)
              for r in df.itertuples()]
    return df, comets

def observe(comet, t_obs_tdb_mjd, R_obs_helio_au):
    """Light-time-corrected apparent position from heliocentric observer.
    t_obs_tdb_mjd: scalar/array observer times; R_obs: (3,) or (N,3) au heliocentric equatorial.
    Returns dict with ra,dec (deg), r_helio (au au), delta (au), state at emission r,v (equatorial helio)."""
    t_obs = np.atleast_1d(np.asarray(t_obs_tdb_mjd, float))
    R = np.asarray(R_obs_helio_au, float)
    if R.ndim == 1:
        R = np.broadcast_to(R, (len(t_obs), 3))
    r0 = np.broadcast_to(comet.r0, (len(t_obs), 3)); v0 = np.broadcast_to(comet.v0, (len(t_obs), 3))
    lt = np.zeros(len(t_obs))
    r = v = None
    for _ in range(4):
        r, v = kepler(r0, v0, (t_obs - lt) - comet.t0)
        delta_vec = r - R; delta = np.linalg.norm(delta_vec, axis=1); lt = delta / CLIGHT
    u = delta_vec / delta[:, None]
    ra = np.degrees(np.arctan2(u[:, 1], u[:, 0])) % 360
    dec = np.degrees(np.arcsin(np.clip(u[:, 2], -1, 1)))
    return dict(ra=ra, dec=dec, delta=delta, r_helio=np.linalg.norm(r, axis=1), r_emit=r, v_emit=v)

def apparent_rate(comet, t_obs_tdb_mjd, R_obs_helio_au, V_obs_helio_au=None):
    """rate (E,N arcsec/h), solar elongation (deg), anti-solar PA (deg, E of N), motion PA."""
    o = observe(comet, t_obs_tdb_mjd, R_obs_helio_au)
    R = np.asarray(R_obs_helio_au, float)
    if R.ndim == 1:
        R = np.broadcast_to(R, (len(o["ra"]), 3))
    r = o["r_emit"]; v = o["v_emit"]
    sun_dir = -R / np.linalg.norm(R, axis=1, keepdims=True)          # observer->Sun unit
    los = (r - R); los = los / np.linalg.norm(los, axis=1, keepdims=True)
    elong = np.degrees(np.arccos(np.clip((los * sun_dir).sum(1), -1, 1)))
    a, d = np.radians(o["ra"]), np.radians(o["dec"])
    e_vec = np.c_[-np.sin(a), np.cos(a), np.zeros_like(a)]
    n_vec = np.c_[-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)]
    rateE = rateN = pa_motion = pa_anti = None
    if V_obs_helio_au is not None:
        V = np.asarray(V_obs_helio_au, float)
        if V.ndim == 1:
            V = np.broadcast_to(V, (len(o["ra"]), 3))
        rel = v - V
        rdot = (rel * los).sum(1); perp = (rel - rdot[:, None] * los) / o["delta"][:, None]
        rateE = (perp * e_vec).sum(1) * RATE; rateN = (perp * n_vec).sum(1) * RATE
        pa_motion = np.degrees(np.arctan2(rateE, rateN)) % 360
    anti = -sun_dir  # observer->anti-sun direction (approx tail direction for dust/ion from comet: away from Sun as seen)
    # project anti-sun direction onto sky at comet: use direction from comet away from Sun = (r - 0)/|r| approx same PA
    tail_dir = (r / np.linalg.norm(r, axis=1, keepdims=True))
    pa_anti = np.degrees(np.arctan2((tail_dir * e_vec).sum(1), (tail_dir * n_vec).sum(1))) % 360
    return dict(ra=o["ra"], dec=o["dec"], delta=o["delta"], r_helio=o["r_helio"] if "r_helio" in o else np.linalg.norm(r, axis=1),
                elong=elong, rateE=rateE, rateN=rateN, pa_motion=pa_motion, pa_antisolar=pa_anti,
                r_emit=r, v_emit=v)

# ---------------- geometry (adapted from code/transients/tlib.py) ----------------
ARC = 3600.0
def tan_project(ra, dec, ra0, dec0):
    ra = np.radians(np.asarray(ra, float)); dec = np.radians(np.asarray(dec, float))
    a0 = math.radians(ra0); d0 = math.radians(dec0)
    c = math.sin(d0) * np.sin(dec) + math.cos(d0) * np.cos(dec) * np.cos(ra - a0)
    xi = np.cos(dec) * np.sin(ra - a0) / c
    eta = (math.cos(d0) * np.sin(dec) - math.sin(d0) * np.cos(dec) * np.cos(ra - a0)) / c
    return np.degrees(xi) * ARC, np.degrees(eta) * ARC

def inside_margin(px, py, poly, margin_arcsec):
    c = poly.mean(0); ok = np.ones(len(np.atleast_1d(px)), bool)
    px = np.atleast_1d(px); py = np.atleast_1d(py)
    for i in range(len(poly)):
        a = poly[i]; b = poly[(i + 1) % len(poly)]
        n = np.array([-(b[1] - a[1]), b[0] - a[0]]); nn = np.hypot(*n)
        if nn == 0:
            continue
        n = n / nn
        if np.dot(c - a, n) < 0:
            n = -n
        ok &= ((px - a[0]) * n[0] + (py - a[1]) * n[1]) >= margin_arcsec
    return ok

def point_poly_dist_arcsec(x, y, poly):
    """distance (arcsec) from point(s) to convex polygon (0 if inside). poly (N,2) arcsec."""
    x = np.atleast_1d(np.asarray(x, float)); y = np.atleast_1d(np.asarray(y, float))
    inside = inside_margin(x, y, poly, 0.0)
    d = np.full(len(x), np.inf)
    for i in range(len(poly)):
        a = poly[i]; b = poly[(i + 1) % len(poly)]; ab = b - a; L2 = ab @ ab
        t = np.clip(((x - a[0]) * ab[0] + (y - a[1]) * ab[1]) / L2, 0, 1) if L2 > 0 else np.zeros_like(x)
        d = np.minimum(d, np.hypot(x - (a[0] + t * ab[0]), y - (a[1] + t * ab[1])))
    return np.where(inside, 0.0, d)

def point_segment_dist(x, y, a, b):
    ab = b - a; L2 = ab @ ab
    if L2 == 0:
        return np.hypot(x - a[0], y - a[1])
    t = np.clip(((np.asarray(x) - a[0]) * ab[0] + (np.asarray(y) - a[1]) * ab[1]) / L2, 0, 1)
    return np.hypot(x - (a[0] + t * ab[0]), y - (a[1] + t * ab[1]))

def parse_sregion(s):
    v = np.array(str(s).replace("POLYGON ICRS", "").split(), float).reshape(-1, 2)
    return v

def poly_area_deg2(poly_ra_dec):
    """spherical-ish area (deg2) via tangent plane at centroid."""
    ra0, dec0 = poly_ra_dec[:, 0].mean(), poly_ra_dec[:, 1].mean()
    x, y = tan_project(poly_ra_dec[:, 0], poly_ra_dec[:, 1], ra0, dec0)
    x = x / 3600.0; y = y / 3600.0
    return abs(0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))

def unit_vec(ra_deg, dec_deg):
    a, d = np.radians(np.asarray(ra_deg, float)), np.radians(np.asarray(dec_deg, float))
    return np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]).T if np.ndim(ra_deg) else np.array([math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d)])

def sep_deg(ra1, dec1, ra2, dec2):
    a, d, a0, d0 = map(np.radians, (ra1, dec1, ra2, dec2))
    return np.degrees(np.arccos(np.clip(np.sin(d) * np.sin(d0) + np.cos(d) * np.cos(d0) * np.cos(a - a0), -1, 1)))

# ---------------- Horizons daily Earth/Sun barycentric states ----------------
def horizons_vectors_daily(command_center, jd_start, jd_end_inclusive, step_days=1.0):
    """Sequential Horizons VECTORS (barycentric km, km/s) at daily TDB JDs. Returns (jd array, pos_km (N,3), vel (N,3))."""
    import requests, time
    jds = np.arange(jd_start, jd_end_inclusive + 0.5 * step_days, step_days)
    vals = []
    for i0 in range(0, len(jds), 25):   # Horizons truncates long TLISTs (observed: 80 of 94 rows); chunk sequentially
        chunk = jds[i0:i0 + 25]
        tlist = ",".join("%.5f" % j for j in chunk)
        r = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api",
                         params=dict(format="text", COMMAND=command_center, OBJ_DATA="NO", MAKE_EPHEM="YES",
                                     EPHEM_TYPE="VECTORS", CENTER="'500@0'", TLIST=tlist, REF_PLANE="FRAME",
                                     REF_SYSTEM="ICRF", VEC_TABLE="2", OUT_UNITS="KM-S", CSV_FORMAT="YES"),
                         headers=UA, timeout=300)
        r.raise_for_status()
        s = r.text
        block = s[s.index("$$SOE") + 5:s.index("$$EOE")].strip().splitlines()
        for ln in block:
            p = [x.strip() for x in ln.split(",")]
            vals.append([float(x) for x in p[2:8]])
        if len(jds) > 25:
            time.sleep(1)
    vals = np.array(vals)
    if len(vals) != len(jds):
        raise RuntimeError(f"Horizons {command_center}: {len(vals)} rows for {len(jds)} JDs")
    return jds, vals[:, :3], vals[:, 3:]

def interp_state(jds, pos, vel, jd_query):
    """linear interp of position (km), velocity evaluated as interp of vel. jd_query array."""
    jd_query = np.asarray(jd_query, float)
    p = np.array([np.interp(jd_query, jds, pos[:, k]) for k in range(3)]).T
    v = np.array([np.interp(jd_query, jds, vel[:, k]) for k in range(3)]).T
    return p, v

def load_daily_states(mjd_min, mjd_max, cache=WORK + "/horizons_daily_earth_sun.json"):
    """Earth & Sun barycentric daily states (au, au/d) over [mjd_min-2, mjd_max+2], cached."""
    import datetime
    lo = math.floor(mjd_min) - 2; hi = math.ceil(mjd_max) + 2
    key = f"{lo}_{hi}"
    data = {}
    if os.path.exists(cache):
        data = json.load(open(cache))
    if key not in data:
        jd0 = lo + 2400000.5; jd1 = hi + 2400000.5
        je, pe, ve = horizons_vectors_daily("'399'", jd0, jd1, 1.0)
        js, ps, vs = horizons_vectors_daily("'10'", jd0, jd1, 1.0)
        data[key] = dict(jd=je.tolist(), earth_km=pe.tolist(), earth_v=ve.tolist(),
                         sun_km=ps.tolist(), sun_v=vs.tolist(), fetched=datetime.datetime.utcnow().isoformat() + "Z")
        os.makedirs(os.path.dirname(cache), exist_ok=True)
        json.dump(data, open(cache, "w"))
        print(f"cached Horizons daily states {key}")
    d = data[key]
    return (np.array(d["jd"]), np.array(d["earth_km"]), np.array(d["earth_v"]),
            np.array(d["sun_km"]), np.array(d["sun_v"]))

def screen_roman_bary_au(jd_tdb, daily):
    """Screen observer: Earth barycentre + 0.0100 au anti-sunward, at TDB JD array. Returns (pos_au, vel_au_d) barycentric."""
    jds, pe, ve, ps, vs = daily
    pos_e, vel_e = interp_state(jds, pe, ve, jd_tdb)
    pos_s, vel_s = interp_state(jds, ps, vs, jd_tdb)
    d = pos_e - pos_s; dn = np.linalg.norm(d, axis=1, keepdims=True); u = d / dn
    # velocity of the offset point: Earth vel + 0.01au * d/dt(u); approximate with Earth-Sun relative vel projected
    vrel = vel_e - vel_s
    udot = (vrel - u * (vrel * u).sum(1, keepdims=True)) / dn
    pos = (pos_e + 0.0100 * AU_KM * u) / AU_KM
    vel = (vel_e + 0.0100 * AU_KM * udot) / 86400.0 / AU_KM
    return pos, vel, (pos_e / AU_KM), (pos_s / AU_KM)

if __name__ == "__main__":
    # round-trip test: elements -> perihelion state -> elements
    r, v = state_at_perihelion(1.3, 0.7, 80.0, 12.0, 250.0)
    a, e, i, q = elements_from_state(r, v)
    print("roundtrip a,e,i,q =", a, e, i, q, "expected q=1.3 e=0.7 i=12")
    assert abs(q[0] - 1.3) < 1e-9 and abs(e[0] - 0.7) < 1e-9 and abs(i[0] - 12.0) < 1e-6
    # hyperbolic round trip
    r, v = state_at_perihelion(0.8, 1.05, 200.0, 100.0, 30.0)
    a, e, i, q = elements_from_state(r, v)
    print("hyperbolic a,e,i,q =", a, e, i, q)
    assert abs(q[0] - 0.8) < 1e-9 and abs(e[0] - 1.05) < 1e-9
    print("cometlib self-test PASS")
