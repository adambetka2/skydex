"""Helpers for the second-epoch work on SH-R1020-007 (C scripts): two-body propagation, orbit family of a short arc, apparent
positions from a moving observer, Roman's state from exposure metadata, footprints.
kepler, basis, state_from_obs, predict and elements are copied from code/movers/l2lib.py (same project, another task) so that this
directory is self-contained; nothing here writes outside work/satellite/.
Units: au, days, ICRF equatorial axes, heliocentric. Sky angles in degrees; rates in arcsec/hour (E = RA*cos(Dec), N = Dec)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ.setdefault(_v, "1")
import re, warnings, numpy as np
warnings.simplefilter("ignore")
from astropy.utils import iers
iers.conf.auto_download = False; iers.conf.auto_max_age = None
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel, solar_system_ephemeris
AU = 149597870.7; MU = 0.01720209895 ** 2; CLIGHT = 173.1446326847; RATE = 206264.806 / 24.0     # rad/day -> arcsec/h

def _stumpff(z):
    C = np.empty_like(z); S = np.empty_like(z); p = z > 1e-6; n = z < -1e-6; o = ~(p | n)
    sz = np.sqrt(z[p]); C[p] = (1 - np.cos(sz)) / z[p]; S[p] = (sz - np.sin(sz)) / sz ** 3
    sn = np.sqrt(-z[n]); C[n] = (np.cosh(sn) - 1) / -z[n]; S[n] = (np.sinh(sn) - sn) / sn ** 3
    C[o] = 0.5 - z[o] / 24; S[o] = 1 / 6.0 - z[o] / 120
    return C, S

def kepler(r0, v0, dt, mu=MU):
    """two-body propagation by universal variables; r0, v0: (N,3); dt: (N,) days (may be negative). returns r, v"""
    r0 = np.atleast_2d(r0).astype(float); v0 = np.atleast_2d(v0).astype(float); dt = np.broadcast_to(np.asarray(dt, float), (len(r0),)).copy()
    r0n = np.linalg.norm(r0, axis=1); vr0 = (r0 * v0).sum(1) / r0n; alpha = 2 / r0n - (v0 * v0).sum(1) / mu; sm = np.sqrt(mu)
    chi = sm * np.abs(alpha) * dt
    chi = np.where(np.abs(alpha) < 1e-9, sm * dt / r0n, chi)
    for _ in range(80):
        z = alpha * chi ** 2; C, S = _stumpff(z)
        F = r0n * vr0 / sm * chi ** 2 * C + (1 - alpha * r0n) * chi ** 3 * S + r0n * chi - sm * dt
        dF = r0n * vr0 / sm * chi * (1 - z * S) + (1 - alpha * r0n) * chi ** 2 * C + r0n
        step = F / dF; chi = chi - step
        if np.nanmax(np.abs(step)) < 1e-11: break
    z = alpha * chi ** 2; C, S = _stumpff(z)
    f = 1 - chi ** 2 / r0n * C; g = dt - chi ** 3 * S / sm; r = f[:, None] * r0 + g[:, None] * v0; rn = np.linalg.norm(r, axis=1)
    fd = sm / (rn * r0n) * (alpha * chi ** 3 * S - chi); gd = 1 - chi ** 2 / rn * C
    return r, fd[:, None] * r0 + gd[:, None] * v0

def basis(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    n = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]); e = np.array([-np.sin(a), np.cos(a), 0.0]); nn = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    return n, e, nn

def state_from_obs(ra, dec, rateE, rateN, delta, rdot, R, V):
    """heliocentric state at emission time from an observation (ra, dec deg; rates arcsec/h; delta au; rdot au/d) made from the
    heliocentric observer state R, V. Vectorised over delta/rdot/rates. Emission time = t_obs - delta/c."""
    n, e, nn = basis(ra, dec); delta = np.asarray(delta, float)
    r = R[None, :] + delta[:, None] * n[None, :]
    v = V[None, :] + np.asarray(rdot)[:, None] * n[None, :] + (delta * np.asarray(rateE) / RATE)[:, None] * e[None, :] + (delta * np.asarray(rateN) / RATE)[:, None] * nn[None, :]
    return r, v

def predict(r, v, t_emit0, t1, R1, V1):
    """apparent (light-time corrected) position and rate at observer time t1 [MJD] from heliocentric observer state R1, V1.
    r, v: state at emission times t_emit0 [MJD array]. returns ra, dec (deg), rateE, rateN (arcsec/h), delta (au), rdot (au/d)"""
    lt = np.linalg.norm(r - R1[None, :], axis=1) / CLIGHT
    for _ in range(3):
        rr, vv = kepler(r, v, (t1 - lt) - t_emit0); d = rr - R1[None, :]; delta = np.linalg.norm(d, axis=1); lt = delta / CLIGHT
    u = d / delta[:, None]; dec = np.degrees(np.arcsin(u[:, 2])); ra = np.degrees(np.arctan2(u[:, 1], u[:, 0])) % 360
    rel = vv - V1[None, :]; rdot = (rel * u).sum(1); perp = (rel - rdot[:, None] * u) / delta[:, None]
    a, dd = np.radians(ra), np.radians(dec); e = np.c_[-np.sin(a), np.cos(a), np.zeros_like(a)]; nn = np.c_[-np.sin(dd) * np.cos(a), -np.sin(dd) * np.sin(a), np.cos(dd)]
    return ra, dec, (perp * e).sum(1) * RATE, (perp * nn).sum(1) * RATE, delta, rdot

def elements(r, v, mu=MU):
    """a (au), e, i (deg, ecliptic), q (au) from heliocentric equatorial state vectors (N,3)"""
    eps = np.radians(23.4392911); Rm = np.array([[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]])
    r = np.atleast_2d(r) @ Rm.T; v = np.atleast_2d(v) @ Rm.T; rn = np.linalg.norm(r, axis=1); v2 = (v * v).sum(1)
    a = 1 / (2 / rn - v2 / mu); h = np.cross(r, v); ev = np.cross(v, h) / mu - r / rn[:, None]; e = np.linalg.norm(ev, axis=1)
    inc = np.degrees(np.arccos(h[:, 2] / np.linalg.norm(h, axis=1)))
    return a, e, inc, a * (1 - e)

# ---------------------------------------------------------------- observers (astropy's built-in ephemeris; no download)
def sun_bary(mjd_utc):
    """barycentric state of the Sun (au, au/d) at UTC MJD (scalar or array)"""
    t = Time(np.atleast_1d(mjd_utc), format="mjd", scale="utc")
    with solar_system_ephemeris.set("builtin"): p, v = get_body_barycentric_posvel("sun", t)
    return p.xyz.to_value("au").T, v.xyz.to_value("au/d").T
def earth_helio(mjd_utc):
    """heliocentric state of the Earth's centre (au, au/d) at UTC MJD (array) -> (N,3), (N,3)"""
    t = Time(np.atleast_1d(mjd_utc), format="mjd", scale="utc")
    with solar_system_ephemeris.set("builtin"):
        p, v = get_body_barycentric_posvel("earth", t); ps, vs = get_body_barycentric_posvel("sun", t)
    return (p.xyz - ps.xyz).to_value("au").T, (v.xyz - vs.xyz).to_value("au/d").T
def l2_approx(mjd_utc):
    """Earth's centre displaced 0.01 au away from the Sun: a stand-in for Roman (true offset up to about 0.005 au from this point)"""
    R, V = earth_helio(mjd_utc); return R * (1 + 0.01 / np.linalg.norm(R, axis=1))[:, None], V
def wcs_meta(path):
    """mid-exposure MJD (UTC), ephemeris MJD, Roman barycentric r (km), v (km/s), detector footprints, exposure time, filter, from a level-2 wcs file"""
    import asdf
    with asdf.open(path) as af:
        m = af["roman"]["meta"]; e = m["ephemeris"]; t0 = Time(str(m["exposure"]["start_time"])); t1 = Time(str(m["exposure"]["end_time"]))
        return dict(start=float(t0.mjd), mid=float((t0 + (t1 - t0) / 2).mjd), eph=float(e["time"]), r=[float(e["spatial_x"]), float(e["spatial_y"]), float(e["spatial_z"])], v=[float(e["velocity_x"]), float(e["velocity_y"]), float(e["velocity_z"])],
                    s_region=str(m["wcsinfo"]["s_region"]), exptime=float(m["exposure"]["effective_exposure_time"]), filt=str(m["instrument"]["optical_element"]), ra_ref=float(m["wcsinfo"]["ra_ref"]), dec_ref=float(m["wcsinfo"]["dec_ref"]), roll_ref=float(m["wcsinfo"]["roll_ref"]))
def roman_helio(meta, mjd_utc):
    """Roman heliocentric state (au, au/d) at UTC MJD, extrapolated linearly from the exposure's ephemeris record"""
    dt = (mjd_utc - meta["eph"]) * 86400.0; rs, vs = sun_bary(mjd_utc)
    return (np.array(meta["r"]) + np.array(meta["v"]) * dt) / AU - rs[0], np.array(meta["v"]) * 86400.0 / AU - vs[0]

# ---------------------------------------------------------------- sky geometry
def tangent(ra, dec, ra0, dec0):
    """gnomonic projection (deg): xi east, eta north"""
    a = np.radians(np.asarray(ra) - ra0); d = np.radians(dec); d0 = np.radians(dec0); c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a)
    return np.degrees(np.cos(d) * np.sin(a) / c), np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a)) / c)
def sep_deg(ra, dec, ra0, dec0):
    a = np.radians(np.asarray(ra) - ra0); d = np.radians(dec); d0 = np.radians(dec0)
    return np.degrees(np.arccos(np.clip(np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a), -1, 1)))
def polygon(s_region):
    """corner list [(ra, dec), ...] from an 'POLYGON ICRS ra dec ra dec ...' string"""
    v = [float(x) for x in re.findall(r"[-+0-9.eE]+", s_region.split("ICRS")[-1])]; return list(zip(v[0::2], v[1::2]))
def inside(ra, dec, poly):
    """points (deg arrays) inside a small spherical polygon (tangent plane about its mean corner)"""
    from matplotlib.path import Path
    pr = np.array(poly); ra0 = float(np.degrees(np.arctan2(np.sin(np.radians(pr[:, 0])).mean(), np.cos(np.radians(pr[:, 0])).mean()))); dec0 = float(pr[:, 1].mean())
    ok = sep_deg(ra, dec, ra0, dec0) < 5.0; out = np.zeros(len(np.atleast_1d(ra)), bool)
    if ok.any():
        px, py = tangent(pr[:, 0], pr[:, 1], ra0, dec0); x, y = tangent(np.asarray(ra)[ok], np.asarray(dec)[ok], ra0, dec0); out[ok] = Path(np.c_[px, py]).contains_points(np.c_[x, y])
    return out
def ellipse(ra, dec, w=None):
    """weighted mean position and 1-sigma ellipse of a point cloud: ra0, dec0, semi-major, semi-minor (deg), angle of the major axis (deg east of north)"""
    w = np.ones(len(ra)) if w is None else np.asarray(w, float); w = w / w.sum(); u = np.c_[np.cos(np.radians(dec)) * np.cos(np.radians(ra)), np.cos(np.radians(dec)) * np.sin(np.radians(ra)), np.sin(np.radians(dec))]
    m = (u * w[:, None]).sum(0); m /= np.linalg.norm(m); ra0 = np.degrees(np.arctan2(m[1], m[0])) % 360; dec0 = np.degrees(np.arcsin(m[2])); x, y = tangent(ra, dec, ra0, dec0)
    C = np.cov(np.c_[x, y].T, aweights=w); val, vec = np.linalg.eigh(C); a = np.sqrt(val[1]); b = np.sqrt(max(val[0], 0)); pa = np.degrees(np.arctan2(vec[0, 1], vec[1, 1])) % 180
    return ra0, dec0, a, b, pa
def area95(ra, dec, w=None, frac=0.95, nb=40):
    """area (deg2) of the densest cells holding `frac` of the weight, on an nb x nb grid along the principal axes over +-4 sigma"""
    w = np.ones(len(ra)) if w is None else np.asarray(w, float); w = w / w.sum(); ra0, dec0, a, b, pa = ellipse(ra, dec, w); x, y = tangent(ra, dec, ra0, dec0); t = np.radians(pa)
    u = x * np.sin(t) + y * np.cos(t); v = x * np.cos(t) - y * np.sin(t); a = max(a, 1e-9); b = max(b, 1e-9)
    H, _, _ = np.histogram2d(u, v, bins=nb, range=[[-4 * a, 4 * a], [-4 * b, 4 * b]], weights=w); h = np.sort(H.ravel())[::-1]; k = int(np.searchsorted(np.cumsum(h), frac * H.sum())) + 1
    return k * (8 * a / nb) * (8 * b / nb)

def kep_elements(r, v, mu=MU):
    """heliocentric ecliptic J2000 elements from equatorial state vectors (N,3): a (au), e, i, node, argument of perihelion, mean anomaly (deg); elliptic orbits only"""
    eps = np.radians(23.4392911); Rm = np.array([[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]])
    r = np.atleast_2d(r) @ Rm.T; v = np.atleast_2d(v) @ Rm.T; rn = np.linalg.norm(r, axis=1); v2 = (v * v).sum(1); a = 1 / (2 / rn - v2 / mu)
    h = np.cross(r, v); hn = np.linalg.norm(h, axis=1); ev = np.cross(v, h) / mu - r / rn[:, None]; e = np.linalg.norm(ev, axis=1); inc = np.arccos(h[:, 2] / hn)
    nv = np.c_[-h[:, 1], h[:, 0], np.zeros(len(h))]; nn = np.linalg.norm(nv, axis=1); node = np.arctan2(nv[:, 1], nv[:, 0]) % (2 * np.pi)
    argp = np.arccos(np.clip((nv * ev).sum(1) / (nn * e), -1, 1)); argp = np.where(ev[:, 2] < 0, 2 * np.pi - argp, argp)
    nu = np.arccos(np.clip((ev * r).sum(1) / (e * rn), -1, 1)); nu = np.where((r * v).sum(1) < 0, 2 * np.pi - nu, nu)
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2)); M = (E - e * np.sin(E)) % (2 * np.pi)
    return a, e, np.degrees(inc), np.degrees(node), np.degrees(argp), np.degrees(M)
def state_from_kep(a, e, inc, node, argp, M, mu=MU):
    """inverse of kep_elements (scalars or arrays, degrees) -> equatorial heliocentric r, v"""
    a, e, inc, node, argp, M = [np.atleast_1d(np.asarray(x, float)) for x in (a, e, inc, node, argp, M)]; i_, O, w, M = np.radians(inc), np.radians(node), np.radians(argp), np.radians(M); E = M.copy()
    for _ in range(100): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    x = a * (np.cos(E) - e); y = a * np.sqrt(1 - e * e) * np.sin(E); rn = a * (1 - e * np.cos(E)); vx = -np.sqrt(mu * a) * np.sin(E) / rn; vy = np.sqrt(mu * a * (1 - e * e)) * np.cos(E) / rn
    cO, sO, cw, sw, ci, si = np.cos(O), np.sin(O), np.cos(w), np.sin(w), np.cos(i_), np.sin(i_)
    P = np.c_[cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si]; Q = np.c_[-cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si]
    r = x[:, None] * P + y[:, None] * Q; v = vx[:, None] * P + vy[:, None] * Q; eps = np.radians(23.4392911); Rm = np.array([[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]])
    return r @ Rm, v @ Rm
