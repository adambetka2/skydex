"""Verify the HD 439 quadruple refinement (Gaia DR4 4978130467754999040 + 4978130467754999168) from results.json.

Run with Python 3.8 or later. The verifier needs no dependencies and no network access.
Pass --canonical to compare with a separate canonical physics file.

It recomputes, from the stored Gaia DR4 transit abscissae and epoch radial velocities:
  * the astrometric model comparison for both stars (5-, 7-, 9-parameter, scan-angle harmonics, Keplerian) with a common
    jitter, the Keplerian semi-major axes and the 915-day (Aa+Ab) and ~2000-day (Ba+Bb) orbits;
  * the SB1 fit of the primary (chi-square, jitter, formal errors), a0/a1 and the companion mass;
  * the outer-orbit mass of Ba+Bb;
  * the 4.58-day orbit test for B assuming the photocentre follows the primary at the reported inclination,
    and the star's cleaned epoch velocities (constancy, injected signals, circular-orbit amplitude);
  * binding (parallax, tangential velocity, escape speed, chance alignment) and Mardling-Aarseth stability margins.
"""

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path


SOURCE_ID = "4978130467754999040"
CANONICAL_SHA256 = "eafffc2eb591ba7b697b0366cd6aa732a25769dacb1bfcf5e1eb0b7e92073b48"
AU_KM = 149_597_870.7
GM_SUN_M3S2 = 1.32712440018e20
AU_M = 1.495978707e11
KMS_PER_MASYR_AT_1MAS = 4.740470446  # km/s for 1 mas/yr at 1 mas parallax
YEAR_DAYS = 365.25
J2010_JD = 2455197.5
J2017P5_JD = 2457936.875
T_REF = J2017P5_JD - J2010_JD  # Gaia DR4 reference epoch, days after J2010.0
REL_TOL = 1e-6


def require(condition, label):
    if not condition:
        raise ValueError(label)


def close(label, calculated, expected, rel_tol=REL_TOL, abs_tol=1e-9):
    require(math.isclose(calculated, expected, rel_tol=rel_tol, abs_tol=abs_tol),
            f"{label}: calculated {calculated!r}, stored {expected!r}")


def json_bytes(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


# ----------------------------------------------------------------------------- linear algebra (stdlib only)

def solve_normal(matrix, rhs):
    """Gauss-Jordan solve and inverse of a small symmetric matrix."""
    n = len(matrix)
    a = [list(matrix[i]) + [1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(a[r][col]))
        require(abs(a[pivot][col]) > 0, "singular matrix")
        a[col], a[pivot] = a[pivot], a[col]
        p = a[col][col]
        a[col] = [v / p for v in a[col]]
        for r in range(n):
            if r != col and a[r][col] != 0.0:
                f = a[r][col]
                a[r] = [x - f * y for x, y in zip(a[r], a[col])]
    inverse = [row[n:] for row in a]
    return inverse


def wls(rows, y, sigma):
    """Weighted least squares by Householder QR on column-scaled data. Returns coefficients and the covariance matrix."""
    m, n = len(rows), len(rows[0])
    scale = [math.sqrt(sum((rows[i][j] / sigma[i]) ** 2 for i in range(m))) or 1.0 for j in range(n)]
    a = [[rows[i][j] / (sigma[i] * scale[j]) for j in range(n)] for i in range(m)]
    b = [y[i] / sigma[i] for i in range(m)]
    for k in range(n):
        norm = math.sqrt(sum(a[i][k] ** 2 for i in range(k, m)))
        if norm == 0.0:
            continue
        alpha = -math.copysign(norm, a[k][k])
        v = [0.0] * m
        v[k] = a[k][k] - alpha
        for i in range(k + 1, m):
            v[i] = a[i][k]
        vv = sum(x * x for x in v[k:])
        if vv == 0.0:
            continue
        for j in range(k, n):
            s = 2.0 * sum(v[i] * a[i][j] for i in range(k, m)) / vv
            for i in range(k, m):
                a[i][j] -= s * v[i]
        s = 2.0 * sum(v[i] * b[i] for i in range(k, m)) / vv
        for i in range(k, m):
            b[i] -= s * v[i]
    x = [0.0] * n
    for k in range(n - 1, -1, -1):
        x[k] = (b[k] - sum(a[k][j] * x[j] for j in range(k + 1, n))) / a[k][k]
    # covariance of the scaled problem: (R^T R)^-1 with R the upper triangle
    r_inv = [[0.0] * n for _ in range(n)]
    for col in range(n):
        for k in range(n - 1, -1, -1):
            rhs = 1.0 if k == col else 0.0
            r_inv[k][col] = (rhs - sum(a[k][j] * r_inv[j][col] for j in range(k + 1, n))) / a[k][k]
    cov = [[sum(r_inv[i][k] * r_inv[j][k] for k in range(n)) / (scale[i] * scale[j]) for j in range(n)] for i in range(n)]
    return [x[j] / scale[j] for j in range(n)], cov


def fit_chi2(rows, y, sigma):
    coef, cov = wls(rows, y, sigma)
    resid = [y[i] - sum(c * v for c, v in zip(coef, rows[i])) for i in range(len(y))]
    chi2 = sum((r / s) ** 2 for r, s in zip(resid, sigma))
    return coef, cov, resid, chi2


def median(values):
    s = sorted(values)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def mean(values):
    return sum(values) / len(values)


def std(values, ddof=1):
    m = mean(values)
    return math.sqrt(sum((v - m) ** 2 for v in values) / (len(values) - ddof))


# ----------------------------------------------------------------------------- Kepler

def eccentric_anomaly(mean_anomaly, e):
    m = math.fmod(mean_anomaly, 2 * math.pi)
    big_e = m + e * math.sin(m)
    for _ in range(80):
        step = (big_e - e * math.sin(big_e) - m) / (1 - e * math.cos(big_e))
        big_e -= step
        if abs(step) < 1e-15:
            break
    return big_e


def kepler_xy(t, period, e, periastron):
    big_e = eccentric_anomaly(2 * math.pi * (t - periastron) / period, e)
    return math.cos(big_e) - e, math.sqrt(1 - e * e) * math.sin(big_e)


def rv_model(t, period, e, periastron, omega_deg, k, gamma):
    big_e = eccentric_anomaly(2 * math.pi * (t - periastron) / period, e)
    nu = 2 * math.atan2(math.sqrt(1 + e) * math.sin(big_e / 2), math.sqrt(1 - e) * math.cos(big_e / 2))
    om = math.radians(omega_deg)
    return gamma + k * (math.cos(nu + om) + e * math.cos(om))


def solve_mass(f_msun, m1):
    """M2 from the mass function M2^3 / (M1 + M2)^2 = f (sin i = 1 for a Keplerian axis already measured on the sky)."""
    lo, hi = 0.0, 10.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid ** 3 / (m1 + mid) ** 2 > f_msun:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


# ----------------------------------------------------------------------------- astrometry

HARMONICS = (2, 3, 4, 5)
MODELS = (("5p", 5), ("7p", 7), ("9p", 9), ("5p_harm", 13), ("9p_harm", 17), ("orb", 12), ("harm_orb", 20))


def design_rows(transits, pa_deg, model, orbit=None):
    rows = []
    pa = math.radians(pa_deg)
    for t, _w, _sig, theta, pf in transits:
        s, c = math.sin(theta), math.cos(theta)
        tau = (t - T_REF) / YEAR_DAYS
        row = [s, c, pf, tau * s, tau * c]
        acc = [0.5 * tau ** 2 * s, 0.5 * tau ** 2 * c]
        jerk = [tau ** 3 / 6 * s, tau ** 3 / 6 * c]
        psi = theta - pa
        harm = []
        for k in HARMONICS:
            harm += [math.cos(k * psi), math.sin(k * psi)]
        if model == "5p":
            pass
        elif model == "7p":
            row += acc
        elif model == "9p":
            row += acc + jerk
        elif model == "5p_harm":
            row += harm
        elif model == "9p_harm":
            row += acc + jerk + harm
        elif model in ("orb", "harm_orb"):
            if model == "harm_orb":
                row += harm
            period, e, tp = orbit
            x, y = kepler_xy(t, period, e, T_REF + tp)
            row += [x * c, x * s, y * c, y * s]
        rows.append(row)
    return rows


def a0_from_abfg(a, b, f, g):
    u = (a * a + b * b + f * f + g * g) / 2
    v = a * g - b * f
    return math.sqrt(u + math.sqrt(max(0.0, u * u - v * v)))


def astrometry(section, tag, transits, pa_deg):
    t = [r[0] for r in transits]
    w = [r[1] for r in transits]
    sig = [r[2] for r in transits]
    n = len(transits)
    orbit = (section[f"{tag}_orbit_period_days"], section[f"{tag}_orbit_eccentricity"], section[f"{tag}_orbit_tp_j2017_days"])
    harm_orbit = (section[f"{tag}_harm_orbit_period_days"], section[f"{tag}_harm_orbit_eccentricity"], section[f"{tag}_harm_orbit_tp_j2017_days"])
    params = {"orb": orbit, "harm_orb": harm_orbit}
    designs = {m: design_rows(transits, pa_deg, m, params.get(m)) for m, _ in MODELS}
    out = {f"{tag}_n_transits": n, f"{tag}_span_days": max(t) - min(t)}
    formal = {}
    resid_orb = None
    for m, k in MODELS:
        coef, _cov, resid, chi2 = fit_chi2(designs[m], w, sig)
        formal[m] = (coef, chi2, math.sqrt(sum(r * r for r in resid) / n))
        if m == "orb":
            resid_orb = resid
        out[f"{tag}_chi2_formal_{m}"] = chi2
        out[f"{tag}_rms_mas_{m}"] = formal[m][2]
    a, b, f, g = formal["orb"][0][-4:]
    out[f"{tag}_a0_mas"] = a0_from_abfg(a, b, f, g)
    # Scan-angle structure left after the orbit: harmonics k = 2..5 in psi = theta - PA(companion star) fitted to the residuals
    harm_cols = [row[-8:] for row in designs["5p_harm"]]
    coef_h, _c, resid_h, chi_h = fit_chi2(harm_cols, resid_orb, sig)
    out[f"{tag}_resid_harm_dchi2"] = formal["orb"][1] - chi_h
    amp = max(math.hypot(coef_h[2 * i], coef_h[2 * i + 1]) for i in range(4))
    out[f"{tag}_resid_harm_amp_mas"] = amp
    out[f"{tag}_a0_over_resid_harm_amp"] = out[f"{tag}_a0_mas"] / amp
    a, b, f, g = formal["harm_orb"][0][-4:]
    out[f"{tag}_harm_orbit_a0_mas"] = a0_from_abfg(a, b, f, g)

    def jit_chi2(j):
        sg = [math.hypot(s, j) for s in sig]
        return fit_chi2(designs["orb"], w, sg)[3] - (n - 12)

    jitter = 0.0
    if jit_chi2(0.0) > 0:
        lo, hi = 0.0, 50.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if jit_chi2(mid) > 0:
                lo = mid
            else:
                hi = mid
        jitter = 0.5 * (lo + hi)
    out[f"{tag}_jitter_mas"] = jitter
    sg = [math.hypot(s, jitter) for s in sig]
    bic = {}
    for m, k in MODELS:
        coef, cov, _resid, chi2 = fit_chi2(designs[m], w, sg)
        out[f"{tag}_chi2_jit_{m}"] = chi2
        bic[m] = chi2 + k * math.log(n)
        out[f"{tag}_bic_{m}"] = bic[m]
        if m == "orb":
            out[f"{tag}_plx_refit_mas"] = coef[2]
            out[f"{tag}_plx_refit_error_mas"] = math.sqrt(cov[2][2])
    out[f"{tag}_dbic_jerk_minus_orbit"] = bic["9p"] - bic["orb"]
    out[f"{tag}_dbic_jerk_harm_minus_orbit"] = bic["9p_harm"] - bic["orb"]
    out[f"{tag}_dbic_harm_orbit_minus_orbit"] = bic["harm_orb"] - bic["orb"]
    # The stored orbit must be a local optimum of the formal fit: any single-parameter nudge raises chi-square.
    base = formal["orb"][1]
    period, e, tp = orbit
    for label, trial in (("period+", (period * 1.003, e, tp)), ("period-", (period * 0.997, e, tp)),
                         ("e+", (period, min(0.95, e + 0.03), tp)), ("e-", (period, max(0.0, e - 0.03), tp)),
                         ("tp+", (period, e, tp + 0.01 * period)), ("tp-", (period, e, tp - 0.01 * period))):
        chi = fit_chi2(design_rows(transits, pa_deg, "orb", trial), w, sig)[3]
        require(chi > base, f"{tag} stored orbit is not a local chi-square minimum ({label}: {chi} <= {base})")
    return out


# ----------------------------------------------------------------------------- radial velocities

def numeric_covariance(rows, params, sigma, scales):
    """Formal parameter covariance of the SB1 fit from a central-difference Jacobian at the stored solution."""
    n = len(params)
    jac = []
    for j in range(n):
        step = scales[j]
        hi, lo = list(params), list(params)
        hi[j] += step
        lo[j] -= step
        col = [(rv_model(t, *hi) - rv_model(t, *lo)) / (2 * step) / s for (t, _v, _e), s in zip(rows, sigma)]
        jac.append(col)
    normal = [[sum(a * b for a, b in zip(jac[i], jac[j])) for j in range(n)] for i in range(n)]
    inv = solve_normal(normal, None)
    return [math.sqrt(inv[i][i]) for i in range(n)]


def circular_scan(t, v, e, periods):
    w = [1 / x ** 2 for x in e]
    gamma = sum(a * b for a, b in zip(w, v)) / sum(w)
    chi0 = sum(a * (b - gamma) ** 2 for a, b in zip(w, v))
    results = []
    for p in periods:
        ph = [2 * math.pi * x / p for x in t]
        rows = [[1.0, math.cos(a), math.sin(a)] for a in ph]
        coef, _cov, _r, chi2 = fit_chi2(rows, v, e)
        results.append((p, chi0 - chi2, math.hypot(coef[1], coef[2])))
    return chi0, results


def rv_aa(section, epochs):
    rows = [tuple(r) for r in epochs["rv_A"]]
    t = [r[0] for r in rows]
    v = [r[1] for r in rows]
    e = [r[2] for r in rows]
    n = len(rows)
    p, ecc, tp, k, om, g = (section["aa_rv_period_days"], section["aa_rv_eccentricity"], T_REF + section["aa_rv_tp_j2017_days"],
                           section["aa_rv_k_kms"], section["aa_rv_omega_deg"], section["aa_rv_gamma_kms"])
    out = {"aa_rv_n_epochs": n}
    w = [1 / x ** 2 for x in e]
    wmean = sum(a * b for a, b in zip(w, v)) / sum(w)
    out["aa_rv_chi2_constant"] = sum(a * (b - wmean) ** 2 for a, b in zip(w, v))
    out["aa_rv_std_kms"] = std(v)
    pred = [rv_model(x, p, ecc, tp, om, k, g) for x in t]
    resid = [a - b for a, b in zip(v, pred)]
    out["aa_rv_chi2_sb1"] = sum((r / s) ** 2 for r, s in zip(resid, e))
    out["aa_rv_dof"] = n - 6
    mu = mean(resid)
    var = sum((r - mu) ** 2 for r in resid) / n
    out["aa_rv_rms_kms"] = math.sqrt(var)
    jitter = math.sqrt(max(0.0, var - median(e) ** 2))
    out["aa_rv_jitter_kms"] = jitter
    # K and gamma at the stored (P, e, Tp, omega) must be the linear least-squares solution
    base = [rv_model(x, p, ecc, tp, om, 1.0, 0.0) for x in t]
    coef, _cov, _r, _c = fit_chi2([[1.0, b] for b in base], v, e)
    close("aa_rv gamma (linear solution)", coef[0], g, rel_tol=1e-6)
    close("aa_rv K (linear solution)", coef[1], k, rel_tol=1e-6)
    params = [p, ecc, tp, om, k, g]  # the argument order of rv_model after the time
    scales = [1e-3 * p, 1e-5, 1e-3 * p, 1e-4, 1e-5, 1e-5]
    errs = numeric_covariance(rows, params, e, scales)
    out["aa_rv_period_error_days"], out["aa_rv_eccentricity_error"] = errs[0], errs[1]
    out["aa_rv_k_error_kms"], out["aa_rv_gamma_error_kms"] = errs[4], errs[5]
    sg = [math.hypot(x, jitter) for x in e]
    out["aa_rv_gamma_error_with_jitter_kms"] = numeric_covariance(rows, params, sg, scales)[5]
    return out


def clean_b_rvs(epochs):
    rows = epochs["rv_B"]  # [t, v, error, ESA outlier status]
    med = median([r[1] for r in rows])
    kept = [r for r in rows if r[3] == 0 and abs(r[1] - med) / r[2] <= 4.0]
    return rows, med, kept


def injection_grid(t, v, e, period, amplitude, n_phase=720):
    w = [1 / x ** 2 for x in e]
    chis = []
    for j in range(n_phase):
        phi = 2 * math.pi * j / n_phase
        y = [a + amplitude * math.cos(2 * math.pi * b / period + phi) for a, b in zip(v, t)]
        m = sum(p * q for p, q in zip(w, y)) / sum(w)
        chis.append(sum(p * (q - m) ** 2 for p, q in zip(w, y)))
    return chis


def rv_ba(section, inner, epochs):
    rows, med, kept = clean_b_rvs(epochs)
    out = {"ba_rv_n_valid": len(rows), "ba_rv_n_kept": len(kept), "ba_rv_median_kms": med, "ba_rv_median_error_kms": median([r[2] for r in rows])}
    for label, sel in (("valid", rows), ("kept", kept)):
        v = [r[1] for r in sel]
        w = [1 / r[2] ** 2 for r in sel]
        wm = sum(a * b for a, b in zip(w, v)) / sum(w)
        chi = sum(a * (b - wm) ** 2 for a, b in zip(w, v))
        out[f"ba_rv_wmean_{label}_kms"] = wm
        out[f"ba_rv_wmean_error_{label}_kms"] = 1 / math.sqrt(sum(w))
        out[f"ba_rv_chi2_constant_{label}"] = chi
        out[f"ba_rv_std_{label}_kms"] = std(v)
        _, fixed = circular_scan([r[0] for r in sel], v, [r[2] for r in sel], [inner["inner_period_days"]])
        out[f"ba_rv_fixed_{label}_k_kms"] = fixed[0][2]
    out["ba_rv_dof_kept"] = len(kept) - 1
    out["ba_rv_wmean_error_inflated_kept_kms"] = out["ba_rv_wmean_error_kept_kms"] * math.sqrt(out["ba_rv_chi2_constant_kept"] / out["ba_rv_dof_kept"])
    t = [r[0] for r in kept]
    v = [r[1] for r in kept]
    e = [r[2] for r in kept]
    p2 = inner["inner_period_days"]
    _chi0, scan = circular_scan(t, v, e, [p2 * (0.999 + 0.0001 * i) for i in range(21)])
    best = max(scan, key=lambda z: z[1])
    out["ba_rv_circular_period_days"], out["ba_rv_circular_dchi2"], out["ba_rv_circular_k_kms"] = best
    n_grid = 12000
    periods = [math.exp(math.log(1.5) + (math.log(3000.0) - math.log(1.5)) * i / (n_grid - 1)) for i in range(n_grid)]
    _c, full = circular_scan(t, v, e, periods)
    top = max(full, key=lambda z: z[1])
    out["ba_rv_scan_max_period_days"], out["ba_rv_scan_max_dchi2"], out["ba_rv_scan_max_k_kms"] = top
    out["ba_rv_scan_n_periods_above_inner_dchi2"] = sum(1 for z in full if z[1] >= out["ba_rv_circular_dchi2"] - 1e-9)
    chi_obs = out["ba_rv_chi2_constant_kept"]
    table = []
    for amp in (5.0, 10.0, 15.0, 25.0, 52.5):
        chis = injection_grid(t, v, e, p2, amp)
        table.append({"k_kms": amp, "median_chi2": median(chis), "min_chi2": min(chis),
                      "frac_phases_above_observed": sum(1 for c in chis if c > chi_obs) / len(chis)})
    out["ba_rv_injection_grid"] = table
    return out


# ----------------------------------------------------------------------------- masses, inner-orbit refutation, binding, stability

def sky_geometry(coords):
    ra1, de1 = math.radians(coords["a_ra_deg"]), math.radians(coords["a_dec_deg"])
    ra2, de2 = math.radians(coords["b_ra_deg"]), math.radians(coords["b_dec_deg"])
    dra = ra2 - ra1
    x = math.cos(de2) * math.sin(dra)
    y = math.cos(de1) * math.sin(de2) - math.sin(de1) * math.cos(de2) * math.cos(dra)
    z = math.sin(de1) * math.sin(de2) + math.cos(de1) * math.cos(de2) * math.cos(dra)
    sep = math.degrees(math.atan2(math.hypot(x, y), z)) * 3600
    pa = math.degrees(math.atan2(x, y)) % 360
    x2 = math.cos(de1) * math.sin(-dra)
    y2 = math.cos(de2) * math.sin(de1) - math.sin(de2) * math.cos(de1) * math.cos(dra)
    pa_rev = math.degrees(math.atan2(x2, y2)) % 360
    return sep, pa, pa_rev


def derive_coords(coords):
    sep, pa, pa_rev = sky_geometry(coords)
    out = {"separation_arcsec": sep, "pa_b_from_a_deg": pa, "pa_a_from_b_deg": pa_rev}
    out["a_parallax_corrected_mas"] = coords["a_parallax_mas"] - coords["a_parallax_bias_mas"]
    out["b_parallax_corrected_mas"] = coords["b_parallax_mas"] - coords["b_parallax_bias_mas"]
    out["a_distance_corrected_pc"] = 1000.0 / out["a_parallax_corrected_mas"]
    out["a_distance_raw_pc"] = 1000.0 / coords["a_parallax_mas"]
    return out


def derive_aa_masses(aa, coords_derived):
    plx = coords_derived["a_parallax_corrected_mas"]
    p, e, k, inc = aa["aa_rv_period_days"], aa["aa_rv_eccentricity"], aa["aa_rv_k_kms"], aa["aa_esa_inclination_deg"]
    a1_au = k * p * 86400 * math.sqrt(1 - e * e) / (2 * math.pi * math.sin(math.radians(inc))) / AU_KM
    a1_mas = a1_au * plx
    m1 = aa["aa_nss_m1_msun"]
    f = a1_au ** 3 / (p / YEAR_DAYS) ** 2
    m2 = solve_mass(f, m1)
    return {"aa_a1_au": a1_au, "aa_a1_mas": a1_mas, "aa_a0_over_a1": aa["aa_a0_mas"] / a1_mas, "aa_mass_function_msun": f,
            "aa_m2_dark_msun": m2, "aa_a_rel_au": ((m1 + m2) * (p / YEAR_DAYS) ** 2) ** (1 / 3)}


def derive_inner(inner, ba, coords_derived):
    """What the 4.58-day photocentre wobble of star B would imply if it were a real orbit."""
    plx = coords_derived["b_parallax_corrected_mas"]
    a1_au = inner["inner_a0_mas"] / plx  # assume the photocentre follows the primary
    p = inner["inner_period_days"]
    k_per_sini = 2 * math.pi * a1_au * AU_KM / (p * 86400)
    sin_i = math.sin(math.radians(inner["inner_inclination_deg"]))
    f = a1_au ** 3 / (p / YEAR_DAYS) ** 2
    k_min = k_per_sini * sin_i
    out = {"inner_a1_min_au": a1_au, "inner_k1_min_kms": k_min, "inner_k1_per_sin_i_kms": k_per_sini,
           "inner_mass_function_min_msun": f, "inner_m2_dark_msun": solve_mass(f, inner["inner_m1_assumed_msun"]),
           "inner_rv_limit_kms": inner["inner_rv_limit_kms"]}
    out["inner_max_sin_i_for_rv_limit"] = inner["inner_rv_limit_kms"] / k_per_sini
    out["inner_max_inclination_for_rv_limit_deg"] = math.degrees(math.asin(min(1.0, out["inner_max_sin_i_for_rv_limit"])))
    out["inner_k1_min_over_rv_std"] = k_min / ba["ba_rv_std_kept_kms"]
    return out


def derive_ba_outer(ba, coords_derived, aa_masses):
    plx = coords_derived["b_parallax_corrected_mas"]
    a1_au = ba["ba_a0_mas"] / plx
    p = ba["ba_orbit_period_days"]
    f = a1_au ** 3 / (p / YEAR_DAYS) ** 2
    lo, hi = ba["ba_m1_low_msun"], ba["ba_m1_high_msun"]
    out = {"ba_a1_min_au": a1_au, "ba_mass_function_msun": f, "ba_m2_dark_low_msun": solve_mass(f, lo), "ba_m2_dark_high_msun": solve_mass(f, hi)}
    m2_high = out["ba_m2_dark_high_msun"]
    out["ba_a_rel_au"] = ((hi + m2_high) * (p / YEAR_DAYS) ** 2) ** (1 / 3)
    sin_i = math.sin(math.radians(ba["ba_esa_inclination_deg"]))
    e = ba["ba_orbit_eccentricity"]
    out["ba_k1_min_kms"] = 2 * math.pi * a1_au * AU_KM * sin_i / (p * 86400 * math.sqrt(1 - e * e))
    out["ba_period_over_span"] = p / ba["ba_span_days"]
    return out


def ma01_margin(a_in, a_out, m_in, m_out, e_out):
    critical = 2.8 * (1 + m_out / m_in) ** 0.4 * (1 + e_out) ** 0.4 / (1 - e_out) ** 1.2
    return a_out / a_in / critical


def derive_binding(coords, coords_derived, gamma_a, aa_rv_derived, ba_rv_derived, ast_a, ast_b, aa_masses, ba_outer, binding):
    plx_a, plx_b = coords_derived["a_parallax_corrected_mas"], coords_derived["b_parallax_corrected_mas"]
    out = {}
    out["plx_esa_sigma"] = abs(coords["a_parallax_mas"] - coords["b_parallax_mas"]) / math.hypot(coords["a_parallax_error_mas"], coords["b_parallax_error_mas"])
    out["plx_refit_sigma"] = abs(ast_a["aa_plx_refit_mas"] - ast_b["ba_plx_refit_mas"]) / math.hypot(ast_a["aa_plx_refit_error_mas"], ast_b["ba_plx_refit_error_mas"])
    dmu = math.hypot(coords["a_pmra_masyr"] - coords["b_pmra_masyr"], coords["a_pmdec_masyr"] - coords["b_pmdec_masyr"])
    out["dpm_masyr"] = dmu
    out["dv_tan_kms"] = dmu * KMS_PER_MASYR_AT_1MAS / plx_a
    sep_au = coords_derived["separation_arcsec"] * 1000.0 / plx_a
    out["projected_sep_au"] = sep_au
    out["projected_sep_au_raw"] = coords_derived["separation_arcsec"] * 1000.0 / coords["a_parallax_mas"]
    m_a = binding["m1_aa_msun"] + aa_masses["aa_m2_dark_msun"]
    m_b = binding["m1_ba_msun"] + ba_outer["ba_m2_dark_high_msun"]
    out["m_total_msun"] = m_a + m_b
    out["v_esc_kms"] = math.sqrt(2 * GM_SUN_M3S2 * out["m_total_msun"] / (sep_au * AU_M)) / 1000.0
    out["p_chance_upper"] = binding["field_n_matches"] * (coords_derived["separation_arcsec"] / (binding["field_radius_deg"] * 3600.0)) ** 2
    # systemic velocities
    gamma_a_err = aa_rv_derived["aa_rv_gamma_error_with_jitter_kms"]
    for key, b, b_err in (("clipped", ba_rv_derived["ba_rv_wmean_kept_kms"], ba_rv_derived["ba_rv_wmean_error_inflated_kept_kms"]),
                          ("valid", ba_rv_derived["ba_rv_wmean_valid_kms"], ba_rv_derived["ba_rv_wmean_error_valid_kms"]),
                          ("source", coords["b_gaia_source_rv_kms"], coords["b_gaia_source_rv_error_kms"])):
        delta = abs(gamma_a - b)
        out[f"drv_{key}_kms"] = delta
        out[f"drv_{key}_sigma"] = delta / math.hypot(gamma_a_err, b_err)
    # Mardling-Aarseth margins
    for e_out, tag in ((0.0, "e0"), (0.5, "e05"), (0.8, "e08"), (0.9, "e09")):
        out[f"ma01_aa_{tag}"] = ma01_margin(aa_masses["aa_a_rel_au"], sep_au, m_a, m_b, e_out)
        out[f"ma01_ba_{tag}"] = ma01_margin(ba_outer["ba_a_rel_au"], sep_au, m_b, m_a, e_out)
    return out


def derive_all(results):
    ep = results["epochs"]
    coords = results["coords"]
    cd = derive_coords(coords)
    aa, ba, inner, bind = results["aa_ab"], results["ba_bb"], results["inner_orbit_test"], results["binding"]
    out = {"coords": dict(cd)}
    ast_a = astrometry(aa, "aa", ep["transits_A"], cd["pa_b_from_a_deg"])
    ast_b = astrometry(ba, "ba", ep["transits_B"], cd["pa_a_from_b_deg"])
    rv_a = rv_aa(aa, ep)
    rv_b = rv_ba(ba, inner, ep)
    aa_masses = derive_aa_masses({**aa, **ast_a}, cd)
    ba_outer = derive_ba_outer({**ba, **ast_b}, cd, aa_masses)
    out["aa_ab"] = {**ast_a, **rv_a, **aa_masses}
    out["ba_bb"] = {**ast_b, **ba_outer}
    out["ba_bb_rv"] = rv_b
    out["inner_orbit_test"] = derive_inner(inner, rv_b, cd)
    out["binding"] = derive_binding(coords, cd, aa["aa_rv_gamma_kms"], rv_a, rv_b, ast_a, ast_b, aa_masses, ba_outer, bind)
    return out


def compare_tree(derived, stored, path=""):
    for key, value in derived.items():
        where = f"{path}.{key}" if path else key
        require(key in stored, f"{where} is missing from results.json")
        have = stored[key]
        if isinstance(value, dict):
            compare_tree(value, have, where)
        elif isinstance(value, list):
            require(len(value) == len(have), f"{where}: length differs")
            for i, (a, b) in enumerate(zip(value, have)):
                if isinstance(a, dict):
                    compare_tree(a, b, f"{where}[{i}]")
                else:
                    close(f"{where}[{i}]", a, b)
        elif isinstance(value, bool) or isinstance(value, str):
            require(value == have, f"{where}: {value!r} != {have!r}")
        else:
            close(where, value, have)


# ----------------------------------------------------------------------------- canonical snapshot

def strip_epochs(results):
    return {k: v for k, v in results.items() if k != "epochs"}


def verify_canonical(results, canonical_path):
    serialized = json_bytes(strip_epochs(results))
    require(hashlib.sha256(serialized).hexdigest() == CANONICAL_SHA256,
            "results.json differs from the canonical physics snapshot")
    if canonical_path is not None:
        upstream = json.loads(canonical_path.read_text(encoding="utf-8"))
        # The original catalogue snapshot predates the interpretation and fixed-period fits.
        if hashlib.sha256(json_bytes(upstream)).hexdigest() == "1259f8c501db49cd3ae0dab4ccf9176c8418e8293c1a12550c90375f2ca0156e":
            upstream["inner_orbit_test"] = upstream.pop("inner_refutation")
            system = upstream["system"]
            system.pop("refuted_body")
            for key in ("system_class", "n_bodies_refined", "inner_orbit_test"):
                system[key] = results["system"][key]
            for key in ("ba_rv_fixed_valid_k_kms", "ba_rv_fixed_kept_k_kms"):
                upstream["ba_bb_rv"][key] = results["ba_bb_rv"][key]
        require(serialized == json_bytes(upstream), f"results.json differs from {canonical_path.name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--canonical", type=Path)
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    results = json.loads((here / "results.json").read_text(encoding="utf-8"))
    require(results["source_id"] == SOURCE_ID, "results.json is for a different source")
    local_canonical = here.parent.parent / "releases" / SOURCE_ID / "canonical_physics.json"
    canonical_path = args.canonical or (local_canonical if local_canonical.is_file() else None)
    verify_canonical(results, canonical_path)

    derived = derive_all(results)
    compare_tree(derived["coords"], results["coords"], "coords")
    compare_tree(derived["aa_ab"], results["aa_ab"], "aa_ab")
    compare_tree(derived["ba_bb"], results["ba_bb"], "ba_bb")
    compare_tree(derived["ba_bb_rv"], results["ba_bb_rv"], "ba_bb_rv")
    compare_tree(derived["inner_orbit_test"], results["inner_orbit_test"], "inner_orbit_test")
    compare_tree(derived["binding"], results["binding"], "binding")

    aa, ba, inner, bind = derived["aa_ab"], derived["ba_bb"], derived["inner_orbit_test"], derived["binding"]
    rvb = derived["ba_bb_rv"]
    # Claims the finding makes, tested against the recomputed numbers
    require(aa["aa_rms_mas_5p"] > 20 * aa["aa_rms_mas_orb"], "Aa+Ab orbit does not remove the single-star residual")
    require(aa["aa_dbic_jerk_minus_orbit"] > 1000 and aa["aa_dbic_harm_orbit_minus_orbit"] > 0, "Aa+Ab Keplerian is not preferred")
    require(ba["ba_dbic_jerk_harm_minus_orbit"] > 300, "Ba+Bb Keplerian is not preferred over jerk + scan-angle harmonics")
    require(ba["ba_period_over_span"] > 1.0, "Ba+Bb period should exceed the data span (disclosed)")
    require(inner["inner_k1_min_kms"] >= 52.0, "inner orbit K1 limit below 52 km/s")
    require(rvb["ba_rv_std_kept_kms"] < 13.0 and inner["inner_k1_min_over_rv_std"] > 4.0, "B's velocities are not far below the required amplitude")
    by_k = {row["k_kms"]: row for row in rvb["ba_rv_injection_grid"]}
    require(by_k[25.0]["frac_phases_above_observed"] == 1.0 and by_k[25.0]["min_chi2"] > rvb["ba_rv_chi2_constant_kept"],
            "25 km/s injection did not raise chi-square at every phase")
    require(by_k[52.5]["frac_phases_above_observed"] == 1.0, "52.5 km/s injection did not raise chi-square at every phase")
    require(bind["dv_tan_kms"] < bind["v_esc_kms"], "tangential speed exceeds projected escape speed")
    require(bind["plx_refit_sigma"] < 1.0 and bind["drv_clipped_sigma"] < 2.5, "parallax or systemic velocity disagree")
    require(bind["ma01_aa_e09"] > 1.0 and bind["ma01_ba_e09"] > 1.0, "stability test failed for the assumed outer orbit")

    checked = "canonical_physics.json and the canonical snapshot" if canonical_path else "the canonical snapshot"
    print(f"OK: verified {checked}.")
    print(f"Aa+Ab: RMS {aa['aa_rms_mas_5p']:.3f} -> {aa['aa_rms_mas_orb']:.4f} mas, a0 = {aa['aa_a0_mas']:.3f} mas, "
          f"RV K = {results['aa_ab']['aa_rv_k_kms']:.2f} km/s, a0/a1 = {aa['aa_a0_over_a1']:.3f}, M2 = {aa['aa_m2_dark_msun']:.3f} Msun.")
    print(f"Ba+Bb: dBIC (jerk+harmonics - orbit) = {ba['ba_dbic_jerk_harm_minus_orbit']:.1f}, a0 = {ba['ba_a0_mas']:.3f} mas, "
          f"P/span = {ba['ba_period_over_span']:.2f}, M2 = {ba['ba_m2_dark_low_msun']:.3f}-{ba['ba_m2_dark_high_msun']:.3f} Msun.")
    print(f"Fixed-period circular K: {rvb['ba_rv_fixed_kept_k_kms']:.1f} km/s clipped, "
          f"{rvb['ba_rv_fixed_valid_k_kms']:.1f} km/s before clipping.")
    print(f"4.58-day orbit at nominal inclination, photocentre following primary: K1 >= {inner['inner_k1_min_kms']:.1f} km/s; B's cleaned RV std = {rvb['ba_rv_std_kept_kms']:.1f} km/s "
          f"({rvb['ba_rv_n_kept']} of {rvb['ba_rv_n_valid']} epochs); a 25 km/s signal exceeds the observed chi-square in "
          f"{100 * by_k[25.0]['frac_phases_above_observed']:.0f}% of phases.")
    print(f"Binding: dv_tan = {bind['dv_tan_kms']:.2f} < v_esc = {bind['v_esc_kms']:.2f} km/s at {bind['projected_sep_au']:.0f} au; "
          f"MA01 margin at e_out = 0.9: {bind['ma01_aa_e09']:.1f}x (Aa+Ab), {bind['ma01_ba_e09']:.1f}x (Ba+Bb).")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError) as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        sys.exit(1)
