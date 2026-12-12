"""Verify Gaia DR4 3363580037019496576 (BD+20 1726) from the epoch data in results.json.

Run with Python 3.8 or later. The verifier needs no dependencies or network access.
Pass --canonical to compare with a separate canonical physics file.

It recomputes, from the Gaia DR4 transits and epoch velocities stored in results.json:
the single-star versus Keplerian astrometric fits, the period profile and bootstrap summaries,
the radial-velocity amplitude, the photocentre-to-primary orbit ratio a0/a1, the companion masses,
the single-dwarf and dwarf-pair light budgets, the white-dwarf temperature limits, the 2MASS
long-baseline position and the 2027 observing ephemeris.
"""

import argparse
import hashlib
import json
import math
from datetime import datetime, timedelta, timezone
from pathlib import Path


SOURCE_ID = "3363580037019496576"
CANONICAL_SHA256 = "a676965a0c41ceb3d38efbfdb2091ecd1ed75fc72de2240a53316dd7b5106351"
AU_KM = 149_597_870.7
DAY_SECONDS = 86_400
YEAR_DAYS = 365.25
J2010_JD = 2455197.5
J2017P5_JD = 2457936.875
T_REF = J2017P5_JD - J2010_JD  # Gaia DR4 reference epoch in days after J2010.0
GM_SUN = 1.32712440018e20
PLANCK, LIGHT, BOLTZMANN = 6.62607015e-34, 2.99792458e8, 1.380649e-23
R_SUN_M, PARSEC_M = 6.957e8, 3.0856775814913673e16
PERCENTILES = (2.5, 16, 50, 84, 97.5)


def require(condition, label):
    if not condition:
        raise ValueError(label)


def check(label, calculated, expected, *, rel_tol=1e-8, abs_tol=1e-8):
    require(math.isclose(calculated, expected, rel_tol=rel_tol, abs_tol=abs_tol),
            f"{label}: calculated {calculated}, expected {expected}")


def check_list(label, calculated, expected, **kw):
    require(len(calculated) == len(expected), f"{label}: length mismatch")
    for i, (a, b) in enumerate(zip(calculated, expected)):
        check(f"{label}[{i}]", a, b, **kw)


def json_bytes(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def verify_canonical(results, canonical_path):
    fit = results["astrometry_fit"]
    require(fit["chi2_dof_orbit"] == fit["chi2_dof_catalogue_orbit_fixed"],
            "Skydex's chi2_dof_orbit must refer to the catalogue orbit held fixed")
    # The canonical chi2_dof_orbit field refers to the free orbit.
    canonical = {**results, "astrometry_fit": {**fit, "chi2_dof_orbit": fit["chi2_dof_free_orbit"]}}
    serialized = json_bytes(canonical)
    require(hashlib.sha256(serialized).hexdigest() == CANONICAL_SHA256, "results.json differs from the canonical physics snapshot")
    if canonical_path is not None:
        upstream = json.loads(Path(canonical_path).read_text(encoding="utf-8"))
        require(serialized == json_bytes(upstream), f"results.json differs from {canonical_path}")


# ----------------------------------------------------------------------------- numerics

def dot(left, right):
    require(len(left) == len(right), "Length mismatch")
    return math.fsum(a * b for a, b in zip(left, right))


def weighted_fit(design, observations, sigma):
    """Weighted least squares by modified Gram-Schmidt QR. Returns coefficients, residuals and the inverse normal matrix diagonal."""
    orthonormal, triangular, projected = [], [], []
    weighted = [y / s for y, s in zip(observations, sigma)]
    for column in design:
        basis = [c / s for c, s in zip(column, sigma)]
        factors = []
        for unit in orthonormal:
            projection = dot(basis, unit)
            factors.append(projection)
            basis = [x - projection * u for x, u in zip(basis, unit)]
        norm = math.sqrt(dot(basis, basis))
        require(norm > 1e-12, "Rank-deficient design")
        unit = [x / norm for x in basis]
        orthonormal.append(unit)
        triangular.append([*factors, norm])
        projected.append(dot(weighted, unit))
    k = len(design)
    coefficients = projected[:]
    for i in reversed(range(k)):
        tail = math.fsum(triangular[j][i] * coefficients[j] for j in range(i + 1, k))
        coefficients[i] = (projected[i] - tail) / triangular[i][i]
    residuals = [y - dot(coefficients, list(row)) for y, row in zip(observations, zip(*design))]
    # inverse of R (upper triangular, R[i][j] = triangular[j][i]) for the covariance diagonal
    rinv = [[0.0] * k for _ in range(k)]
    for i in reversed(range(k)):
        rinv[i][i] = 1.0 / triangular[i][i]
        for j in range(i + 1, k):
            rinv[i][j] = -math.fsum(triangular[m][i] * rinv[m][j] for m in range(i + 1, j + 1)) / triangular[i][i]
    variances = [math.fsum(rinv[i][j] ** 2 for j in range(i, k)) for i in range(k)]
    return coefficients, residuals, variances


def rms(values):
    return math.sqrt(dot(values, values) / len(values))


def chi2(values, sigma):
    return math.fsum((value / error) ** 2 for value, error in zip(values, sigma))


def percentile(values, q):
    """numpy.percentile with linear interpolation."""
    ordered = sorted(values)
    position = (len(ordered) - 1) * q / 100.0
    low = math.floor(position)
    high = min(low + 1, len(ordered) - 1)
    return ordered[low] + (ordered[high] - ordered[low]) * (position - low)


def percentiles(values):
    return [percentile(values, q) for q in PERCENTILES]


def jd_to_utc(jd_tcb):
    jd_utc = jd_tcb - (69.184 + 25.0) / 86400.0
    return (datetime(2000, 1, 1, 12, tzinfo=timezone.utc) + timedelta(days=jd_utc - 2451545.0)).strftime("%Y-%m-%dT%H:%M:%SZ")


# ----------------------------------------------------------------------------- orbit model

def eccentric_anomaly(time, period, eccentricity, periastron):
    mean = math.remainder(math.tau * (time - periastron) / period, math.tau)
    low, high = mean - eccentricity - 1e-12, mean + eccentricity + 1e-12
    for _ in range(64):
        mid = (low + high) / 2.0
        if mid - eccentricity * math.sin(mid) < mean:
            low = mid
        else:
            high = mid
    return (low + high) / 2.0


def kepler_xy(times, period, e, periastron):
    anomalies = [eccentric_anomaly(t, period, e, periastron) for t in times]
    return [math.cos(E) - e for E in anomalies], [math.sqrt(1 - e ** 2) * math.sin(E) for E in anomalies]


def single_star_columns(times, angles, parallax_factor, order=1):
    s, c = [math.sin(a) for a in angles], [math.cos(a) for a in angles]
    dt = [(t - T_REF) / YEAR_DAYS for t in times]
    columns = [s, c, list(parallax_factor), [u * v for u, v in zip(s, dt)], [u * v for u, v in zip(c, dt)]]
    for power, factorial in ((2, 2), (3, 6))[: order - 1]:
        columns += [[u * v ** power / factorial for u, v in zip(s, dt)], [u * v ** power / factorial for u, v in zip(c, dt)]]
    return columns


def orbital_columns(times, angles, period, e, periastron):
    # Along-scan displacement = cos(scan) * north + sin(scan) * east; A, F are north terms and B, G east terms.
    x, y = kepler_xy(times, period, e, periastron)
    s, c = [math.sin(a) for a in angles], [math.cos(a) for a in angles]
    return [[u * v for u, v in zip(c, x)], [u * v for u, v in zip(s, x)], [u * v for u, v in zip(c, y)], [u * v for u, v in zip(s, y)]]


def campbell(A, B, F, G):
    u = (A * A + B * B + F * F + G * G) / 2
    v = A * G - B * F
    axis = math.sqrt(u + math.sqrt(max(0.0, u * u - v * v)))
    plus, minus = math.atan2(B - F, A + G), math.atan2(-B - F, A - G)
    inc = 2 * math.atan2(math.sqrt(math.hypot(A - G, B + F)), math.sqrt(math.hypot(A + G, B - F)))
    omega, node = (plus + minus) / 2, (plus - minus) / 2
    if node < 0:
        omega, node = omega + math.pi, node + math.pi
    return axis, math.degrees(inc), math.degrees(omega) % 360, math.degrees(node) % 360


def thiele_innes(axis, inc_deg, omega_deg, node_deg):
    w, n, i = (math.radians(v) for v in (omega_deg, node_deg, inc_deg))
    cw, sw, cn, sn, ci = math.cos(w), math.sin(w), math.cos(n), math.sin(n), math.cos(i)
    return [axis * (cw * cn - sw * sn * ci), axis * (cw * sn + sw * cn * ci), axis * (-sw * cn - cw * sn * ci), axis * (-sw * sn + cw * cn * ci)]


def rv_shape(time, period, e, periastron, omega_deg):
    E = eccentric_anomaly(time, period, e, periastron)
    nu = 2 * math.atan2(math.sqrt(1 + e) * math.sin(E / 2), math.sqrt(1 - e) * math.cos(E / 2))
    w = math.radians(omega_deg)
    return math.cos(nu + w) + e * math.cos(w)


def mass_from_function(f, m1):
    m2 = max(f, 0.1)
    for _ in range(200):
        m2 = (f * (m1 + m2) ** 2) ** (1 / 3)
    return m2


def a1_au(k_kms, period_days, e, inc_deg):
    return k_kms * period_days * DAY_SECONDS * math.sqrt(1 - e ** 2) / (math.tau * AU_KM * math.sin(math.radians(inc_deg)))


# ----------------------------------------------------------------------------- checks

def verify_astrometry(data):
    fit, orbit = data["astrometry_fit"], data["orbit"]
    t = fit["transits"]
    times, observed, errors = t["t_days"], t["w_al"], t["sigma_al"]
    angles, parallax_factor = t["scan_angle_rad"], t["parallax_factor_al"]
    n = fit["n_transits"]
    require(n == 65 and all(len(column) == n for column in t.values()), "Transit count mismatch")
    require(fit["transits_ref_epoch_jd_tcb"] == J2010_JD, "Transit times must count from J2010.0")
    base = single_star_columns(times, angles, parallax_factor)

    # Quoted errors: single star, free orbit and the Gaia DR4 AstroSpectroSB1 orbit held fixed
    _, single, _ = weighted_fit(base, observed, errors)
    q = fit["free_orbit_quoted_errors"]
    _, free, _ = weighted_fit(base + orbital_columns(times, angles, q["q_period_days"], q["q_eccentricity"], q["q_periastron_jd_tcb"] - J2010_JD), observed, errors)
    cat = orbit["catalogue"]
    ti = thiele_innes(cat["catalogue_a0_mas"], cat["catalogue_inclination_deg"], cat["catalogue_omega_deg"], cat["catalogue_node_deg"])
    check_list("catalogue Thiele-Innes", ti, [cat["catalogue_thiele_innes_standard_mas"][k] for k in ("cat_A", "cat_B", "cat_F", "cat_G")])
    signal = orbital_columns(times, angles, cat["catalogue_period_days"], cat["catalogue_eccentricity"], cat["catalogue_t_peri_jd_tcb"] - J2010_JD)
    shifted = [w - dot(ti, list(row)) for w, row in zip(observed, zip(*signal))]
    _, fixed, _ = weighted_fit(base, shifted, errors)
    check("single-star RMS", rms(single), fit["rms_single_star_mas"])
    check("Keplerian RMS", rms(free), fit["rms_orbit_mas"])
    check("RMS collapse", rms(single) / rms(free), fit["collapse_factor"])
    check("single-star chi-square/dof", chi2(single, errors) / (n - 5), fit["chi2_dof_single_star"])
    check("Keplerian chi-square", chi2(free, errors), q["q_chi2"])
    check("Keplerian chi-square/dof", chi2(free, errors) / (n - 12), fit["chi2_dof_free_orbit"])
    check("catalogue-orbit RMS", rms(fixed), fit["rms_catalogue_orbit_fixed_mas"])
    check("catalogue-orbit chi-square/dof", chi2(fixed, errors) / (n - 5), fit["chi2_dof_orbit"])

    # Fitted noise floor: model comparison and the adopted orbit
    floor = fit["fitted_noise_floor_mas"]
    sigma = [math.hypot(e, floor) for e in errors]
    f = fit["free_orbit"]
    period, e, peri = f["fit_period_days"], f["fit_eccentricity"], f["fit_periastron_jd_tcb"] - J2010_JD
    coefficients, kepler, _ = weighted_fit(base + orbital_columns(times, angles, period, e, peri), observed, sigma)
    mc = fit["model_comparison_with_noise_floor"]
    bics = {}
    for name, order, k in (("five_param", 1, 5), ("acceleration_7", 2, 7), ("jerk_9", 3, 9)):
        _, resid, _ = weighted_fit(single_star_columns(times, angles, parallax_factor, order), observed, sigma)
        check(f"{name} chi-square", chi2(resid, sigma), mc[f"chi2_{name}"])
        bics[name] = chi2(resid, sigma) + k * math.log(n)
        check(f"{name} BIC", bics[name], mc[f"bic_{name}"])
    kep_chi2 = chi2(kepler, sigma)
    check("Keplerian chi-square at the noise floor", kep_chi2, mc["chi2_keplerian_12"])
    check("Keplerian chi-square (orbit record)", kep_chi2, f["fit_chi2_with_noise_floor"])
    check("Keplerian chi2/dof ~ 1 at the noise floor", kep_chi2 / (n - 12), 1.0, rel_tol=2e-3)
    kep_bic = kep_chi2 + 12 * math.log(n)
    check("Keplerian BIC", kep_bic, mc["bic_keplerian_12"])
    check("delta BIC (acceleration)", bics["acceleration_7"] - kep_bic, mc["delta_bic_acceleration_minus_keplerian"])
    check("delta BIC (jerk)", bics["jerk_9"] - kep_bic, mc["delta_bic_jerk_minus_keplerian"])
    require(min(bics["acceleration_7"], bics["jerk_9"]) - kep_bic > 1e5, "Acceleration/jerk models are not excluded")
    for label, value, key in (("parallax", coefficients[2], "fit_parallax_mas"), ("pmra", coefficients[3], "fit_pmra_masyr"),
                              ("pmdec", coefficients[4], "fit_pmdec_masyr")):
        check(f"refit {label}", value, f[key])
    A, B, F, G = coefficients[5:9]
    for key, value in zip("ABFG", (A, B, F, G)):
        check(f"Thiele-Innes {key}", value, orbit["thiele_innes_mas"][key])
    axis, inc, omega, node = campbell(A, B, F, G)
    check("a0", axis, orbit["a0_mas"])
    check("inclination", inc, orbit["inclination_deg"])
    check("astrometric omega", omega, orbit["omega_astrometric_deg"])
    check("astrometric node", node, orbit["node_astrometric_deg"])
    flip = 180.0 if data["rv_validation"]["omega_flipped_from_astrometric"] else 0.0
    check("primary omega (RV branch)", (omega + flip) % 360, orbit["omega_deg"])
    check("primary node (RV branch)", (node + flip) % 360, orbit["pos_ascending_node_deg"])
    check("period", period, orbit["period_days"])
    check("periastron (J2017.5)", f["fit_periastron_jd_tcb"] - J2017P5_JD, orbit["t_peri_tcb_days"])
    tension = {"period": abs(period - cat["catalogue_period_days"]) / cat["catalogue_period_error_days"],
               "eccentricity": abs(e - cat["catalogue_eccentricity"]) / cat["catalogue_eccentricity_error"],
               "a0": abs(axis - cat["catalogue_a0_mas"]) / cat["catalogue_a0_error_mas"],
               "inclination": abs(inc - cat["catalogue_inclination_deg"]) / cat["catalogue_inclination_error_deg"]}
    for row in orbit["refit_minus_catalogue_sigma"]:
        if row["element"] in tension:
            check(f"refit-catalogue tension ({row['element']})", tension[row["element"]], row["tension_sigma"])
    require(orbit["max_refit_catalogue_tension_sigma"] < 1.0, "Refit disagrees with the Gaia catalogue orbit")

    # Period profile: chi-square at each stored (P, e, T_peri), with the noise floor
    profile = orbit["period_profile"]
    chis = []
    for point in profile["profile_points"]:
        _, resid, _ = weighted_fit(base + orbital_columns(times, angles, point["profile_period_days"], point["profile_eccentricity"],
                                                          point["profile_periastron_days_after_j2010"]), observed, sigma)
        check(f"profile chi-square at P = {point['profile_period_days']:.1f}", chi2(resid, sigma), point["profile_chi2"], rel_tol=1e-7)
        chis.append((point["profile_period_days"], point["profile_chi2"]))
    best = min(c for _, c in chis)
    alternative = min((c - best, p) for p, c in chis if abs(p / period - 1) > 0.15)
    check("best alternative period", alternative[1], profile["best_alternative_period_days"])
    check("its delta chi-square", alternative[0], profile["best_alternative_delta_chi2"])
    require(alternative[0] > 1e4, "An alternative period is not excluded")

    # Coverage
    cov = orbit["periastron_coverage"]
    span = max(times) - min(times)
    phases = sorted(((time - peri) / period) % 1.0 for time in times)
    gaps = [b - a for a, b in zip(phases, phases[1:] + [phases[0] + 1.0])]
    near = [min(p, 1 - p) * period for p in phases]
    check("span", span, cov["astrometry_span_days"])
    check("cycles covered", span / period, cov["astrometry_span_cycles"])
    check("largest phase gap", max(gaps), cov["largest_astrometry_phase_gap"])
    require(sum(x <= 60 for x in near) == cov["transits_within_60d_of_periastron"], "Transits within 60 d of periastron")
    require(len({min(int(p * 10), 9) for p in phases}) == cov["phase_deciles_occupied"] == 10, "Phase deciles")

    # Bootstrap summaries
    boot = orbit["bootstrap"]
    draws = boot["draws"]
    require(len(draws["boot_period_days"]) == boot["n_bootstrap"], "Bootstrap size")
    check_list("bootstrap period", percentiles(draws["boot_period_days"]), boot["period_pct_2p5_16_50_84_97p5_days"])
    check_list("bootstrap a0", percentiles(draws["boot_a0_mas"]), boot["a0_pct_2p5_16_50_84_97p5_mas"])
    check_list("bootstrap e", percentiles(draws["boot_eccentricity"]), boot["e_pct_2p5_16_50_84_97p5"])
    check_list("bootstrap inclination", percentiles(draws["boot_inclination_deg"]), boot["inclination_pct_2p5_16_50_84_97p5_deg"])
    check("a0 error (bootstrap half-width)", (percentile(draws["boot_a0_mas"], 84) - percentile(draws["boot_a0_mas"], 16)) / 2, orbit["a0_error_mas"])
    print(f"Astrometry ({n} transits): RMS {rms(single):.3f} -> {rms(free):.4f} mas ({rms(single) / rms(free):.1f}x); "
          f"noise floor {floor:.4f} mas; delta BIC {bics['jerk_9'] - kep_bic:,.0f} vs jerk")
    print(f"Orbit: P = {period:.2f} d, e = {e:.4f}, a0 = {axis:.3f} mas, i = {inc:.2f} deg; "
          f"within {orbit['max_refit_catalogue_tension_sigma']:.2f} sigma of Gaia DR4 AstroSpectroSB1")
    print(f"Period profile: best alternative {alternative[1]:.0f} d loses by delta chi2 = {alternative[0]:,.0f}")
    return dict(period=period, e=e, peri=peri, A=A, B=B, F=F, G=G, axis=axis, inc=inc, pm=(coefficients[3], coefficients[4]))


def verify_rv(data, orb):
    v = data["rv_validation"]
    ep = v["epochs"]
    rows = [(t, x, s) for t, x, s, ok in zip(ep["obs_time_rv"], ep["radial_velocity"], ep["radial_velocity_error"], ep["rv_validity_flag"])
            if ok and all(math.isfinite(z) for z in (t, x, s)) and s > 0]
    require(len(ep["obs_time_rv"]) == v["n_archive_epochs"] and len(rows) == v["n_used_epochs"] == 30, "RV epoch count mismatch")
    require(v["rv_ref_epoch_jd_tcb"] == J2010_JD, "RV times must count from J2010.0")
    t, vel, err = zip(*rows)
    ones = [1.0] * len(t)
    w = [1 / s ** 2 for s in err]
    gamma0 = dot(w, vel) / math.fsum(w)
    check("constant-velocity chi-square", math.fsum(wi * (x - gamma0) ** 2 for wi, x in zip(w, vel)), v["chi2_constant"])
    omega = data["orbit"]["omega_deg"]
    shape = [rv_shape(ti, orb["period"], orb["e"], orb["peri"], omega) for ti in t]
    coef, resid, var = weighted_fit([ones, shape], list(vel), list(err))
    check("K1 (astrometric shape)", coef[1], v["K1_rv_kms"])
    check("K1 error", math.sqrt(var[1]), v["K1_rv_err_kms"], rel_tol=1e-6)
    check("gamma", coef[0], v["gamma_rv_kms"])
    check("RV chi-square", chi2(resid, err), v["chi2_rv_orbit"])
    check("RV RMS", rms(resid), v["rms_rv_orbit_kms"])
    require(coef[1] > 0, "K1 must be positive on the adopted omega branch")
    cat = data["orbit"]["catalogue"]
    cshape = [rv_shape(ti, cat["catalogue_period_days"], cat["catalogue_eccentricity"], cat["catalogue_t_peri_jd_tcb"] - J2010_JD, cat["catalogue_omega_deg"]) for ti in t]
    ccoef, cres, _ = weighted_fit([ones, cshape], list(vel), list(err))
    check("K1 (catalogue shape)", ccoef[1], v["K1_catalogue_shape_kms"])
    check("catalogue-shape chi-square", chi2(cres, err), v["chi2_catalogue_shape"])
    plx = data["coords"]["parallax_corrected_mas"]
    k_dark = math.tau * (orb["axis"] / plx) * AU_KM * math.sin(math.radians(orb["inc"])) / (orb["period"] * DAY_SECONDS * math.sqrt(1 - orb["e"] ** 2))
    check("K1 if dark", k_dark, v["K1_dark_predicted_kms"])
    rest = [x - k_dark * s_ for x, s_ in zip(vel, shape)]
    g = dot(w, rest) / math.fsum(w)
    check("chi-square with K1 fixed dark", math.fsum(wi * (r - g) ** 2 for wi, r in zip(w, rest)), v["chi2_k_fixed_dark"])
    check("delta chi-square dark minus free", v["chi2_k_fixed_dark"] - v["chi2_rv_orbit"], v["delta_chi2_dark_minus_free"])
    o = v["rv_only_orbit"]
    model = [o["rvo_gamma_kms"] + o["rvo_k1_kms"] * rv_shape(ti, o["rvo_period_days"], o["rvo_eccentricity"], o["rvo_periastron_days_after_j2010"], o["rvo_omega_deg"]) for ti in t]
    check("RV-only orbit chi-square", chi2([x - m for x, m in zip(vel, model)], err), o["rvo_chi2"], rel_tol=1e-6)
    print(f"Epoch RVs: {len(t)}/{v['n_archive_epochs']} used; constant chi2 {v['chi2_constant']:,.0f}; "
          f"K1 = {coef[1]:.3f} +- {math.sqrt(var[1]):.3f} km/s (chi2 {chi2(resid, err):.1f}/{len(t) - 2}); dark K1 costs delta chi2 {v['delta_chi2_dark_minus_free']:.2f}")
    print(f"RV-only orbit: P = {o['rvo_period_days']:.0f} +- {o['rvo_period_err_days']:.0f} d, e = {o['rvo_eccentricity']:.3f} +- {o['rvo_eccentricity_err']:.3f}")
    return coef[1], math.sqrt(var[1]), coef[0]


def verify_masses_and_light(data, orb, k1, k1_err):
    coords, ml, dil = data["coords"], data["mass_and_light"], data["photocenter_dilution"]
    orbit = data["orbit"]
    plx, plx_raw = coords["parallax_corrected_mas"], coords["parallax_raw_mas"]
    check("parallax correction", plx_raw - coords["tentative_zero_point_mas"], plx)
    plx_sig = math.hypot(coords["parallax_error_mas"], 0.007)
    check("parallax sigma", plx_sig, coords["parallax_sigma_with_bias_floor_mas"])
    a1 = a1_au(k1, orb["period"], orb["e"], orb["inc"])
    check("a1 (au)", a1, dil["a1_au"])
    check("a0 (au)", orb["axis"] / plx, dil["a0_au"])
    ratio, ratio_raw = orb["axis"] / plx / a1, orb["axis"] / plx_raw / a1
    check("a0/a1", ratio, dil["a0_over_a1"])
    check("a0/a1 raw parallax", ratio_raw, dil["a0_over_a1_raw"])
    a0_err = orbit["a0_error_mas"]
    ratio_err = ratio * math.sqrt((k1_err / k1) ** 2 + (a0_err / orb["axis"]) ** 2 + (plx_sig / plx) ** 2)
    check("a0/a1 error", ratio_err, dil["a0_over_a1_err"], rel_tol=1e-6)
    cat = orbit["catalogue"]
    a1_cat = a1_au(cat["catalogue_k1_kms"], cat["catalogue_period_days"], cat["catalogue_eccentricity"], cat["catalogue_inclination_deg"])
    check("a0/a1 catalogue", cat["catalogue_a0_mas"] / plx / a1_cat, dil["a0_over_a1_catalogue"])

    draws = orbit["bootstrap"]["draws"]
    mcd = ml["monte_carlo"]
    m1 = ml["m1_msun"]
    a1_draws = [a1_au(k, p, e, i) for k, p, e, i in zip(mcd["k1_draws_kms"], draws["boot_period_days"], draws["boot_eccentricity"], draws["boot_inclination_deg"])]
    check_list("a0/a1 Monte Carlo", percentiles([a / p / x for a, p, x in zip(draws["boot_a0_mas"], mcd["parallax_draws_mas"], a1_draws)]),
               dil["a0_over_a1_mc_pct_2p5_16_50_84_97p5"], rel_tol=1e-7)

    year = orb["period"] / YEAR_DAYS
    f_ast = (orb["axis"] / plx) ** 3 / year ** 2
    f_a1 = a1 ** 3 / year ** 2
    check("astrometric mass function", f_ast, ml["f_ast_msun"])
    check("astrometric mass function (raw parallax)", (orb["axis"] / plx_raw) ** 3 / year ** 2, ml["f_ast_raw_msun"])
    check("RV-orbit mass function", f_a1, ml["f_a1_msun"])
    f_spec = orb["period"] * DAY_SECONDS * (k1 * 1e3) ** 3 * (1 - orb["e"] ** 2) ** 1.5 / (math.tau * GM_SUN)
    check("spectroscopic mass function", f_spec, ml["f_spec_msun"])
    m2 = mass_from_function(f_ast, m1)
    check("dark companion mass", m2, ml["m2_dark_msun"])
    check("dark companion mass (raw parallax)", mass_from_function((orb["axis"] / plx_raw) ** 3 / year ** 2, m1), ml["m2_dark_raw_parallax_msun"])
    m2_rv = mass_from_function(f_a1, m1)
    check("RV-inferred companion mass", m2_rv, ml["m2_from_a1_msun"])
    check("companion mass (FLAME M1)", mass_from_function(f_ast, ml["m1_flame_msun"]), ml["m2_dark_flame_m1_msun"])
    check("companion mass (FLAME spectroscopic M1)", mass_from_function(f_ast, ml["m1_flame_spec_msun"]), ml["m2_dark_flame_spec_m1_msun"])
    m2_draws = [mass_from_function((a / p) ** 3 / (per / YEAR_DAYS) ** 2, m) for a, p, per, m in
                zip(draws["boot_a0_mas"], mcd["parallax_draws_mas"], draws["boot_period_days"], mcd["m1_draws_msun"])]
    check_list("dark mass percentiles", percentiles(m2_draws), ml["m2_dark_pct_2p5_16_50_84_97p5"], rel_tol=1e-7)
    m2_rv_draws = [mass_from_function(a ** 3 / (per / YEAR_DAYS) ** 2, m) for a, per, m in zip(a1_draws, draws["boot_period_days"], mcd["m1_draws_msun"])]
    check_list("RV mass percentiles", percentiles(m2_rv_draws), ml["m2_from_a1_pct_2p5_16_50_84_97p5"], rel_tol=1e-7)
    b = m2 / (m1 + m2)
    check("mass fraction", b, ml["mass_fraction_b"])
    check("relative orbit (au)", a1 / b, ml["a_rel_au"])

    # Light budget: companion light fraction from a0/a1, and Mamajek single-dwarf / dwarf-pair predictions
    check("companion G fraction", b * (1 - ratio), dil["companion_g_fraction"])
    beta3 = b * (1 - ratio + 3 * ratio_err)
    check("companion G fraction 3-sigma bound", beta3, dil["companion_g_fraction_3sigma_upper"], rel_tol=1e-6)
    lum = ml["luminous_companion_exclusion"]
    table = sorted((math.log10(r["mam_msun"]), r["mam_m_g"], r["mam_m_ks"]) for r in lum["mamajek_rows"])

    def interp(mass, idx):
        x = math.log10(mass)
        for (x0, *y0), (x1, *y1) in zip(table, table[1:]):
            if x0 <= x <= x1:
                return y0[idx] + (y1[idx] - y0[idx]) * (x - x0) / (x1 - x0)
        raise ValueError("mass outside the dwarf table")
    ph = data["photometry"]
    abs_g = ph["phot_g_mean_mag"] + 5 * math.log10(plx / 100)
    abs_ks = ph["external_sed"]["tmass_k"] + 5 * math.log10(plx / 100)
    check("system M_G", abs_g, lum["abs_g_system"])
    check("system M_Ks", abs_ks, lum["abs_ks_system"])
    mg1, mk1, mg2, mk2 = interp(m2, 0), interp(m2, 1), interp(m2 / 2, 0), interp(m2 / 2, 1)
    check("single dwarf M_G", mg1, lum["single_dwarf_abs_g"])
    check("pair member M_G", mg2, lum["pair_each_abs_g"])
    single_g, single_ks = 10 ** (-0.4 * (mg1 - abs_g)), 10 ** (-0.4 * (mk1 - abs_ks))
    pair_g, pair_ks = 2 * 10 ** (-0.4 * (mg2 - abs_g)), 2 * 10 ** (-0.4 * (mk2 - abs_ks))
    check("single dwarf G fraction", single_g, lum["single_dwarf_g_fraction"])
    check("single dwarf Ks fraction", single_ks, lum["single_dwarf_ks_fraction"])
    check("pair G fraction", pair_g, lum["pair_g_fraction"])
    check("pair Ks fraction", pair_ks, lum["pair_ks_fraction"])
    sep_single = (ratio - (1 - single_g / b)) / ratio_err
    sep_pair = (ratio - (1 - pair_g / b)) / ratio_err
    check("single-dwarf template separation (formal sigma)", sep_single, lum["single_dwarf_separation_sigma"], rel_tol=1e-6)
    check("pair tension (sigma)", sep_pair, lum["pair_separation_sigma"], rel_tol=1e-6)
    check("pair Ks contrast", (mk2 - 2.5 * math.log10(2)) - (abs_ks + 2.5 * math.log10(1 - pair_ks)), lum["pair_delta_ks_mag"])
    require(sep_single > 5 and sep_pair < 3, "Light-budget conclusions changed")
    print(f"a0/a1 = {ratio:.4f} +- {ratio_err:.4f} (corrected parallax), {ratio_raw:.4f} (raw); companion G light < {100 * beta3:.2f}% (3 sigma)")
    print(f"Mass function {f_ast:.5f} Msun; M2 = {m2:.4f} Msun dark, {m2_rv:.4f} Msun from the RV orbit (M1 = {m1:.4f})")
    print(f"Single {m2:.3f} Msun dwarf: G fraction {100 * single_g:.2f}% -> {sep_single:.1f} formal sigma (fixed luminosity); "
          f"pair of {m2 / 2:.3f} Msun dwarfs: {100 * pair_g:.2f}% -> {sep_pair:.1f} sigma (not excluded)")
    return m2, b, beta3


def bb_ab(teff, lam, radius_rsun, dist_pc):
    nu = LIGHT / lam
    b_nu = 2 * PLANCK * nu ** 3 / LIGHT ** 2 / math.expm1(PLANCK * nu / (BOLTZMANN * teff))
    return -2.5 * math.log10(math.pi * b_nu * (radius_rsun * R_SUN_M / (dist_pc * PARSEC_M)) ** 2 * 1e26 / 3631.0)


def teff_at(limit_ab, lam, radius_rsun, dist_pc):
    low, high = 2500.0, 100000.0
    for _ in range(80):
        mid = (low + high) / 2
        if bb_ab(mid, lam, radius_rsun, dist_pc) > limit_ab:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def verify_white_dwarf(data, m2, beta3):
    wd = data["mass_and_light"]["white_dwarf_limits"]
    sed = data["photometry"]["external_sed"]
    x = m2 / 1.44
    radius = 0.0112 * math.sqrt(x ** (-2 / 3) - x ** (2 / 3))
    check("white-dwarf radius", radius, wd["wd_radius_rsun"])
    dist = data["coords"]["distance_corrected_pc"]
    t_fuv = teff_at(sed["galex_fuv_ab"] - 2 * sed["galex_fuv_err"], wd["fuv_lambda_m"], radius, dist)
    check("FUV temperature limit", t_fuv, wd["wd_teff_max_fuv_2sigma_k"], rel_tol=1e-6)
    limit_g = data["photometry"]["phot_g_mean_mag"] - 2.5 * math.log10(beta3)
    t_g = teff_at(limit_g, wd["g_lambda_m"], radius, dist)
    check("G-light temperature limit", t_g, wd["wd_teff_max_g_light_k"], rel_tol=1e-6)
    print(f"If a white dwarf (R = {radius:.4f} Rsun at {dist:.2f} pc): Teff < {t_fuv:,.0f} K from GALEX FUV, < {t_g:,.0f} K from the optical light bound")


def verify_long_baseline(data, orb):
    tm = data["long_baseline_astrometry"]["twomass"]
    c = data["coords"]
    cos_dec = math.cos(math.radians(c["dec_deg"]))
    obs_e = (tm["twomass_ra_deg"] - c["ra_deg"]) * cos_dec * 3.6e6
    obs_n = (tm["twomass_dec_deg"] - c["dec_deg"]) * 3.6e6
    X, Y = kepler_xy([tm["twomass_epoch_jd"] - J2010_JD], orb["period"], orb["e"], orb["peri"])
    dt = (tm["twomass_epoch_jd"] - J2017P5_JD) / YEAR_DAYS
    pred_e = orb["pm"][0] * dt + orb["B"] * X[0] + orb["G"] * Y[0]
    pred_n = orb["pm"][1] * dt + orb["A"] * X[0] + orb["F"] * Y[0]
    check("2MASS residual east", obs_e - pred_e, tm["residual_east_mas"], abs_tol=1e-6)
    check("2MASS residual north", obs_n - pred_n, tm["residual_north_mas"], abs_tol=1e-6)
    require(abs(obs_e - pred_e) < 180 and abs(obs_n - pred_n) < 180, "2MASS position inconsistent (> 3 sigma)")
    print(f"2MASS ({tm['twomass_epoch_jyear']:.2f}): residual ({obs_e - pred_e:.0f}, {obs_n - pred_n:.0f}) mas after {math.hypot(pred_e, pred_n) / 1000:.2f} arcsec of motion")


def verify_ephemeris(data, orb, k1, gamma, b):
    eph = data["ephemeris_2027"]
    omega = data["orbit"]["omega_deg"]
    P, e, tp = orb["period"], orb["e"], orb["peri"]

    def rv(t):
        return gamma + k1 * rv_shape(t, P, e, tp, omega)

    def companion(t):
        X, Y = kepler_xy([t], P, e, tp)
        pe, pn = orb["B"] * X[0] + orb["G"] * Y[0], orb["A"] * X[0] + orb["F"] * Y[0]
        return pe, pn, math.hypot(pe, pn) / b, math.degrees(math.atan2(-pe, -pn)) % 360

    for ev in eph["events"]:
        t = ev["event_jd_tcb"] - J2010_JD
        check(f"{ev['event']} velocity", rv(t), ev["event_rv_kms"], rel_tol=1e-7)
        require(jd_to_utc(ev["event_jd_tcb"]) == ev["event_utc"], f"{ev['event']} date")
        phase = ((t - tp) / P) % 1.0
        if ev["event"].startswith("periastron"):
            require(min(phase, 1 - phase) < 1e-9, "periastron phase")
        if ev["event"].startswith("apastron"):
            check("apastron phase", phase, 0.5, abs_tol=1e-9)
        if ev["event"].startswith("RV"):
            E = eccentric_anomaly(t, P, e, tp)
            nu = 2 * math.atan2(math.sqrt(1 + e) * math.sin(E / 2), math.sqrt(1 - e) * math.cos(E / 2))
            target = 0.0 if ev["event"] == "RV maximum" else 180.0
            check(f"{ev['event']} anomaly", math.remainder(math.degrees(nu) + omega - target, 360.0), 0.0, abs_tol=1e-6)
    for p in eph["plan"]:
        t = p["plan_jd_tcb"] - J2010_JD
        check(f"RV {p['plan_jyear']}", rv(t), p["plan_rv_kms"], rel_tol=1e-7)
        pe, pn, sep, pa = companion(t)
        check(f"photocentre east {p['plan_jyear']}", pe, p["plan_photocentre_east_mas"], rel_tol=1e-7)
        check(f"companion separation {p['plan_jyear']}", sep, p["plan_companion_sep_mas"], rel_tol=1e-7)
        check(f"companion PA {p['plan_jyear']}", pa, p["plan_companion_pa_deg"], rel_tol=1e-7)
    sx = eph["companion_separation_extremes"]
    check("maximum projected separation", companion(sx["max_sep_jd_tcb"] - J2010_JD)[2], sx["max_sep_mas"], rel_tol=1e-7)
    rows = {p["plan_jyear"]: p for p in eph["plan"]}
    ev = {x["event"]: x for x in eph["events"]}
    print(f"Ephemeris: periastron {ev['periastron (latest)']['event_utc'][:10]} and {ev['periastron (next)']['event_utc'][:10]}; "
          f"apastron {ev['apastron (next)']['event_utc'][:10]}")
    print(f"2027: RV {rows[2027.0]['plan_rv_kms']:.1f} -> {rows[2028.0]['plan_rv_kms']:.1f} km/s; companion separation "
          f"{rows[2027.0]['plan_companion_sep_mas']:.0f} -> {rows[2028.0]['plan_companion_sep_mas']:.0f} mas (if dark)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--canonical", type=Path, help="canonical physics JSON to compare byte-for-byte (after the documented field mapping)")
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    results = json.loads((here / "results.json").read_text(encoding="utf-8"))
    require(results["source_id"] == SOURCE_ID and results["schema_version"] == 1, "Wrong Gaia source or results schema")
    verify_canonical(results, args.canonical)
    orb = verify_astrometry(results)
    k1, k1_err, gamma = verify_rv(results, orb)
    m2, b, beta3 = verify_masses_and_light(results, orb, k1, k1_err)
    verify_white_dwarf(results, m2, beta3)
    verify_long_baseline(results, orb)
    verify_ephemeris(results, orb, k1, gamma, b)
    checked = f"{args.canonical.name} and the canonical snapshot" if args.canonical else "the canonical snapshot"
    print(f"results.json matches {checked}.")


if __name__ == "__main__":
    main()
