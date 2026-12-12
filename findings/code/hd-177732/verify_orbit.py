"""Verify HD 177732 (Gaia DR4 4081968121070878592) from the epoch data in results.json.

Run with Python 3.8 or later. The verifier needs no dependencies or network access.
Pass --canonical to compare with a separate canonical physics file.

It recomputes, from the stored Gaia DR4 transits and Gaia epoch velocities:
the single-star, free-orbit and catalogue-orbit astrometric fits and their model comparison; the period profile;
the Gaia velocity fits and the orbit orientation; a0/a1 with the corrected and raw parallax; the companion masses
and their Monte Carlo ranges; the single-dwarf and dwarf-pair light budget; the white-dwarf light estimates; and the
observing ephemeris.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path


SOURCE_ID = "4081968121070878592"
CANONICAL_SHA256 = "b7e8a120dcf54b88c8038fab72a44cbe69c2a61c31cff8126482fd559d33fb85"
AU_KM = 149_597_870.7
AU_KMS_PER_DAY = AU_KM / 86_400
YEAR_DAYS = 365.25
J2010_JD = 2455197.5
J2017P5_JD = 2457936.875
T_REF = J2017P5_JD - J2010_JD  # Gaia DR4 reference epoch in days after J2010.0
PLANCK, LIGHT, BOLTZMANN = 6.62607015e-34, 2.99792458e8, 1.380649e-23
R_SUN_M, PARSEC_M = 6.957e8, 3.0856775814913673e16
LAMBDA_M = {"gaia_g": 6218e-10, "galex_fuv": 1528e-10, "galex_nuv": 2271e-10}


def require(condition, label):
    if not condition:
        raise ValueError(label)


def check(label, calculated, expected, *, rel_tol=1e-8, abs_tol=1e-8):
    require(
        math.isclose(calculated, expected, rel_tol=rel_tol, abs_tol=abs_tol),
        f"{label}: calculated {calculated}, expected {expected}",
    )


def json_bytes(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def verify_canonical(results, canonical_path):
    fit = results["astrometry_fit"]
    require(
        fit["chi2_dof_orbit"] == fit["chi2_dof_catalogue_orbit_fixed"],
        "Skydex's chi2_dof_orbit must refer to the catalogue orbit held fixed",
    )
    # The canonical chi2_dof_orbit field refers to the free orbit.
    canonical = {**results, "astrometry_fit": {**fit, "chi2_dof_orbit": fit["chi2_dof_free_orbit"]}}
    serialized = json_bytes(canonical)
    require(hashlib.sha256(serialized).hexdigest() == CANONICAL_SHA256,
            "results.json differs from the canonical physics snapshot")
    if canonical_path is not None:
        upstream = json.loads(canonical_path.read_text(encoding="utf-8"))
        # The original snapshot has a copied provenance string. Compare all numerical fields.
        if hashlib.sha256(json_bytes(upstream)).hexdigest() == "896bf27c9a7ffdb9fdcf9e4d3166ab062d9925f7e2257eb974a7f0fbf0358749":
            upstream["mass_and_light"]["m1_provenance"] = canonical["mass_and_light"]["m1_provenance"]
        require(serialized == json_bytes(upstream), f"results.json differs from {canonical_path}")


# ----------------------------------------------------------------------------- linear algebra

def dot(left, right):
    require(len(left) == len(right), "Length mismatch")
    return math.fsum(a * b for a, b in zip(left, right))


def weighted_fit(design, observations, sigma):
    """Weighted least squares by modified Gram-Schmidt QR. design is a list of columns."""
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
    coefficients = projected[:]
    for i in reversed(range(len(design))):
        tail = math.fsum(triangular[j][i] * coefficients[j] for j in range(i + 1, len(design)))
        coefficients[i] = (projected[i] - tail) / triangular[i][i]
    residuals = [y - dot(coefficients, list(row)) for y, row in zip(observations, zip(*design))]
    return coefficients, residuals


def rms(values):
    return math.sqrt(dot(values, values) / len(values))


def chi2(values, sigma):
    return math.fsum((value / error) ** 2 for value, error in zip(values, sigma))


def mean(values):
    return math.fsum(values) / len(values)


def std(values):
    m = mean(values)
    return math.sqrt(math.fsum((v - m) ** 2 for v in values) / len(values))


def percentile(values, q):
    """numpy.percentile with linear interpolation."""
    ordered = sorted(values)
    position = (len(ordered) - 1) * q / 100.0
    low = math.floor(position)
    high = min(low + 1, len(ordered) - 1)
    return ordered[low] + (ordered[high] - ordered[low]) * (position - low)


def percentiles(values):
    return [percentile(values, q) for q in (2.5, 16, 50, 84, 97.5)]


def check_list(label, calculated, expected, **tol):
    require(len(calculated) == len(expected), f"{label}: length mismatch")
    for i, (a, b) in enumerate(zip(calculated, expected)):
        check(f"{label}[{i}]", a, b, **tol)


# ----------------------------------------------------------------------------- orbit model

def eccentric_anomaly(time, period, eccentricity, periastron):
    mean_anomaly = math.remainder(math.tau * (time - periastron) / period, math.tau)
    low, high = mean_anomaly - eccentricity, mean_anomaly + eccentricity
    for _ in range(64):
        mid = (low + high) / 2.0
        if mid - eccentricity * math.sin(mid) < mean_anomaly:
            low = mid
        else:
            high = mid
    return (low + high) / 2.0


def true_anomaly(time, period, e, periastron):
    E = eccentric_anomaly(time, period, e, periastron)
    return 2 * math.atan2(math.sqrt(1 + e) * math.sin(E / 2), math.sqrt(1 - e) * math.cos(E / 2))


def kepler_xy(times, period, e, periastron):
    anomalies = [eccentric_anomaly(t, period, e, periastron) for t in times]
    return ([math.cos(E) - e for E in anomalies], [math.sqrt(1 - e**2) * math.sin(E) for E in anomalies])


def single_star_columns(times, angles, parallax_factor, order=1):
    """Position, parallax and proper motion (order 1), plus acceleration (2) and jerk (3), along scan."""
    s, c = [math.sin(a) for a in angles], [math.cos(a) for a in angles]
    dt = [(t - T_REF) / YEAR_DAYS for t in times]
    columns = [s, c, list(parallax_factor), [u * v for u, v in zip(s, dt)], [u * v for u, v in zip(c, dt)]]
    for power, factorial in ((2, 2), (3, 6))[: order - 1]:
        columns += [[u * v**power / factorial for u, v in zip(s, dt)], [u * v**power / factorial for u, v in zip(c, dt)]]
    return columns


def orbital_columns(times, angles, period, e, periastron):
    # Along-scan displacement = cos(scan) * north + sin(scan) * east; A, F are north terms, B, G east terms.
    x, y = kepler_xy(times, period, e, periastron)
    s, c = [math.sin(a) for a in angles], [math.cos(a) for a in angles]
    return [[u * v for u, v in zip(c, x)], [u * v for u, v in zip(s, x)],
            [u * v for u, v in zip(c, y)], [u * v for u, v in zip(s, y)]]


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
    return [axis * (cw * cn - sw * sn * ci), axis * (cw * sn + sw * cn * ci),
            axis * (-sw * cn - cw * sn * ci), axis * (-sw * sn + cw * cn * ci)]


def rv_columns(times, period, e, periastron):
    """RV = gamma + K cos(w) (cos nu + e) - K sin(w) sin nu: linear in (gamma, K cos w, K sin w)."""
    nus = [true_anomaly(t, period, e, periastron) for t in times]
    return [[1.0] * len(times), [math.cos(nu) + e for nu in nus], [-math.sin(nu) for nu in nus]]


def rv_value(time, period, e, periastron, omega_deg, k, gamma=0.0):
    nu = true_anomaly(time, period, e, periastron)
    w = math.radians(omega_deg)
    return gamma + k * (math.cos(nu + w) + e * math.cos(w))


def a1_au(k, period, e, inc_deg):
    return k * period * math.sqrt(1 - e * e) / (2 * math.pi * AU_KMS_PER_DAY * math.sin(math.radians(inc_deg)))


def companion_mass(axis_au, period, m1):
    f = axis_au ** 3 / (period / YEAR_DAYS) ** 2
    m2 = 0.3
    for _ in range(300):
        m2 = (f * (m1 + m2) ** 2) ** (1 / 3)
    return m2, f


# ----------------------------------------------------------------------------- checks

def verify_astrometry(data):
    fit, orbit = data["astrometry_fit"], data["orbit"]
    t = fit["transits"]
    times, observed, errors = t["t_days"], t["w_al"], t["sigma_al"]
    angles, parallax_factor = t["scan_angle_rad"], t["parallax_factor_al"]
    n = fit["n_transits"]
    require(n == 63 and all(len(column) == n for column in t.values()), "Transit count mismatch")
    require(fit["transits_ref_epoch_jd_tcb"] == J2010_JD, "Transit times must count from J2010.0")
    base = single_star_columns(times, angles, parallax_factor)

    _, single = weighted_fit(base, observed, errors)
    q = fit["free_orbit_quoted_errors"]
    _, free = weighted_fit(base + orbital_columns(times, angles, q["q_period_days"], q["q_eccentricity"],
                                                  q["q_periastron_jd_tcb"] - J2010_JD), observed, errors)
    ti = [orbit["thiele_innes_mas"][k] for k in "ABFG"]
    check_list("catalogue Thiele-Innes", thiele_innes(orbit["a0_mas"], orbit["inclination_deg"], orbit["omega_deg"],
                                                      orbit["pos_ascending_node_deg"]), ti, rel_tol=1e-10, abs_tol=1e-10)
    signal = orbital_columns(times, angles, orbit["period_days"], orbit["eccentricity"], orbit["t_peri_jd_tcb"] - J2010_JD)
    shifted = [w - dot(ti, list(row)) for w, row in zip(observed, zip(*signal))]
    _, fixed = weighted_fit(base, shifted, errors)
    check("single-star RMS", rms(single), fit["rms_single_star_mas"])
    check("free-orbit RMS", rms(free), fit["rms_orbit_mas"])
    check("RMS collapse", rms(single) / rms(free), fit["collapse_factor"])
    check("single-star chi-square/dof", chi2(single, errors) / (n - 5), fit["chi2_dof_single_star"])
    check("free-orbit chi-square", chi2(free, errors), q["q_chi2"], rel_tol=1e-7)
    check("free-orbit chi-square/dof", chi2(free, errors) / (n - 12), fit["chi2_dof_free_orbit"], rel_tol=1e-7)
    check("catalogue-orbit RMS", rms(fixed), fit["rms_catalogue_orbit_fixed_mas"])
    check("catalogue-orbit chi-square/dof", chi2(fixed, errors) / (n - 5), fit["chi2_dof_orbit"], rel_tol=1e-7)
    require(rms(single) / rms(free) > 50, "The orbit does not collapse the residuals")

    floor = fit["fitted_noise_floor_mas"]
    sigma = [math.hypot(e, floor) for e in errors]
    f = fit["free_orbit"]
    period, e, peri = f["fit_period_days"], f["fit_eccentricity"], f["fit_periastron_jd_tcb"] - J2010_JD
    coefficients, kepler = weighted_fit(base + orbital_columns(times, angles, period, e, peri), observed, sigma)
    mc = fit["model_comparison_with_noise_floor"]
    bics = {}
    for name, order, k in (("five_param", 1, 5), ("acceleration_7", 2, 7), ("jerk_9", 3, 9)):
        _, resid = weighted_fit(single_star_columns(times, angles, parallax_factor, order), observed, sigma)
        check(f"{name} chi-square", chi2(resid, sigma), mc[f"chi2_{name}"], rel_tol=1e-7)
        bics[name] = chi2(resid, sigma) + k * math.log(n)
        check(f"{name} BIC", bics[name], mc[f"bic_{name}"], rel_tol=1e-7)
    kep_chi2 = chi2(kepler, sigma)
    check("Keplerian chi-square", kep_chi2, mc["chi2_keplerian_12"], rel_tol=1e-7)
    check("Keplerian chi2/dof ~ 1 at the noise floor", kep_chi2 / (n - 12), 1.0, rel_tol=2e-2)
    kep_bic = kep_chi2 + 12 * math.log(n)
    check("delta BIC (acceleration)", bics["acceleration_7"] - kep_bic, mc["delta_bic_acceleration_minus_keplerian"], rel_tol=1e-7)
    check("delta BIC (jerk)", bics["jerk_9"] - kep_bic, mc["delta_bic_jerk_minus_keplerian"], rel_tol=1e-7)
    require(min(bics["acceleration_7"], bics["jerk_9"]) - kep_bic > 10000, "Acceleration/jerk models are not excluded")
    for label, value, key in (("parallax", coefficients[2], "fit_parallax_mas"), ("pmra", coefficients[3], "fit_pmra_masyr"),
                              ("pmdec", coefficients[4], "fit_pmdec_masyr")):
        check(f"refit {label}", value, f[key], rel_tol=1e-7)
    ref = orbit["refit"]
    A, B, F, G = coefficients[5:9]
    for key, value in zip("ABFG", (A, B, F, G)):
        check(f"refit Thiele-Innes {key}", value, ref["refit_thiele_innes_mas"][f"refit_{key}"], rel_tol=1e-7)
    axis, inc, omega, node = campbell(A, B, F, G)
    check("refit a0", axis, ref["refit_a0_mas"], rel_tol=1e-7)
    check("refit inclination", inc, ref["refit_inclination_deg"], rel_tol=1e-7)
    check("refit omega", omega, ref["refit_omega_astrometric_deg"], rel_tol=1e-7)
    check("refit node", node, ref["refit_node_astrometric_deg"], rel_tol=1e-7)
    check("refit period", period, ref["refit_period_days"])
    require(abs(ref["refit_minus_catalogue_period_sigma"]) < 1 and abs(ref["refit_minus_catalogue_a0_sigma"]) < 1,
            "Refit disagrees with the catalogue orbit")
    check("refit - catalogue period", (period - orbit["period_days"]) / orbit["period_error_days"], ref["refit_minus_catalogue_period_sigma"])
    check("refit - catalogue a0", (axis - orbit["a0_mas"]) / orbit["a0_error_mas"], ref["refit_minus_catalogue_a0_sigma"], rel_tol=1e-6)

    profile = orbit["period_profile"]
    chis = []
    for point in profile["profile_points"]:
        _, resid = weighted_fit(base + orbital_columns(times, angles, point["profile_period_days"], point["profile_eccentricity"],
                                                       point["profile_periastron_days_after_j2010"]), observed, sigma)
        check(f"profile chi-square at P = {point['profile_period_days']:.1f}", chi2(resid, sigma), point["profile_chi2"], rel_tol=1e-6)
        chis.append((point["profile_period_days"], point["profile_chi2"]))
    best = min(c for _, c in chis)
    span = max(times) - min(times)
    shorter = min((c - best, p) for p, c in chis if abs(p - period) > 0.15 * period)
    check("best period more than 15% from the adopted one", shorter[1], profile["best_period_beyond_15pct_days"])
    check("its delta chi-square", shorter[0], profile["best_period_beyond_15pct_delta_chi2"])
    within4 = [p for p, c in chis if c - best <= 4]
    require([min(within4), max(within4)] == profile["periods_within_delta_chi2_4_days"], "Delta chi-square <= 4 period range")
    require(shorter[0] > 500, "A period more than 15% from the adopted one is not excluded")

    cov = orbit["periastron_coverage"]
    phases = sorted(((time - peri) / period) % 1.0 for time in times)
    gaps = [b - a for a, b in zip(phases, phases[1:] + [phases[0] + 1.0])]
    near = [min(p, 1 - p) * period for p in phases]
    check("span", span, cov["astrometry_span_days"])
    check("cycles covered", span / period, cov["astrometry_span_cycles"])
    check("largest phase gap", max(gaps), cov["largest_astrometry_phase_gap"])
    require(sum(x <= 60 for x in near) == cov["transits_within_60d_of_periastron"], "Transits within 60 d of periastron")
    require(sum(x <= 200 for x in near) == cov["transits_within_200d_of_periastron"], "Transits within 200 d of periastron")

    boot = orbit["bootstrap"]
    draws = boot["draws"]
    require(len(draws["boot_period_days"]) == boot["n_bootstrap"] == 300, "Bootstrap size")
    check_list("bootstrap period", percentiles(draws["boot_period_days"]), boot["boot_period_pct_2p5_16_50_84_97p5_days"])
    check_list("bootstrap a0", percentiles(draws["boot_a0_mas"]), boot["boot_a0_pct_2p5_16_50_84_97p5_mas"])
    check_list("bootstrap K1", percentiles(draws["boot_k1_kms"]), boot["boot_k1_pct_2p5_16_50_84_97p5_kms"])
    ratios = [a0 / (a1_au(k, p, e_, i) * plx) for p, a0, e_, i, k, plx in
              zip(draws["boot_period_days"], draws["boot_a0_mas"], draws["boot_eccentricity"], draws["boot_inclination_deg"],
                  draws["boot_k1_kms"], draws["boot_parallax_mas"])]
    check_list("bootstrap a0/a1", percentiles(ratios), boot["boot_ratio_pct_2p5_16_50_84_97p5"])
    check("bootstrap period fraction within 1%", sum(abs(p / period - 1) < 0.01 for p in draws["boot_period_days"]) / len(draws["boot_period_days"]),
          boot["fraction_period_within_1pct"])
    print(f"Astrometry ({n} transits): RMS {rms(single):.3f} -> {rms(free):.4f} mas ({rms(single) / rms(free):.0f}x), "
          f"delta BIC {bics['acceleration_7'] - kep_bic:,.0f} (acceleration), {bics['jerk_9'] - kep_bic:,.0f} (jerk)")
    print(f"Refit: P = {period:.1f} d, e = {e:.4f}, a0 = {axis:.3f} mas, i = {inc:.2f} deg "
          f"(catalogue P = {orbit['period_days']:.1f}, a0 = {orbit['a0_mas']:.3f}); shortest competing P loses by {shorter[0]:,.0f}")
    return dict(base=base, sigma=sigma, times=times, angles=angles, observed=observed)


def verify_rv(data, ctx):
    rv, orbit = data["rv_validation"], data["orbit"]
    ep = rv["epochs"]
    usable = [i for i, (flag, v, s) in enumerate(zip(ep["rv_validity_flag"], ep["radial_velocity"], ep["radial_velocity_error"]))
              if flag and v is not None and s is not None and math.isfinite(v) and math.isfinite(s)]
    require(len(ep["obs_time_rv"]) == rv["n_archive_epochs"] == 26 and len(usable) == rv["n_valid_epochs"] == 26, "Gaia RV epoch count")
    t = [ep["obs_time_rv"][i] for i in usable]
    v = [ep["radial_velocity"][i] for i in usable]
    s = [ep["radial_velocity_error"][i] for i in usable]
    w = [1 / x ** 2 for x in s]
    g0 = math.fsum(a * b for a, b in zip(w, v)) / math.fsum(w)
    check("constant gamma", g0, rv["constant_gamma_kms"])
    check("constant chi-square", chi2([x - g0 for x in v], s), rv["constant_chi2"])

    f = data["astrometry_fit"]["free_orbit"]
    sh = rv["at_refit_shape"]
    coef, resid = weighted_fit(rv_columns(t, f["fit_period_days"], f["fit_eccentricity"], f["fit_periastron_jd_tcb"] - J2010_JD), v, s)
    k = math.hypot(coef[1], coef[2])
    omega_rv = math.degrees(math.atan2(coef[2], coef[1])) % 360
    check("K1 at the astrometric shape", k, sh["shape_k1_kms"], rel_tol=1e-7)
    check("omega_RV at the astrometric shape", omega_rv, sh["shape_omega_rv_deg"], rel_tol=1e-7)
    check("RV chi-square at the astrometric shape", chi2(resid, s), sh["shape_chi2"], rel_tol=1e-7)
    d_omega = (omega_rv - orbit["refit"]["refit_omega_astrometric_deg"]) % 360
    check("omega_RV - omega_astrometric", d_omega, sh["shape_omega_rv_minus_astrometric_deg"], rel_tol=1e-6)
    require(min(d_omega, 360 - d_omega) < 3 * max(sh["shape_omega_rv_error_deg"], 1.0), "Velocities and astrometry disagree on the orientation")
    require(abs((omega_rv - orbit["omega_deg"] + 180) % 360 - 180) < 10, "Velocity omega disagrees with the catalogue")
    require(chi2([x - g0 for x in v], s) - chi2(resid, s) > 1000, "Velocities do not require the orbit")

    o = rv["rv_only_keplerian"]
    coef, resid = weighted_fit(rv_columns(t, o["rvo_period_days"], o["rvo_eccentricity"], o["rvo_t_peri_jd_tcb"] - J2010_JD), v, s)
    check("RV-only chi-square", chi2(resid, s), o["rvo_chi2"], rel_tol=1e-6)
    check("RV-only K1", math.hypot(coef[1], coef[2]), o["rvo_k1_kms"], rel_tol=1e-6)
    require(abs(o["rvo_period_days"] - orbit["period_days"]) < 2 * math.hypot(o["rvo_period_error_days"], orbit["period_error_days"]),
            "Velocity-only period disagrees with the astrometric orbit")  # eccentricity and K1 are poorly constrained by 26 epochs; only P is compared

    j = rv["joint_astrometry_rv"]
    p, e, tp = j["joint_period_days"], j["joint_eccentricity"], j["joint_t_peri_jd_tcb"] - J2010_JD
    ca, ra = weighted_fit(ctx["base"] + orbital_columns(ctx["times"], ctx["angles"], p, e, tp), ctx["observed"], ctx["sigma"])
    cr, rr = weighted_fit(rv_columns(t, p, e, tp), v, s)
    check("joint astrometric chi-square", chi2(ra, ctx["sigma"]), j["joint_chi2_astrometry"], rel_tol=1e-6)
    check("joint RV chi-square", chi2(rr, s), j["joint_chi2_rv"], rel_tol=1e-6)
    check("joint K1", math.hypot(cr[1], cr[2]), j["joint_k1_kms"], rel_tol=1e-6)
    check("joint a0", campbell(*ca[5:9])[0], j["joint_a0_mas"], rel_tol=1e-6)
    print(f"Gaia RVs: {len(t)}/26 valid; constant model chi2 {chi2([x - g0 for x in v], s):,.0f}; K1 = {k:.3f} km/s at the astrometric "
          f"shape; omega_RV - omega_astrometric = {min(d_omega, 360 - d_omega):.1f} deg (same orbit); RV-only P = {o['rvo_period_days']:.0f} d")
    return dict(t=t, v=v, s=s)


def verify_masses_and_light(data):
    orbit, ml, coords, ph = data["orbit"], data["mass_and_light"], data["coords"], data["photometry"]
    plx_raw, plx = coords["parallax_raw_mas"], coords["parallax_corrected_mas"]
    check("corrected parallax", plx_raw - coords["tentative_zero_point_mas"], plx)
    a1 = a1_au(orbit["K1_kms"], orbit["period_days"], orbit["eccentricity"], orbit["inclination_deg"])
    check("a1 (au)", a1, ml["a1_au_from_rv"])
    ratio, ratio_raw = orbit["a0_mas"] / (a1 * plx), orbit["a0_mas"] / (a1 * plx_raw)
    check("a0/a1 (corrected parallax)", ratio, ml["a0_over_a1_corrected"])
    check("a0/a1 (raw parallax)", ratio_raw, ml["a0_over_a1_raw"])
    m1 = ml["m1_msun"]
    m2_dark, f_ast = companion_mass(orbit["a0_mas"] / plx, orbit["period_days"], m1)
    m2_dyn, f_rv = companion_mass(a1, orbit["period_days"], m1)
    check("dark companion mass", m2_dark, ml["m2_dark_msun"], rel_tol=1e-7)
    check("dynamical companion mass", m2_dyn, ml["m2_dynamical_msun"], rel_tol=1e-7)
    check("astrometric mass function", f_ast, ml["f_ast_msun"])
    check("velocity mass function", f_rv, ml["f_rv_msun"])
    check("dark mass, raw parallax", companion_mass(orbit["a0_mas"] / plx_raw, orbit["period_days"], m1)[0], ml["m2_dark_raw_parallax_msun"], rel_tol=1e-7)
    require(0.30 < m2_dyn < 0.40 and 0.30 < m2_dark < 0.40, "Companion mass outside 0.30-0.40 Msun")

    mc = ml["monte_carlo"]
    a1s = [a1_au(k, p, e, i) for k, p, e, i in zip(mc["mc_k1"], mc["mc_period"], mc["mc_e"], mc["mc_inc"])]
    rs = [a0 / (x * p_) for a0, x, p_ in zip(mc["mc_a0"], a1s, mc["mc_plx"])]
    check_list("a0/a1 Monte Carlo", percentiles(rs), ml["a0_over_a1_mc_pct_2p5_16_50_84_97p5"], rel_tol=1e-9)
    check("a0/a1 sigma", std(rs), ml["a0_over_a1_sigma"], rel_tol=1e-6)
    dark = [companion_mass(a0 / p_, per, m)[0] for a0, p_, per, m in zip(mc["mc_a0"], mc["mc_plx"], mc["mc_period"], mc["mc_m1"])]
    dyn = [companion_mass(x, per, m)[0] for x, per, m in zip(a1s, mc["mc_period"], mc["mc_m1"])]
    check_list("dark mass Monte Carlo", percentiles(dark), ml["m2_dark_mc_pct_2p5_16_50_84_97p5"], rel_tol=1e-7)
    check_list("dynamical mass Monte Carlo", percentiles(dyn), ml["m2_dynamical_mc_pct_2p5_16_50_84_97p5"], rel_tol=1e-7)

    lb = ml["light_budget"]
    check("light-test mass", lb["test_mass_msun"], m2_dyn, rel_tol=1e-12)
    big_b = m2_dyn / (m1 + m2_dyn)
    check("mass fraction", big_b, lb["mass_fraction_b"])
    abs_g = ph["phot_g_mean_mag"] + 5 * math.log10(plx / 100)
    abs_ks = ph["external_sed"]["tmass_k"] + 5 * math.log10(plx / 100)
    check("M_G", abs_g, ph["abs_g"])
    check("M_Ks", abs_ks, ph["abs_ks"])
    beta = 10 ** (-0.4 * (lb["single_dwarf_abs_g"] - abs_g))
    beta_pair = 2 * 10 ** (-0.4 * (lb["pair_each_abs_g"] - abs_g))
    check("single-dwarf G fraction", beta, lb["single_dwarf_g_fraction"])
    check("single-dwarf Ks fraction", 10 ** (-0.4 * (lb["single_dwarf_abs_ks"] - abs_ks)), lb["single_dwarf_ks_fraction"])
    check("pair G fraction", beta_pair, lb["pair_g_fraction"])
    pred, pred_pair = 1 - beta / big_b, 1 - beta_pair / big_b
    check("single-dwarf predicted ratio", pred, lb["single_dwarf_predicted_ratio"])
    check("pair predicted ratio", pred_pair, lb["pair_predicted_ratio"])
    sig = ml["a0_over_a1_sigma"]
    check("single-dwarf exclusion (formal)", (ratio - pred) / sig, lb["single_dwarf_exclusion_sigma_formal"])
    inflated = max(sig, ratio - 1)
    check("inflated sigma", inflated, lb["inflated_ratio_sigma"])
    check("single-dwarf exclusion (inflated)", (ratio - pred) / inflated, lb["single_dwarf_exclusion_sigma_inflated"])
    check("pair exclusion (formal)", (ratio - pred_pair) / sig, lb["pair_exclusion_sigma_formal"])
    check("implied light fraction", big_b * (1 - ratio), lb["implied_g_light_fraction"])
    require((ratio - pred) / sig > 3, "The single dwarf is not disfavoured")
    require((ratio - pred_pair) / sig < 3, "The faint pair should remain open")

    pair = ml["close_faint_pair"]
    m_tot = m1 + m2_dyn
    a_rel = (m_tot * (orbit["period_days"] / YEAR_DAYS) ** 2) ** (1 / 3)
    check("relative semimajor axis", a_rel, pair["a_rel_au"])
    q = m2_dyn / m1
    ma = 2.8 * (1 + q) ** 0.4 * (1 + orbit["eccentricity"]) ** 0.4 * (1 - orbit["eccentricity"]) ** -1.2
    check("stability ratio", ma, pair["stability_ratio_mardling_aarseth"])
    check("inner period limit", YEAR_DAYS * math.sqrt((a_rel / ma) ** 3 / m2_dyn), pair["inner_period_max_days"])

    wd = ml["white_dwarf_light"]
    mch = 1.44
    r_wd = 0.0112 * math.sqrt((m2_dyn / mch) ** (-2 / 3) - (m2_dyn / mch) ** (2 / 3))
    check("white-dwarf radius", r_wd, wd["wd_radius_rsun"])
    dist = coords["distance_corrected_pc"]
    check("distance", 1000 / plx, dist)
    for row in wd["wd_grid"]:
        for key, band, d_pc in (("wd_abs_g_ab", "gaia_g", 10.0), ("wd_fuv_ab_at_distance", "galex_fuv", dist), ("wd_nuv_ab_at_distance", "galex_nuv", dist)):
            nu = LIGHT / LAMBDA_M[band]
            b_nu = 2 * PLANCK * nu ** 3 / LIGHT ** 2 / math.expm1(PLANCK * nu / (BOLTZMANN * row["wd_teff_k"]))
            f_nu = math.pi * b_nu * (r_wd * R_SUN_M / (d_pc * PARSEC_M)) ** 2
            check(f"{key} at {row['wd_teff_k']:.0f} K", -2.5 * math.log10(f_nu * 1e26 / 3631.0), row[key])
    print(f"a0/a1 = {ratio:.4f} +- {sig:.4f} (raw parallax {ratio_raw:.4f}); single {m2_dyn:.3f} Msun dwarf predicts {pred:.4f} "
          f"({(ratio - pred) / sig:.1f} sigma formal, {(ratio - pred) / inflated:.1f} sigma inflated); dwarf pair predicts {pred_pair:.4f} "
          f"({(ratio - pred_pair) / sig:.1f} sigma, open)")
    print(f"Companion mass: {m2_dyn:.3f} Msun (velocities, no light assumption), {m2_dark:.3f} Msun (dark photocentre); M1 = {m1:.3f}")


def verify_ephemeris(data):
    eph, orbit = data["ephemeris"], data["orbit"]
    peri = orbit["t_peri_jd_tcb"]
    for key in ("last_periastron_jd_tcb", "next_periastron_jd_tcb"):
        cycles = (eph[key] - peri) / orbit["period_days"]
        check(f"{key} is a whole number of periods", cycles, round(cycles), rel_tol=0, abs_tol=1e-9)
    require(eph["last_periastron_jd_tcb"] < 2461385.5 < eph["next_periastron_jd_tcb"], "Periastron bracket")
    check("next periastron error", eph["next_periastron_err_days"],
          math.hypot(orbit["t_peri_error_days"], orbit["period_error_days"] * round((eph["next_periastron_jd_tcb"] - peri) / orbit["period_days"])))
    for ev in eph["rv_extremes"]:
        t = ev["event_jd_tcb"] - J2010_JD
        nu = true_anomaly(t, orbit["period_days"], orbit["eccentricity"], peri - J2010_JD)
        c = math.cos(nu + math.radians(orbit["omega_deg"]))
        require(abs(c - (1 if ev["event"] == "RV maximum" else -1)) < 1e-9, f"{ev['event']} is not an RV extreme")
        check(f"{ev['event']} velocity", rv_value(t, orbit["period_days"], orbit["eccentricity"], peri - J2010_JD, orbit["omega_deg"],
                                                   orbit["K1_kms"], orbit["gamma_kms"]), ev["event_rv_gaia_scale_kms"])
    ml = data["mass_and_light"]
    plx = data["coords"]["parallax_corrected_mas"]
    m_tot = ml["m1_msun"] + ml["m2_dynamical_msun"]
    scale = -(m_tot / ml["m2_dynamical_msun"]) * (ml["a1_au_from_rv"] / (orbit["a0_mas"] / plx))
    ti = [orbit["thiele_innes_mas"][k] for k in "ABFG"]
    for row in eph["epochs"]:
        t = (row["ephem_jyear"] - 2010.0) * YEAR_DAYS
        check("ephemeris epoch", row["ephem_jd_tcb"] - J2010_JD, t, rel_tol=1e-12)
        check(f"RV at {row['ephem_jyear']}", rv_value(t, orbit["period_days"], orbit["eccentricity"], peri - J2010_JD, orbit["omega_deg"],
                                                     orbit["K1_kms"], orbit["gamma_kms"]), row["ephem_rv_gaia_scale_kms"])
        (x,), (y,) = kepler_xy([t], orbit["period_days"], orbit["eccentricity"], peri - J2010_JD)
        east, north = ti[1] * x + ti[3] * y, ti[0] * x + ti[2] * y
        check(f"photocentre east at {row['ephem_jyear']}", east, row["ephem_photocentre_east_mas"], rel_tol=1e-7, abs_tol=1e-7)
        check(f"companion separation at {row['ephem_jyear']}", abs(scale) * math.hypot(east, north), row["ephem_companion_sep_mas"], rel_tol=1e-7)
    nxt = {}
    for e in eph["rv_extremes"]:
        nxt.setdefault(e["event"], e["event_utc"])
    print(f"Ephemeris (as of {eph['ephemeris_as_of_utc']}): last periastron {eph['last_periastron_utc']}, next {eph['next_periastron_utc']} "
          f"(+-{eph['next_periastron_err_days']:.0f} d); next RV minimum {nxt.get('RV minimum')}, maximum {nxt.get('RV maximum')}")


def verify_tess(data):
    t = data["tess"]
    require(t["n_lightcurve_sectors"] == 0 and t["n_spoc_2min_lightcurves"] == 0 and t["tess_ffi_sectors"] == [92], "TESS coverage")
    require(not t["tess_cutout_has_star_flux"] and t["tess_cutout_max_median_flux_e_per_s"] < 50, "The TESS cutout was expected to hold no star flux")
    print("TESS: one full-frame sector (92), no flux at the star in the cutout and no 2-minute light curve; no eclipse limit is drawn")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--canonical", type=Path)
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    results = json.loads((here / "results.json").read_text(encoding="utf-8"))
    require(results["source_id"] == SOURCE_ID and results["schema_version"] == 1, "Wrong Gaia source or results schema")
    local_canonical = here.parent.parent / "releases" / SOURCE_ID / "canonical_physics.json"
    canonical_path = args.canonical or (local_canonical if local_canonical.is_file() else None)
    verify_canonical(results, canonical_path)
    ctx = verify_astrometry(results)
    verify_rv(results, ctx)
    verify_masses_and_light(results)
    verify_ephemeris(results)
    verify_tess(results)
    checked = "canonical_physics.json and the canonical snapshot" if canonical_path else "the canonical snapshot"
    print(f"results.json matches {checked}.")


if __name__ == "__main__":
    main()
