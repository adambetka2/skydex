"""Verify Gaia DR4 2153770522346281344 using the epochs in results.json.

Run with Python 3.10 or later. The script uses only the standard library.
Pass --canonical to verify a local copy of the canonical physics file.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path


SOURCE_ID = "2153770522346281344"
CANONICAL_SHA256 = "3952f4ab5d9069e59fca663562cfebfdfcc577347847353d136b8c9ecec7c59f"
AU_KM = 149_597_870.7
DAY_SECONDS = 86_400
YEAR_DAYS = 365.25


def require(condition, label):
    if not condition:
        raise ValueError(label)


def check(label, calculated, expected):
    require(
        math.isclose(calculated, expected, rel_tol=1e-8, abs_tol=1e-8),
        f"{label}: calculated {calculated}, expected {expected}",
    )


def verify_canonical(results, canonical_path):
    fit = results["astrometry_fit"]
    require(fit["chi2_dof_orbit"] == fit["chi2_dof_catalogue_orbit_fixed"],
            "Skydex chi-square/dof must refer to the fixed catalogue orbit")
    canonical = {**results, "astrometry_fit": {**fit, "chi2_dof_orbit": fit["chi2_dof_free_orbit"]}}
    expected = (json.dumps(canonical, indent=2, ensure_ascii=False, sort_keys=True, allow_nan=False) + "\n").encode()
    require(hashlib.sha256(expected).hexdigest() == CANONICAL_SHA256,
            "results.json differs from the canonical physics snapshot")
    if canonical_path is not None:
        require(canonical_path.read_bytes() == expected,
                f"Canonical file differs from the verified snapshot at {canonical_path}")


def dot(left, right):
    return math.fsum(a * b for a, b in zip(left, right, strict=True))


def weighted_fit(design, observations, sigma):
    """Solve weighted least squares with modified Gram-Schmidt QR."""
    orthonormal, triangular, projected = [], [], []
    weighted = [y / s for y, s in zip(observations, sigma, strict=True)]
    for column in design:
        basis = [c / s for c, s in zip(column, sigma, strict=True)]
        factors = []
        for unit in orthonormal:
            projection = dot(basis, unit)
            factors.append(projection)
            basis = [x - projection * u for x, u in zip(basis, unit, strict=True)]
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
    residuals = [y - dot(coefficients, row) for y, row in zip(observations, zip(*design), strict=True)]
    return coefficients, residuals


def eccentric_anomaly(time, period, eccentricity, periastron):
    mean = math.remainder(math.tau * (time - periastron) / period, math.tau)
    low, high = mean - eccentricity, mean + eccentricity
    for _ in range(54):
        mid = (low + high) / 2.0
        if mid - eccentricity * math.sin(mid) < mean:
            low = mid
        else:
            high = mid
    return (low + high) / 2.0


def orbital_columns(times, cos_scan, sin_scan, period, e, peri):
    anomalies = [eccentric_anomaly(t, period, e, peri) for t in times]
    x = [math.cos(E) - e for E in anomalies]
    y = [math.sqrt(1 - e**2) * math.sin(E) for E in anomalies]
    # A and F are north. B and G are east. Scan angles are measured from north.
    return [[a * b for a, b in zip(basis, projection, strict=True)]
            for basis in (x, y) for projection in (cos_scan, sin_scan)]


def catalogue_thiele_innes(orbit):
    axis = orbit["catalogue_a0_mas"]
    omega, node, inc = (math.radians(orbit[key]) for key in (
        "catalogue_omega_deg", "catalogue_node_deg", "catalogue_inclination_deg"
    ))
    cw, sw, cn, sn, ci = math.cos(omega), math.sin(omega), math.cos(node), math.sin(node), math.cos(inc)
    return [
        axis * (cw * cn - sw * sn * ci),
        axis * (cw * sn + sw * cn * ci),
        axis * (-sw * cn - cw * sn * ci),
        axis * (-sw * sn + cw * cn * ci),
    ]


def rms(values):
    return math.sqrt(dot(values, values) / len(values))


def chi2(values, sigma):
    return math.fsum((value / error)**2 for value, error in zip(values, sigma, strict=True))


def companion_mass(mass_function, primary):
    low, high = 0.0, primary + 4 * mass_function
    for _ in range(64):
        mass = (low + high) / 2
        if mass**3 / (primary + mass)**2 < mass_function:
            low = mass
        else:
            high = mass
    return (low + high) / 2


def astrometric_design(transits):
    times = transits["t_days"]
    mean = math.fsum(times) / len(times)
    dt = [(time - mean) / YEAR_DAYS for time in times]
    cos_scan = list(map(math.cos, transits["scan_angle_rad"]))
    sin_scan = list(map(math.sin, transits["scan_angle_rad"]))
    design = [
        cos_scan, sin_scan,
        [t * c for t, c in zip(dt, cos_scan, strict=True)],
        [t * s for t, s in zip(dt, sin_scan, strict=True)],
        transits["parallax_factor_al"],
    ]
    return design, cos_scan, sin_scan


def verify_astrometry(data):
    fit = data["astrometry_fit"]
    t = fit["transits"]
    times, observed, errors = t["t_days"], t["w_al"], t["sigma_al"]
    n = fit["n_transits"]
    require(n == 73 and all(len(column) == n for column in t.values()), "Transit count mismatch")
    design, c, s = astrometric_design(t)
    _, single = weighted_fit(design, observed, errors)

    free = fit["free_orbit"]
    ref = fit["transits_ref_epoch_jd_tcb"]
    columns = orbital_columns(times, c, s, free["fit_period_days"], free["fit_eccentricity"],
                              free["fit_periastron_jd_tcb"] - ref)
    coefficients, fitted = weighted_fit(design + columns, observed, errors)
    for key, value, expected in zip("ABFG", coefficients[5:], free["free_ti_mas"], strict=True):
        check(f"Free Thiele-Innes {key}", value, expected)
    for value, expected in zip(fitted, free["free_orbit_details"][0]["al_residuals_mas"], strict=True):
        check("Free orbit along-scan residual", value, expected)

    catalogue = data["orbit"]["catalogue"]
    peri = catalogue["catalogue_t_peri_tcb_days"] + data["ref_epoch_jd_tcb"] - ref
    columns = orbital_columns(times, c, s, catalogue["catalogue_period_days"],
                              catalogue["catalogue_eccentricity"], peri)
    ti = catalogue_thiele_innes(catalogue)
    _, fixed = weighted_fit(design, [w - dot(ti, row) for w, row in zip(observed, zip(*columns), strict=True)], errors)

    single_rms, free_rms = rms(single), rms(fitted)
    collapse = single_rms / free_rms
    check("Single-star RMS", single_rms, fit["rms_single_star_mas"])
    check("Free-orbit RMS", free_rms, fit["rms_orbit_mas"])
    check("Catalogue-orbit RMS", rms(fixed), fit["rms_catalogue_orbit_fixed_mas"])
    check("Single-star chi-square/dof", chi2(single, errors) / (n - 5), fit["chi2_dof_single_star"])
    check("Free-orbit chi-square/dof", chi2(fitted, errors) / (n - 12), fit["chi2_dof_free_orbit"])
    check("Catalogue-orbit chi-square/dof", chi2(fixed, errors) / (n - 5), fit["chi2_dof_orbit"])
    check("RMS collapse", collapse, fit["collapse_factor"])
    print(f"Astrometry ({n} transits): {single_rms:.5f} -> {free_rms:.5f} mas ({collapse:.1f}x)")
    return design, c, s


def rv_design(times, period, e, peri):
    anomalies = [eccentric_anomaly(t, period, e, peri) for t in times]
    nu = [math.atan2(math.sqrt(1 - e**2) * math.sin(E), math.cos(E) - e) for E in anomalies]
    return [[math.cos(v) + e for v in nu], [-math.sin(v) for v in nu], [1.0] * len(times)]


def verify_joint_fits(data, al_design):
    validation = data["rv_validation"]
    epochs = validation["epochs"]
    all_rv = list(zip(epochs["obs_time_rv"], epochs["radial_velocity"], epochs["radial_velocity_error"],
                      epochs["rv_validity_flag"], strict=True))
    valid = [index for index, row in enumerate(all_rv) if row[3]]
    require(len(all_rv) == validation["n_archive_epochs"] == 39, "Archive RV count mismatch")
    require(len(valid) == validation["n_used_epochs"] == 38, "Valid RV count mismatch")

    dilution = data["photocenter_dilution"]
    cases = {fit["case"]: fit for fit in dilution["weighting_cases"]}
    nominal, clipped = cases["both_floors_all"], cases["native_clip_over3"]
    require(nominal["indices"] == valid, "Unexpected floored fit RV indices")
    require(clipped["indices"] == [i for i in valid if i not in validation["native_clipped_indices"]],
            "Unexpected clipped fit RV indices")

    ref = validation["rv_ref_epoch_jd_tcb"]
    fit = data["astrometry_fit"]
    transits = fit["transits"]
    design, c, s = al_design
    orbit = data["orbit"]
    bias = data["coords"]["tentative_zero_point_mas"]
    for case, name in ((nominal, "Floored"), (clipped, "Native clipped")):
        times, rv, native_err, _ = zip(*(all_rv[i] for i in case["indices"]), strict=True)
        errors = [math.hypot(err, case["rv_quadrature_floor_kms"]) for err in native_err]
        period, ecc, peri_jd = (case[k] for k in ("period_days", "eccentricity", "t_peri_jd_tcb"))
        terms = rv_design(times, period, ecc, peri_jd - ref)
        (rv_cos, rv_sin, gamma), rv_residuals = weighted_fit(terms, rv, errors)
        k = math.hypot(rv_cos, rv_sin)
        check("RV amplitude", k, case["k1_kms"])
        check("RV argument of periastron", math.degrees(math.atan2(rv_sin, rv_cos)) % 360, case["omega_rv_deg"])
        check("RV zero point", gamma, case["gamma_kms"])
        check("RV chi-square", chi2(rv_residuals, errors), case["rv"]["chi2"])

        al_errors = [math.hypot(err, case["ast_jitter_mas"]) for err in transits["sigma_al"]]
        columns = orbital_columns(transits["t_days"], c, s, period, ecc,
                                  peri_jd - fit["transits_ref_epoch_jd_tcb"])
        coeffs, al_residuals = weighted_fit(design + columns, transits["w_al"], al_errors)
        raw = coeffs[4]
        a, b, f, g = coeffs[5:]
        u, v = (a*a + b*b + f*f + g*g) / 2, a*g - b*f
        a0 = math.sqrt(u + math.sqrt(max(0, u*u - v*v)))
        inclination = math.acos(v / a0**2)
        a1 = k * period * DAY_SECONDS * math.sqrt(1 - ecc**2) / (math.tau * AU_KM * math.sin(inclination))
        check("Astrometric axis", a0, case["a0_mas"])
        check("Raw parallax", raw, case["parallax_raw_mas"])
        check("Corrected parallax", raw - bias, case["parallax_corrected_mas"])
        check("RV axis", a1, case["a1_au"])
        check("Deprojected RV mass function", a1**3 / (period / YEAR_DAYS)**2, case["f_rv_deprojected_msun"])
        check("Corrected ratio", a0 / ((raw - bias) * a1), case["a0_over_a1_corrected"])
        check("Raw ratio", a0 / (raw * a1), case["a0_over_a1_raw"])
        check("Joint chi-square", chi2(al_residuals, al_errors) + chi2(rv_residuals, errors), case["chi2"])
        if case is nominal:
            for key, value in zip("ABFG", coeffs[5:], strict=True):
                check(f"Joint Thiele-Innes {key}", value, orbit["thiele_innes_mas"][key])
        print(f"{name} ({len(times)} RVs): K1 = {k:.4f} km/s, "
              f"a0/a1 = {a0 / ((raw - bias) * a1):.4f} corrected / {a0 / (raw * a1):.4f} raw")
    return nominal, clipped


def verify_mass_grid(data):
    light, coords = data["mass_and_light"], data["coords"]
    catalogue = data["orbit"]["catalogue"]
    f = light["mass_functions_by_case_msun"][0]
    for branch in ("corrected", "raw"):
        a0 = catalogue["catalogue_a0_mas"] / coords[f"parallax_{branch}_mas"]
        function = a0**3 / (catalogue["catalogue_period_days"] / YEAR_DAYS)**2
        check(f"Catalogue {branch} dark mass function", function, f[f"catalogue_{branch}"])
    mass_grid = light["mass_grid"]
    require([entry["m1"] for entry in mass_grid] == [0.85, 0.95, 1.05, 1.147, 1.25, 1.4],
            "Unexpected primary mass grid")
    for row in mass_grid:
        for mass_case, function in f.items():
            check(f"Mass at {row['m1']} solar masses, {mass_case}", companion_mass(function, row["m1"]), row[mass_case])
    nominal = next(entry for entry in mass_grid if entry["m1"] == light["m1_msun"])
    check("Nominal dark minimum", nominal["catalogue_corrected"], light["m2_min_msun"])
    check("Nominal floored RV mass", nominal["cached_weights_all_rv_deprojected"], light["m2_from_a1_msun"])
    print(f"Mass grid ({len(mass_grid)} primary masses): nominal corrected dark "
          f"{light['m2_min_msun']:.3f} and floored RV {light['m2_from_a1_msun']:.3f} solar masses")


def verify_profile_statistics(data, nominal, clipped):
    dilution = data["photocenter_dilution"]
    for label, case, prefix in (("floored", nominal, ""), ("native_clipped", clipped, "native_clipped_")):
        orientation = case["common_orientation"]
        for branch in ("corrected", "raw"):
            baseline = orientation[f"{branch}_free"]["chi2"]
            dark = orientation[f"{branch}_dark"]
            check("Dark ratio", dark["ratio"], 1)
            check("Dark fit chi-square", dark["chi2"], dark["chi2_ast"] + dark["chi2_rv"])
            check("Dark delta chi-square", dark["chi2"] - baseline, dilution[f"{prefix}forced_dark_delta_chi2_{branch}"])
            rows = [row for row in data["mass_and_light"]["companion_light_profiles"]
                    if row["weighting"] == label and row["parallax"] == branch]
            models = {"single_MS", "equal_MS_MS", "WD_plus_K_dwarf", "WD_plus_M_dwarf", "cool_WD_WD"}
            require({(row["m1_msun"], row["model"]) for row in rows}
                    == {(mass, model) for mass in (0.85, 0.95, 1.05, 1.147, 1.25, 1.4) for model in models},
                    "Incomplete companion light profiles")
            for row in rows:
                best = row["best"]
                check("Profile optimum", best["chi2"], min(v["chi2"] for v in row["branches"].values()))
                check("Profile delta chi-square", best["chi2"] - baseline, best["delta_chi2_vs_common_orientation_free"])
    print("Dark and companion-light profile statistics verified.")


def verify_ephemeris(data):
    o, rv = data["orbit"], data["rv_validation"]
    period, e, peri = o["period_days"], o["eccentricity"], o["t_peri_jd_tcb"]
    omega = math.radians(o["rv_omega_deg"])
    events = data["quadratures"]
    require({event["event"] for event in events} == {"RV minimum", "RV maximum"}, "Missing RV extremum")
    for event in events:
        jd = event["jd_tcb"]
        phase = (jd - peri) / period % 1
        check("RV extremum phase", phase, event["orbital_phase"])
        check("RV extremum time origin", jd - data["ref_epoch_jd_tcb"], event["t_event_tcb_days"])
        sign = 1 if event["event"] == "RV maximum" else -1
        check("Extremum velocity term", rv["K1_rv_kms"] * (sign + e * math.cos(omega)), event["rv_offset_kms"])
        check("Extremum velocity", rv["gamma_kms"] + event["rv_offset_kms"], event["predicted_rv_kms"])
        c, s, _ = rv_design([jd - peri], period, e, 0)
        actual_rv = rv["gamma_kms"] + rv["K1_rv_kms"] * (c[0] * math.cos(omega) + s[0] * math.sin(omega))
        check("Keplerian velocity at extremum", actual_rv, event["predicted_rv_kms"])
    next_peri = o["next_periastron"]["periastron_next_jd_tcb"]
    cycles = (next_peri - peri) / period
    check("Predicted periastron cycle", cycles, round(cycles))
    print("Observing ephemeris verified.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--canonical", type=Path)
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    results = json.loads((here / "results.json").read_text(encoding="utf-8"))
    require(results["source_id"] == SOURCE_ID and results["schema_version"] == 1, "Wrong Gaia source or schema")
    verify_canonical(results, args.canonical)
    design = verify_astrometry(results)
    nominal, clipped = verify_joint_fits(results, design)
    verify_mass_grid(results)
    verify_profile_statistics(results, nominal, clipped)
    verify_ephemeris(results)
    if args.canonical:
        print("results.json matches canonical_physics.json and the canonical SHA-256.")
    else:
        print("results.json matches the canonical SHA-256.")


if __name__ == "__main__":
    main()
