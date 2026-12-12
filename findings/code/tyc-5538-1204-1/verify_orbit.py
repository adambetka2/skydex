"""Standalone physics verification for TYC 5538-1204-1 (Gaia DR4 3529644118588281344).

Recomputes the astrometric mass function, companion mass if dark,
predicted radial-velocity semi-amplitude, and observed Gaia DR4 RV consistency
from public Gaia DR4 astrometry and epoch RVs.
"""
import json
import math
from pathlib import Path


def solve_companion_mass(f_ast_msun: float, m1_msun: float) -> float:
    """Solve M2^3 / (M1 + M2)^2 = f_ast for dark companion mass M2 (M_sun)."""
    lo, hi = 0.0, 100.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        val = (mid ** 3) / ((m1_msun + mid) ** 2)
        if val < f_ast_msun:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _solve(matrix, rhs):
    """Gaussian elimination with partial pivoting."""
    n = len(rhs)
    a = [row[:] + [rhs[i]] for i, row in enumerate(matrix)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(a[r][col]))
        a[col], a[piv] = a[piv], a[col]
        for r in range(col + 1, n):
            factor = a[r][col] / a[col][col]
            for k in range(col, n + 1):
                a[r][k] -= factor * a[col][k]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        x[i] = (a[i][n] - sum(a[i][k] * x[k] for k in range(i + 1, n))) / a[i][i]
    return x


def _residuals(transits, signal):
    """Weighted 5-parameter single-star fit (offsets, proper motion, parallax) to w - signal. Returns (rms, chi2/dof)."""
    t, w, s = transits["t_days"], transits["w_al_mas"], transits["sigma_al_mas"]
    th, pf = transits["scan_angle_rad"], transits["parallax_factor_al"]
    tm = sum(t) / len(t)
    rows = [[math.sin(a), math.cos(a), (ti - tm) / 365.25 * math.sin(a), (ti - tm) / 365.25 * math.cos(a), p]
            for ti, a, p in zip(t, th, pf)]
    y = [wi - gi for wi, gi in zip(w, signal)]
    ata = [[sum(r[i] * r[j] / si ** 2 for r, si in zip(rows, s)) for j in range(5)] for i in range(5)]
    atb = [sum(r[i] * yi / si ** 2 for r, yi, si in zip(rows, y, s)) for i in range(5)]
    coef = _solve(ata, atb)
    res = [yi - sum(c * ri for c, ri in zip(coef, r)) for yi, r in zip(y, rows)]
    n = len(res)
    return math.sqrt(sum(x * x for x in res) / n), sum((x / si) ** 2 for x, si in zip(res, s)) / (n - 5)


def orbit_signal(transits, orb):
    """Along-scan signal of the published orbit: Thiele-Innes constants from a0, i, omega, Omega; nothing fitted."""
    a, e, p = orb["semi_major_axis_mas"], orb["eccentricity"], orb["period_days"]
    inc, om, node = (math.radians(orb[k]) for k in ("inclination_deg", "arg_periastron_deg", "pos_ascending_node_deg"))
    A = a * (math.cos(om) * math.cos(node) - math.sin(om) * math.sin(node) * math.cos(inc))
    B = a * (math.cos(om) * math.sin(node) + math.sin(om) * math.cos(node) * math.cos(inc))
    F = a * (-math.sin(om) * math.cos(node) - math.cos(om) * math.sin(node) * math.cos(inc))
    G = a * (-math.sin(om) * math.sin(node) + math.cos(om) * math.cos(node) * math.cos(inc))
    out = []
    for ti, th in zip(transits["t_days"], transits["scan_angle_rad"]):
        m = 2.0 * math.pi * (ti - orb["t_periastron_days_j2017p5"]) / p
        E = m
        for _ in range(60):
            E -= (E - e * math.sin(E) - m) / (1.0 - e * math.cos(E))
        x, y = math.cos(E) - e, math.sqrt(1.0 - e * e) * math.sin(E)
        out.append((B * x + G * y) * math.sin(th) + (A * x + F * y) * math.cos(th))
    return out


def main() -> None:
    data = json.loads((Path(__file__).resolve().parent / "results.json").read_text())
    orb = data["gaia_dr4_nss_two_body_orbit"]
    rv = data["rv_epochs"]

    # The superseded raw-parallax calculation is preserved in results.json.
    inputs = data["corrected_inputs"]
    plx = inputs["parallax_mas"]
    p_days = orb["period_days"]
    e = orb["eccentricity"]
    inc_rad = math.radians(orb["inclination_deg"])
    a0 = orb["semi_major_axis_mas"]

    # Astrometric mass function f_ast = (a0 / plx)^3 / (P_yr)^2
    f_ast = ((a0 / plx) ** 3) / ((p_days / 365.25) ** 2)
    m1 = inputs["m1_msun"]
    m2_dark = solve_companion_mass(f_ast, m1)

    # Predicted RV semi-amplitude K1 assuming negligible companion light
    a1_au = a0 / plx
    au_km = 149_597_870.7
    k1_pred = (2.0 * math.pi * a1_au * au_km * math.sin(inc_rad)) / (p_days * 86400.0 * math.sqrt(1.0 - e * e))

    rv_vals = rv["radial_velocity_kms"]
    rv_ptp = max(rv_vals) - min(rv_vals)
    # Recomputed from the 56 transits, not read from stored values.
    transits = data["astrometry_transits"]
    signal = orbit_signal(transits, orb)
    rms_single, chi2_single = _residuals(transits, [0.0] * len(signal))
    rms_orbit, chi2_orbit = _residuals(transits, signal)
    rms_ratio = rms_single / rms_orbit
    signal_rms = math.sqrt(sum(x * x for x in signal) / len(signal))

    print(f"Object: {data['name']} (Gaia DR4 {data['source_id']})")
    print(f"  Corrected parallax: {plx:.5f} mas (d = {1000.0/plx:.1f} pc, a0 = {a1_au:.3f} au)")
    print(f"  Orbit: P = {p_days:.1f} d, e = {e:.3f}, i = {orb['inclination_deg']:.2f} deg, a0 = {a0:.3f} mas")
    print(f"  Along-scan RMS collapse (5-param single-star -> orbit): {rms_single:.4f} -> {rms_orbit:.4f} mas ({rms_ratio:.1f}x; chi2/dof {chi2_single:.0f} -> {chi2_orbit:.2f}; published orbit held fixed)")
    print(f"  Astrometric mass function f_ast = {f_ast:.4f} M_sun")
    print(f"  Mass if dark (M1={m1:.3f} +/- {inputs['m1_sigma_msun']:.3f} M_sun): M2 = {m2_dark:.2f} M_sun")
    print(f"  Predicted astrometric K1 = {k1_pred:.2f} km/s (2*K1 = {2*k1_pred:.2f} km/s)")
    print(f"  Observed Gaia DR4 RV ({rv['n_valid']} valid epochs): peak-to-peak = {rv_ptp:.2f} km/s")


if __name__ == "__main__":
    main()
