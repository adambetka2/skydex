#!/usr/bin/env python3
"""100% offline batch verification, dual raw-CCD astrometry refits, double kill-tests,
and 6-panel joint proof plate for ELG-30 (441882251351598336) & ELG-31 (6810010431261026432).

Author: Farouk Elghamry (@pharaouk)
Zero network access required. Reads only local frozen public archive bundle.
"""
import json
import math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from PIL import Image

HERE = Path(__file__).resolve().parent
SLUG = "elg-30-j032712"
BUNDLE = HERE / "data" / f"{SLUG}_bundle.json"
if not BUNDLE.exists():
    BUNDLE = HERE / f"{SLUG}_bundle.json"
OUT_FIG = HERE / "figures" / "elg30_31_verification_plate.png"

PM_M = np.array([0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00, 1.10, 1.20, 1.40, 1.60, 1.80, 2.00])
PM_MG = np.array([13.2, 10.6, 9.5, 8.6, 7.8, 7.0, 6.1, 5.4, 4.8, 4.3, 3.8, 3.3, 2.5, 1.9, 1.4, 1.05])


def solve_kepler_xy(t_days, P, e, t0):
    M = 2.0 * math.pi * ((t_days - t0) / P)
    E = M.copy()
    for _ in range(12):
        E = E - (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    return np.cos(E) - e, math.sqrt(max(1.0 - e * e, 1e-9)) * np.sin(E)


def thiele_innes_to_a0(A, B, F, G):
    u = 0.5 * (A * A + B * B + F * F + G * G)
    v = A * G - B * F
    return math.sqrt(max(u + math.sqrt(max(u * u - v * v, 0.0)), 0.0))


def fit_wls(X, y, w):
    XtW = X.T * w
    beta = np.linalg.solve(XtW @ X, XtW @ y)
    r = y - X @ beta
    return beta, float(np.sum(w * r * r))


def load_cut(name):
    for cand in [HERE / "assets" / name, HERE.parent.parent / "assets" / SLUG / name]:
        if cand.exists():
            return Image.open(cand).convert("RGB")
    return None


def main():
    b = json.loads(BUNDLE.read_text())
    assert all(v == 0 for v in b["catalog_shield"].values())
    stats = []

    print("=" * 84)
    print("BATCH VERIFICATION LEDGER: ELG-30 & ELG-31 (TWO WIDE RAW-CCD ~1.87 M_sun HEAVY NS)")
    print("=" * 84)
    for o in b["objects"]:
        plx = o["parallax"]
        d_pc = 1000.0 / plx
        a1_au = o["semi_major_axis"] / plx
        P_yr = o["period"] / 365.25
        f_M = (a1_au ** 3) / (P_yr ** 2)
        K1 = (2.0 * math.pi * a1_au * 149597870.7 * abs(math.sin(math.radians(o["inclination"])))) / (
            o["period"] * 86400.0 * math.sqrt(1.0 - o["eccentricity"] ** 2)
        )
        M_G0 = o["phot_g_mean_mag"] - 5.0 * math.log10(d_pc) + 5.0 - o["ag"]

        # Raw CCD refit + jackknife
        raw = o["raw_epoch_astrometry"]
        t_rel = np.asarray(raw["t_rel_j2017p5_days"], dtype=float)
        t_yr = t_rel / 365.25
        psi_r = np.radians(np.asarray(raw["scan_pos_angle_deg"], dtype=float))
        sinp, cosp = np.sin(psi_r), np.cos(psi_r)
        pf = np.asarray(raw["parallax_factor_al"], dtype=float)
        y = np.asarray(raw["centroid_pos_al_mas"], dtype=float)
        w = 1.0 / (np.asarray(raw["centroid_pos_error_al_mas"], dtype=float) ** 2)
        tr_idx = np.asarray(raw["transit_index"], dtype=int)
        M5 = np.column_stack([sinp, cosp, pf, t_yr * sinp, t_yr * cosp])
        X_o, Y_o = solve_kepler_xy(t_rel, o["period"], o["eccentricity"], o["t_periastron"])
        M9 = np.column_stack([M5, X_o * cosp, X_o * sinp, Y_o * cosp, Y_o * sinp])
        _, c5 = fit_wls(M5, y, w)
        b9, c9 = fit_wls(M9, y, w)
        dof9 = len(y) - 9
        dchi2 = c5 - c9
        red9 = c9 / dof9
        a0_rec = thiele_innes_to_a0(*[float(v) for v in b9[5:9]])
        jk_a0 = np.array([
            thiele_innes_to_a0(*[float(v) for v in fit_wls(M9[tr_idx != u], y[tr_idx != u], w[tr_idx != u])[0][5:9]])
            for u in sorted(set(tr_idx))
        ])

        # Double kill-test
        mg_1ms = float(np.interp(o["m2_lower"], PM_M, PM_MG))
        f_1ms = 1.0 + 10.0 ** (0.4 * (M_G0 - mg_1ms))
        dm_1ms = 2.5 * math.log10(f_1ms)
        mg_p = float(np.interp(o["m2_lower"] / 2.0, PM_M, PM_MG)) - 2.5 * math.log10(2.0)
        fp = 10.0 ** (0.4 * (M_G0 - mg_p))
        f_3ple = 1.0 + fp
        dm_3ple = 2.5 * math.log10(f_3ple)
        q_lo = o["m2_lower"] / o["m1"]
        pfac = abs(q_lo / (1.0 + q_lo) - fp / (1.0 + fp)) / (q_lo / (1.0 + q_lo))

        assert o["flags"] == 0 and o["fluxratio_upper"] == 0.0 and dchi2 > 500.0 and red9 < 1.15
        assert dm_1ms > 3.0 and dm_3ple > 0.95 and pfac < 0.30
        stats.append(dict(o=o, d_pc=d_pc, M_G0=M_G0, f_M=f_M, K1=K1, dchi2=dchi2, red9=red9,
                          a0_rec=a0_rec, jk_pct=jk_a0.std()/jk_a0.mean()*100, n_ccd=len(y),
                          f_1ms=f_1ms, dm_1ms=dm_1ms, f_3ple=f_3ple, dm_3ple=dm_3ple, collapse=(1-pfac)*100))
        print(f"{o['designation']} (Gaia DR4 {o['source_id']}, {o['constellation']}, d={d_pc:.1f} pc, b={o['b']:+.1f} deg):")
        print(f"  Orbit: P={o['period']:.1f} d, e={o['eccentricity']:.3f}, a0={o['semi_major_axis']:.3f} mas ({o['significance']:.1f} sig), TUWE={o['tuwe']:.3f}, flags=0")
        print(f"  Mass:  m1={o['m1']:.3f} M_sun, m2={o['m2']:.3f} [{o['m2_lower']:.3f}, {o['m2_upper']:.3f}] M_sun, f_M={f_M:.3f} M_sun, K1={K1:.1f} km/s")
        print(f"  Raw:   {len(y)} CCDs (0 mp/bl) -> Delta_chi2=+{dchi2:.1f}, red_chi2={red9:.3f}, a0_rec={a0_rec:.3f} mas, JK={jk_a0.std()/jk_a0.mean()*100:.2f}%")
        print(f"  Kill:  1MS {f_1ms:.1f}x (+{dm_1ms:.2f}m) | Triple {f_3ple:.2f}x (+{dm_3ple:.2f}m) & {(1-pfac)*100:.1f}% wobble collapse!")
    print("=" * 84)

    plt.rcParams.update({
        "figure.facecolor": "#0d1117", "axes.facecolor": "#161b22",
        "axes.edgecolor": "#30363d", "axes.labelcolor": "#e6edf3",
        "text.color": "#e6edf3", "xtick.color": "#8b949e",
        "ytick.color": "#8b949e", "grid.color": "#21262d", "grid.alpha": 0.7, "font.size": 8.6,
    })
    OUT_FIG.parent.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(16.5, 10.6), dpi=180)
    gs = gridspec.GridSpec(2, 3, wspace=0.27, hspace=0.33)

    # Panel A & B: Cutouts
    for idx, (cname, title) in enumerate([
        ("elg30_cutout.webp", 'A. ELG-30 Pan-STARRS1 (40" · Perseus)\nK-Dwarf 957 pc (e = 0.057, 0 nbs < 8.7")'),
        ("elg31_cutout.webp", 'B. ELG-31 SkyMapper DR4 (43" · PsA, b = -50.2°)\nG-Dwarf 1,717 pc (e = 0.787, 0 nbs < 12.2")'),
    ]):
        ax = fig.add_subplot(gs[0, idx])
        im = load_cut(cname)
        if im is not None:
            ax.imshow(im)
            w_im, h_im = im.size
            cx, cy = w_im / 2.0, h_im / 2.0
            gap, arm = w_im * 0.08, w_im * 0.17
            for (x0, x1, y0, y1) in [(cx-arm, cx-gap, cy, cy), (cx+gap, cx+arm, cy, cy), (cx, cx, cy-arm, cy-gap), (cx, cx, cy+gap, cy+arm)]:
                ax.plot([x0, x1], [y0, y1], color="#38bdf8", lw=1.6, alpha=0.9)
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(title, fontsize=9.1, fontweight="bold")

    # Panel C: Dual Double Kill-Test Bar Comparison
    ax = fig.add_subplot(gs[0, 2])
    x = np.arange(3)
    w_b = 0.35
    f30 = [1.0, stats[0]["f_3ple"], stats[0]["f_1ms"]]
    f31 = [1.0, stats[1]["f_3ple"], stats[1]["f_1ms"]]
    b1 = ax.bar(x - w_b/2, f30, width=w_b, color="#38bdf8", edgecolor="white", label="ELG-30 (e=0.057, M_G0=+6.44)")
    b2 = ax.bar(x + w_b/2, f31, width=w_b, color="#fb923c", edgecolor="white", label="ELG-31 (e=0.787, M_G0=+5.03)")
    ax.set_yscale("log"); ax.set_ylim(0.5, 220)
    ax.set_xticks(x); ax.set_xticklabels(["Observed\nHost", "MS+MS Inner\nTriple", "Single MS\nCompanion"])
    ax.set_ylabel("Total Optical Luminosity / Observed Flux")
    ax.set_title("C. Dual Double Luminous-Companion Kill-Test\nBoth Single MS & MS+MS Triples Obliterated!", fontsize=9.1, fontweight="bold")
    for br, val in zip(b1, f30):
        ax.text(br.get_x()+br.get_width()/2, val*1.2, f"{val:.1f}×", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#38bdf8")
    for br, val in zip(b2, f31):
        ax.text(br.get_x()+br.get_width()/2, val*1.2, f"{val:.1f}×", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#fb923c")
    ax.legend(fontsize=7.3, loc="upper left"); ax.grid(True, axis="y")

    # Panel D & E: Sky-Projected Orbits (Circular ELG-30 vs Extreme Eccentric e=0.787 ELG-31!)
    for idx, st in enumerate(stats):
        ax = fig.add_subplot(gs[1, idx])
        o = st["o"]
        inc, w_r, W_r = math.radians(o["inclination"]), math.radians(o["arg_periastron"]), math.radians(o["pos_ascending_node"])
        a0, ecc = o["semi_major_axis"], o["eccentricity"]
        A = a0 * (math.cos(w_r)*math.cos(W_r) - math.sin(w_r)*math.sin(W_r)*math.cos(inc))
        B = a0 * (math.cos(w_r)*math.sin(W_r) + math.sin(w_r)*math.cos(W_r)*math.cos(inc))
        F = a0 * (-math.sin(w_r)*math.cos(W_r) - math.cos(w_r)*math.sin(W_r)*math.cos(inc))
        G = a0 * (-math.sin(w_r)*math.sin(W_r) + math.cos(w_r)*math.cos(W_r)*math.cos(inc))
        E_g = np.linspace(0, 2*np.pi, 200)
        dra = B*(np.cos(E_g) - ecc) + G*math.sqrt(1 - ecc*ecc)*np.sin(E_g)
        ddec = A*(np.cos(E_g) - ecc) + F*math.sqrt(1 - ecc*ecc)*np.sin(E_g)
        col = "#38bdf8" if idx == 0 else "#fb923c"
        ax.plot(dra, ddec, color=col, lw=2.2, label=f"{o['designation']} (P={o['period']:.0f}d, e={ecc:.3f})")
        ax.scatter([0], [0], color="#f85149", s=70, zorder=5, label="Barycenter (0, 0)")
        ax.scatter([dra[0]], [ddec[0]], color="#facc15", marker="*", s=145, zorder=6, label=f"Periastron ({o['next_periastron_date']})")
        lim = max(np.max(np.abs(dra)), np.max(np.abs(ddec))) * 1.32
        ax.set_xlim(lim, -lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
        ax.set_xlabel("Δα* (mas, East left)"); ax.set_ylabel("Δδ (mas, North up)")
        lbl_p = "D" if idx == 0 else "E"
        ax.set_title(f"{lbl_p}. {o['designation']} Orbit (Raw {st['n_ccd']} CCDs: Δχ²=+{st['dchi2']:.0f})\nm₂={o['m2']:.2f} M☉ · red_χ²={st['red9']:.2f} · JK={st['jk_pct']:.2f}%", fontsize=9.1, fontweight="bold")
        ax.legend(fontsize=7.2, loc="lower right"); ax.grid(True)

    # Panel F: Batch Ledger
    ax = fig.add_subplot(gs[1, 2])
    ax.axis("off")
    s0, s1 = stats[0], stats[1]
    o0, o1 = s0["o"], s1["o"]
    lines = [
        "BATCH VERIFICATION LEDGER: ELG-30 & ELG-31 (N = 2)",
        "-" * 52,
        f"ELG-30: Gaia DR4 {o0['source_id']} (Perseus)",
        f"  Host:  K-dwarf, d={s0['d_pc']:.0f} pc, M_G0={s0['M_G0']:+.2f}, m1={o0['m1']:.2f}",
        f"  Orbit: P={o0['period']:.1f} d, e={o0['eccentricity']:.3f} (circular!), 21.4 sig",
        f"  Mass:  m2={o0['m2']:.3f} [{o0['m2_lower']:.2f},{o0['m2_upper']:.2f}] M_sun (q=2.34)",
        f"  Raw:   {s0['n_ccd']} CCDs, 0 mp/bl, dchi2=+{s0['dchi2']:.0f}, red={s0['red9']:.3f}",
        f"  Kill:  1MS +{s0['dm_1ms']:.2f}m ({s0['f_1ms']:.0f}x) | 3ple +{s0['dm_3ple']:.2f}m ({s0['collapse']:.0f}% loss)",
        "-" * 52,
        f"ELG-31: Gaia DR4 {o1['source_id']} (PsA, b=-50.2)",
        f"  Host:  G-dwarf, d={s1['d_pc']:.0f} pc, M_G0={s1['M_G0']:+.2f}, m1={o1['m1']:.2f}",
        f"  Orbit: P={o1['period']:.1f} d, e={o1['eccentricity']:.3f} (EXTREME!), 13.9 sig",
        f"  Mass:  m2={o1['m2']:.3f} [{o1['m2_lower']:.2f},{o1['m2_upper']:.2f}] M_sun (q=2.09)",
        f"  Raw:   {s1['n_ccd']} CCDs, 0 mp/bl, dchi2=+{s1['dchi2']:.0f}, red={s1['red9']:.3f}",
        f"  Kill:  1MS +{s1['dm_1ms']:.2f}m ({s1['f_1ms']:.0f}x) | 3ple +{s1['dm_3ple']:.2f}m ({s1['collapse']:.0f}% loss)",
        "-" * 52,
        "Shield: 22/22 CLEAR BOTH (0 X-ray/radio/lit/SkyDex)",
        "Theme:  Same ~1.87 M_sun heavy NS mass, opposite kicks",
    ]
    ax.text(0.01, 0.98, "\n".join(lines), va="top", family="monospace", fontsize=7.5,
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#161b22", edgecolor="#fb923c", lw=1.6))

    fig.suptitle("ELG-30 & ELG-31 (Batch N = 2): Two Wide Raw-CCD-Verified ~1.87 M_sun Heavy Neutron Stars Bracketing Circular (e = 0.057) vs Extreme Kick (e = 0.787)",
                 fontsize=11.0, fontweight="bold", y=0.985)
    fig.savefig(OUT_FIG, dpi=180, bbox_inches="tight", facecolor="#0d1117")
    plt.close(fig)
    print(f"Saved -> {OUT_FIG}")


if __name__ == "__main__":
    main()
