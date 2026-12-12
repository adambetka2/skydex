#!/usr/bin/env python3
"""
Deterministic, stdlib-only reproduction script for this SPHEREx DR1 Level-2
spectroscopic follow-up. Reads only the bundled CSV/JSON files in this directory
and reproduces every spectral bin, control-star empirical aperture calibration,
Pass 1 (2025) vs Pass 2 (2026) synthetic W1/W2 magnitude and flux shift,
4.27 um CO2 ice optical depth, blank-sky null check, and plot series point.
"""
from __future__ import annotations

import csv
import json
import math
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

F0_W1_MJY = 309540.0
F0_W2_MJY = 171787.0

SPEC_BINS = [
    (0.75, 1.11),
    (1.11, 1.64),
    (1.64, 2.42),
    (2.42, 2.85),
    (2.85, 3.20),
    (3.20, 3.65),
    (3.65, 4.08),
    (4.08, 4.20),
    (4.20, 4.35),
    (4.35, 4.60),
    (4.60, 4.74),
    (4.74, 5.02),
]


def mad_sigma(vals: list[float]) -> float:
    med = statistics.median(vals)
    return 1.4826 * statistics.median([abs(v - med) for v in vals])


def wmean_rows(rows: list[dict], lo: float, hi: float, fc: str = "flux13_mjy", ec: str = "err13_mjy") -> tuple[float | None, float | None, int]:
    pts = []
    for r in rows:
        try:
            wl = float(r["wl_um"])
            f = float(r[fc])
            e = float(r[ec])
        except (ValueError, KeyError, TypeError):
            continue
        if lo <= wl < hi and math.isfinite(f) and math.isfinite(e) and e > 0:
            pts.append((f, e))
    if not pts:
        return None, None, 0
    fs = [p[0] for p in pts]
    es = [p[1] for p in pts]
    if len(fs) >= 4:
        med = statistics.median(fs)
        sc = max(mad_sigma(fs), statistics.median(es))
        kept = [(f, e) for f, e in pts if abs(f - med) <= 3.5 * sc]
        if len(kept) >= 2:
            fs = [p[0] for p in kept]
            es = [p[1] for p in kept]
    ws = [1.0 / (e * e) for e in es]
    sw = sum(ws)
    fm = sum(w * f for w, f in zip(ws, fs)) / sw
    em = 1.0 / math.sqrt(sw)
    if len(fs) >= 3:
        em = max(em, mad_sigma(fs) / math.sqrt(len(fs)))
    return round(fm, 4), round(em, 4), len(fs)


def flux_to_mag(f_mjy: float | None, e_mjy: float | None, f0_mjy: float) -> tuple[float | None, float | None]:
    if f_mjy is None or f_mjy <= 0:
        return None, None
    mag = -2.5 * math.log10(f_mjy / f0_mjy)
    merr = 1.085736 * (e_mjy / f_mjy) if (e_mjy is not None and e_mjy > 0) else None
    return round(mag, 3), (round(merr, 3) if merr is not None else None)


def measure_co2(rows: list[dict], fc: str = "flux13_mjy", ec: str = "err13_mjy") -> dict:
    fb, eb, nb = wmean_rows(rows, 4.02, 4.20, fc, ec)
    fc2, ec2, nc = wmean_rows(rows, 4.20, 4.35, fc, ec)
    fr, er, nr = wmean_rows(rows, 4.35, 4.62, fc, ec)
    if not (fb and fr and fc2 and fb > 0 and fr > 0):
        return {"valid": False, "n_core": nc}
    t = (4.275 - 4.11) / (4.485 - 4.11)
    f_cont = (1.0 - t) * fb + t * fr
    e_cont = math.hypot((1.0 - t) * eb, t * er)
    dip = f_cont - fc2
    dip_err = math.hypot(e_cont, ec2)
    snr_dip = dip / dip_err if dip_err > 0 else 0.0
    tau = math.log(f_cont / fc2) if (fc2 > 0 and f_cont > 0) else None
    tau_err = math.hypot(e_cont / f_cont, ec2 / fc2) if (fc2 > 0 and f_cont > 0) else None
    return {
        "valid": True,
        "blue_cont_mjy": [fb, eb, nb],
        "co2_core_mjy": [fc2, ec2, nc],
        "red_cont_mjy": [fr, er, nr],
        "interp_cont_mjy": round(f_cont, 4),
        "interp_cont_err": round(e_cont, 4),
        "dip_mjy": round(dip, 4),
        "dip_err": round(dip_err, 4),
        "dip_snr": round(snr_dip, 2),
        "tau_co2": round(tau, 3) if tau is not None else None,
        "tau_err": round(tau_err, 3) if tau_err is not None else None,
    }


def compute_all() -> dict:
    with (HERE / "target_spherex_l2.csv").open("r", encoding="utf-8") as fh:
        targ_rows = list(csv.DictReader(fh))
    with (HERE / "controls_l2.csv").open("r", encoding="utf-8") as fh:
        ctrl_all = list(csv.DictReader(fh))
    meta = json.loads((HERE / "calibration_and_neighbors.json").read_text(encoding="utf-8"))
    mjd_split = float(meta["mjd_split"])

    # Partition control rows by role
    by_role: dict[str, list[dict]] = {}
    for r in ctrl_all:
        by_role.setdefault(r["role"], []).append(r)

    # 1. Empirical encircled-energy calibration from 2 simultaneous steady CatWISE control stars
    ee13_w1_list, ee16_w1_list = [], []
    ee13_w2_list, ee16_w2_list = [], []
    ctrl_summaries = []
    for idx, cinfo in enumerate(meta["control_stars"], 1):
        crows = by_role.get(f"ctrl_star_{idx}", [])
        f13_w1, _, _ = wmean_rows(crows, 3.15, 3.65, "flux13_mjy", "err13_mjy")
        f16_w1, _, _ = wmean_rows(crows, 3.15, 3.65, "flux16_mjy", "err16_mjy")
        f13_w2, _, _ = wmean_rows(crows, 4.35, 4.85, "flux13_mjy", "err13_mjy")
        f16_w2, _, _ = wmean_rows(crows, 4.35, 4.85, "flux16_mjy", "err16_mjy")
        ee13_w1 = f13_w1 / float(cinfo["f_w1_mjy"])
        ee16_w1 = f16_w1 / float(cinfo["f_w1_mjy"])
        ee13_w2 = f13_w2 / float(cinfo["f_w2_mjy"])
        ee16_w2 = f16_w2 / float(cinfo["f_w2_mjy"])
        ee13_w1_list.append(ee13_w1); ee16_w1_list.append(ee16_w1)
        ee13_w2_list.append(ee13_w2); ee16_w2_list.append(ee16_w2)
        p1 = [r for r in crows if float(r["mjd"]) < mjd_split]
        p2 = [r for r in crows if float(r["mjd"]) >= mjd_split]
        p1_f, p1_e, p1_n = wmean_rows(p1, 3.80, 5.02, "flux13_mjy", "err13_mjy")
        p2_f, p2_e, p2_n = wmean_rows(p2, 3.80, 5.02, "flux13_mjy", "err13_mjy")
        pct = round(100.0 * (p2_f - p1_f) / p1_f, 2) if (p1_f and p2_f) else None
        ctrl_summaries.append({
            "name": f"CWISE {cinfo['source_name']}",
            "sep_as": cinfo["sep_as"],
            "n_frames": len(crows),
            "catwise_w1": cinfo["w1"],
            "catwise_w2": cinfo["w2"],
            "ee_r8p3_w2": round(ee13_w2, 4),
            "ee_r10p1_w2": round(ee16_w2, 4),
            "pass1_r8p3": [p1_f, p1_e, p1_n],
            "pass2_r8p3": [p2_f, p2_e, p2_n],
            "pass2_vs_pass1_pct": pct,
            "co2_r8p3": measure_co2(crows, "flux13_mjy", "err13_mjy"),
        })

    ee13_w1 = sum(ee13_w1_list) / len(ee13_w1_list)
    ee16_w1 = sum(ee16_w1_list) / len(ee16_w1_list)
    ee13_w2 = sum(ee13_w2_list) / len(ee13_w2_list)
    ee16_w2 = sum(ee16_w2_list) / len(ee16_w2_list)

    # 2. Target binned spectrum
    binned = []
    for lo, hi in SPEC_BINS:
        f13, e13, n13 = wmean_rows(targ_rows, lo, hi, "flux13_mjy", "err13_mjy")
        f16, e16, n16 = wmean_rows(targ_rows, lo, hi, "flux16_mjy", "err16_mjy")
        if n13 == 0:
            continue
        binned.append({
            "wl_lo": lo, "wl_hi": hi, "wl_mid": round(0.5 * (lo + hi), 3), "n": n13,
            "f13_mjy": f13, "e13_mjy": e13, "snr13": round(f13 / e13, 2) if e13 else None,
            "f16_mjy": f16, "e16_mjy": e16, "snr16": round(f16 / e16, 2) if e16 else None,
        })

    # 3. Target epochs (combined, Pass 1, Pass 2)
    def summarize_ep(sub: list[dict], lbl: str) -> dict:
        mjds = [float(r["mjd"]) for r in sub]
        mmed = statistics.median(mjds)
        yr = 2000.0 + (mmed - 51544.5) / 365.25
        f13_w1, e13_w1, n_w1 = wmean_rows(sub, 3.15, 3.65, "flux13_mjy", "err13_mjy")
        f13_w2, e13_w2, n_w2 = wmean_rows(sub, 4.35, 4.85, "flux13_mjy", "err13_mjy")
        f16_w2, e16_w2, _ = wmean_rows(sub, 4.35, 4.85, "flux16_mjy", "err16_mjy")
        f13_wi, e13_wi, n_wi = wmean_rows(sub, 3.80, 5.02, "flux13_mjy", "err13_mjy")
        f16_wi, e16_wi, _ = wmean_rows(sub, 3.80, 5.02, "flux16_mjy", "err16_mjy")
        f20_wi, e20_wi, _ = wmean_rows(sub, 3.80, 5.02, "flux20_mjy", "err20_mjy")
        w1_c = (f13_w1 / ee13_w1) if f13_w1 is not None else None
        w1_ce = (e13_w1 / ee13_w1) if e13_w1 is not None else None
        w2_13c = (f13_w2 / ee13_w2) if f13_w2 is not None else None
        w2_13ce = (e13_w2 / ee13_w2) if e13_w2 is not None else None
        w2_16c = (f16_w2 / ee16_w2) if f16_w2 is not None else None
        w2_16ce = (e16_w2 / ee16_w2) if e16_w2 is not None else None
        w1m, w1me = flux_to_mag(w1_c, w1_ce, F0_W1_MJY)
        w2m13, w2me13 = flux_to_mag(w2_13c, w2_13ce, F0_W2_MJY)
        w2m16, w2me16 = flux_to_mag(w2_16c, w2_16ce, F0_W2_MJY)
        return {
            "label": lbl,
            "n_frames": len(sub),
            "mjd_min": round(min(mjds), 2),
            "mjd_max": round(max(mjds), 2),
            "year_med": round(yr, 3),
            "W1_r8p3_raw": [f13_w1, e13_w1, n_w1],
            "W1_r8p3_corr_mag": [w1m, w1me],
            "W2_r8p3_raw": [f13_w2, e13_w2, n_w2],
            "W2_r8p3_corr_mjy": [round(w2_13c, 4) if w2_13c else None, round(w2_13ce, 4) if w2_13ce else None],
            "W2_r8p3_corr_mag": [w2m13, w2me13],
            "W2_r10p1_raw": [f16_w2, e16_w2, n_w2],
            "W2_r10p1_corr_mag": [w2m16, w2me16],
            "wide_3p8_5p0_r8p3": [f13_wi, e13_wi, n_wi],
            "wide_3p8_5p0_r10p1": [f16_wi, e16_wi, n_wi],
            "wide_3p8_5p0_r12p9": [f20_wi, e20_wi, n_wi],
            "co2_r8p3": measure_co2(sub, "flux13_mjy", "err13_mjy"),
            "co2_r10p1": measure_co2(sub, "flux16_mjy", "err16_mjy"),
        }

    p1_rows = [r for r in targ_rows if float(r["mjd"]) < mjd_split]
    p2_rows = [r for r in targ_rows if float(r["mjd"]) >= mjd_split]
    ep_all = summarize_ep(targ_rows, "combined")
    ep_p1 = summarize_ep(p1_rows, "pass1")
    ep_p2 = summarize_ep(p2_rows, "pass2")

    d13 = ep_p2["wide_3p8_5p0_r8p3"][0] - ep_p1["wide_3p8_5p0_r8p3"][0]
    e13 = math.hypot(ep_p2["wide_3p8_5p0_r8p3"][1], ep_p1["wide_3p8_5p0_r8p3"][1])
    d16 = ep_p2["wide_3p8_5p0_r10p1"][0] - ep_p1["wide_3p8_5p0_r10p1"][0]
    e16 = math.hypot(ep_p2["wide_3p8_5p0_r10p1"][1], ep_p1["wide_3p8_5p0_r10p1"][1])
    pass_diff = {
        "delta_r8p3_mjy": round(d13, 4),
        "err_r8p3_mjy": round(e13, 4),
        "snr_r8p3": round(d13 / e13, 2),
        "pct_r8p3": round(100.0 * d13 / ep_p1["wide_3p8_5p0_r8p3"][0], 1),
        "delta_r10p1_mjy": round(d16, 4),
        "err_r10p1_mjy": round(e16, 4),
        "snr_r10p1": round(d16 / e16, 2),
        "pct_r10p1": round(100.0 * d16 / ep_p1["wide_3p8_5p0_r10p1"][0], 1),
    }

    # Centroid on SNR >= 3 frames in 3.8-5.0 um
    dras, ddecs, cofs = [], [], []
    for r in targ_rows:
        try:
            if 3.80 <= float(r["wl_um"]) <= 5.02 and float(r["snr16"]) >= 3.0:
                dras.append(float(r["dra_as"])); ddecs.append(float(r["ddec_as"])); cofs.append(float(r["c_off_as"]))
        except (ValueError, TypeError):
            pass

    # Blank sky & optional in-field known YSO
    blk_rows = by_role.get("blank_sky", [])
    blk_all = wmean_rows(blk_rows, 3.80, 5.02, "flux13_mjy", "err13_mjy")
    blk_p1 = wmean_rows([r for r in blk_rows if float(r["mjd"]) < mjd_split], 3.80, 5.02, "flux13_mjy", "err13_mjy")
    blk_p2 = wmean_rows([r for r in blk_rows if float(r["mjd"]) >= mjd_split], 3.80, 5.02, "flux13_mjy", "err13_mjy")

    yso_rows = by_role.get("neighbor_yso", [])
    yso_sum = None
    if yso_rows:
        yw2_f, yw2_e, yw2_n = wmean_rows(yso_rows, 4.35, 4.85, "flux13_mjy", "err13_mjy")
        yso_sum = {
            "name": meta["neighbor_yso"]["name"],
            "n_frames": len(yso_rows),
            "W2_r8p3_raw": [yw2_f, yw2_e, yw2_n],
            "co2_r8p3": measure_co2(yso_rows, "flux13_mjy", "err13_mjy"),
        }

    # Plot series (real SPHEREx DR1 Level-2 binned fluxes, plus Pass 1 & Pass 2 in 3.65-5.02 um)
    all_pts = [[b["wl_mid"], b["f13_mjy"], b["e13_mjy"]] for b in binned]
    p1_pts, p2_pts = [], []
    for lo, hi in SPEC_BINS:
        if lo < 3.6:
            continue
        f1, e1, n1 = wmean_rows(p1_rows, lo, hi, "flux13_mjy", "err13_mjy")
        f2, e2, n2 = wmean_rows(p2_rows, lo, hi, "flux13_mjy", "err13_mjy")
        if n1 > 0 and f1 is not None:
            p1_pts.append([round(0.5 * (lo + hi), 3), f1, e1])
        if n2 > 0 and f2 is not None:
            p2_pts.append([round(0.5 * (lo + hi), 3), f2, e2])

    return {
        "target": meta["target"],
        "n_obscore_total": meta["n_obscore_total"],
        "aperture_calibration": {
            "ee_r8p3_w1": round(ee13_w1, 4),
            "ee_r10p1_w1": round(ee16_w1, 4),
            "ee_r8p3_w2": round(ee13_w2, 4),
            "ee_r10p1_w2": round(ee16_w2, 4),
            "dmag_r8p3_w2": round(-2.5 * math.log10(ee13_w2), 3),
            "dmag_r10p1_w2": round(-2.5 * math.log10(ee16_w2), 3),
        },
        "centroid_3p8_5p0": {
            "n_snr3": len(dras),
            "med_dra_as": round(statistics.median(dras), 2) if dras else None,
            "med_ddec_as": round(statistics.median(ddecs), 2) if ddecs else None,
            "med_off_as": round(statistics.median(cofs), 2) if cofs else None,
        },
        "epochs": {"combined": ep_all, "pass1": ep_p1, "pass2": ep_p2},
        "pass2_minus_pass1": pass_diff,
        "binned_spectrum": binned,
        "control_stars": ctrl_summaries,
        "blank_sky": {"n_frames": len(blk_rows), "all_r8p3": list(blk_all), "pass1_r8p3": list(blk_p1), "pass2_r8p3": list(blk_p2), "coord": meta["blank_sky_coord"]},
        "neighbors_15as": meta["neighbors_15as"],
        "neighbor_yso": yso_sum,
        "plot_series": {
            "combined_l2": all_pts,
            "pass1_l2": p1_pts,
            "pass2_l2": p2_pts,
        },
    }


def main() -> None:
    res = compute_all()
    if "--json" in sys.argv:
        print(json.dumps(res, indent=2))
        return
    t = res["target"]
    ep = res["epochs"]
    pd_ = res["pass2_minus_pass1"]
    cal = res["aperture_calibration"]
    co2 = ep["combined"]["co2_r8p3"]
    print(f"=== {t['name']} (parent: {t['parent_id']}) ===")
    print(f"SPHEREx DR1 L2: {ep['combined']['n_frames']}/{res['n_obscore_total']} frames (MJD {ep['combined']['mjd_min']}-{ep['combined']['mjd_max']})")
    print(f"Empirical EE (2 steady ctrl stars): r=8.3\" W2={cal['ee_r8p3_w2']:.4f} ({cal['dmag_r8p3_w2']:+.3f} mag) | r=10.1\" W2={cal['ee_r10p1_w2']:.4f} ({cal['dmag_r10p1_w2']:+.3f} mag)")
    print(f"Combined: W2_corr={ep['combined']['W2_r8p3_corr_mag']} | W1_corr={ep['combined']['W1_r8p3_corr_mag']} | wide 3.8-5.0 r=8.3\"={ep['combined']['wide_3p8_5p0_r8p3']} mJy")
    print(f"Pass 1 ({ep['pass1']['year_med']:.2f}): W2_corr={ep['pass1']['W2_r8p3_corr_mag']} | wide r=8.3\"={ep['pass1']['wide_3p8_5p0_r8p3']} mJy")
    print(f"Pass 2 ({ep['pass2']['year_med']:.2f}): W2_corr={ep['pass2']['W2_r8p3_corr_mag']} | wide r=8.3\"={ep['pass2']['wide_3p8_5p0_r8p3']} mJy")
    print(f"Pass 2 - Pass 1 (3.8-5.0 um): r=8.3\" {pd_['delta_r8p3_mjy']:+.4f}+/-{pd_['err_r8p3_mjy']:.4f} mJy ({pd_['pct_r8p3']:+.1f}%, {pd_['snr_r8p3']:+.2f}s) | r=10.1\" {pd_['pct_r10p1']:+.1f}% ({pd_['snr_r10p1']:+.2f}s)")
    print(f"4.27 um CO2 check (r=8.3\"): core={co2.get('co2_core_mjy')} vs cont={co2.get('interp_cont_mjy')}+/-{co2.get('interp_cont_err')} | tau_CO2={co2.get('tau_co2')}+/-{co2.get('tau_err')} ({co2.get('dip_snr')}s)")
    for cs in res["control_stars"]:
        print(f"  Ctrl {cs['name']}: P2-P1={cs['pass2_vs_pass1_pct']:+.2f}% | CO2 tau={cs['co2_r8p3'].get('tau_co2')}")
    if res["neighbor_yso"]:
        ny = res["neighbor_yso"]
        print(f"  In-field YSO {ny['name']}: W2={ny['W2_r8p3_raw']} | CO2 tau={ny['co2_r8p3'].get('tau_co2')}+/-{ny['co2_r8p3'].get('tau_err')} ({ny['co2_r8p3'].get('dip_snr')}s)")


if __name__ == "__main__":
    main()
