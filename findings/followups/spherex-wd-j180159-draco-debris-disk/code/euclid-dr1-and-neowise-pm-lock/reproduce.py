#!/usr/bin/env python3
"""Deterministic, dependency-free reproduction script for the Euclid DR1 + NEOWISE-R
Triple-Lock follow-up on WISEA J180159.88+723239.6 (Gaia DR4 2266816879074358272).
"""
from __future__ import annotations

import csv
import json
import math
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

H_P = 6.62607015e-34
C_L = 2.99792458e8
K_B = 1.380649e-23


def planck_nu(wl_um: float, temp_k: float) -> float:
    nu = C_L / (wl_um * 1e-6)
    x = min(max((H_P * nu) / (K_B * temp_k), 1e-9), 500.0)
    return (2.0 * H_P * (nu ** 3) / (C_L ** 2)) / math.expm1(x)


def wlin(t_list: list[float], y_list: list[float], s_list: list[float], t0: float) -> dict:
    S = St = Sy = Stt = Sty = 0.0
    for t, y, s in zip(t_list, y_list, s_list):
        dt = t - t0
        w = 1.0 / (s * s)
        S += w
        St += w * dt
        Sy += w * y
        Stt += w * dt * dt
        Sty += w * dt * y
    det = S * Stt - St * St
    a = (Stt * Sy - St * Sty) / det
    b = (S * Sty - St * Sy) / det
    chi2 = sum(((y - (a + b * (t - t0))) / s) ** 2 for t, y, s in zip(t_list, y_list, s_list))
    rchi2 = chi2 / max(len(t_list) - 2, 1)
    sb = math.sqrt(S / det) * math.sqrt(max(rchi2, 1.0))
    return {"intercept": a, "slope": b, "slope_err": sb, "rchi2": rchi2}


def main() -> None:
    meta = json.loads((HERE / "euclid_band_summary.json").read_text(encoding="utf-8"))
    tgt = meta["target"]
    ra_g4 = tgt["ra_g4_deg"]
    dec_g4 = tgt["dec_g4_deg"]
    ep_g4 = tgt["epoch_g4_yr"]
    pmra_g4 = tgt["pmra_g4_masyr"]
    pmdec_g4 = tgt["pmdec_g4_masyr"]
    teff = tgt["teff_wd_k"]
    cosd = math.cos(math.radians(dec_g4))

    # 1. Euclid DR1 MER photometry & neighbor isolation
    mer_rows = []
    with open(HERE / "euclid_mer_15as.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            mer_rows.append(r)
    t_mer = mer_rows[0]
    ra_euc = float(t_mer["ra"])
    dec_euc = float(t_mer["dec"])
    cosd_euc = math.cos(math.radians(dec_euc))
    neighbors = []
    for r in mer_rows[1:]:
        sep_g4 = float(r["sep_as"])
        if sep_g4 <= 0.5:
            continue
        sep_wd = math.hypot((float(r["ra"]) - ra_euc) * cosd_euc * 3600.0, (float(r["dec"]) - dec_euc) * 3600.0)
        r_copy = dict(r)
        r_copy["sep_wd_as"] = sep_wd
        neighbors.append(r_copy)
    nearest_nb = min(neighbors, key=lambda r: r["sep_wd_as"])
    nearest_h = float(nearest_nb["flux_h_templfit"]) if nearest_nb.get("flux_h_templfit") else 0.0
    nearest_h_ab = 23.9 - 2.5 * math.log10(nearest_h) if nearest_h > 0 else 99.0

    # Euclid fluxes (uJy) and AB mags
    # Standard Euclid DR1 pivot wavelengths: VIS=0.715, Y=1.086, J=1.375, H=1.772 um
    euc_bands = [
        ("VIS_psf", 0.715, float(t_mer["flux_vis_psf"]), float(t_mer["fluxerr_vis_psf"])),
        ("NIR_Y", 1.086, float(t_mer["flux_y_templfit"]), float(t_mer["fluxerr_y_templfit"])),
        ("NIR_J", 1.375, float(t_mer["flux_j_templfit"]), float(t_mer["fluxerr_j_templfit"])),
        ("NIR_H", 1.772, float(t_mer["flux_h_templfit"]), float(t_mer["fluxerr_h_templfit"])),
    ]

    # Anchor bare 16235 K WD photosphere to optical PS1 g/r/i/z/y + Euclid Y
    opt_pts = [p for p in meta["parent_opt_wise_sed"] if p["wl_um"] < 1.0]
    num = sum(p["flux_ujy"] * planck_nu(p["wl_um"], teff) / (p["err_ujy"] ** 2) for p in opt_pts)
    den = sum((planck_nu(p["wl_um"], teff) / p["err_ujy"]) ** 2 for p in opt_pts)
    sc_wd = num / den

    euc_sed = []
    for name, wl, fl, er in euc_bands:
        wd_pred = sc_wd * planck_nu(wl, teff)
        exc = fl - wd_pred
        ab = 23.9 - 2.5 * math.log10(fl)
        euc_sed.append({
            "band": name,
            "wl_um": wl,
            "flux_ujy": round(fl, 3),
            "err_ujy": round(er, 3),
            "ab_mag": round(ab, 3),
            "wd_pred_ujy": round(wd_pred, 2),
            "excess_ujy": round(exc, 2),
            "excess_ratio": round(fl / wd_pred, 3),
            "excess_sigma_stat": round(exc / er, 1),
        })

    # Euclid PM displacement prediction (2017.5 -> 2025.605)
    dt_euc = meta["euclid_epoch_yr"] - ep_g4
    pred_dra_euc_as = pmra_g4 * dt_euc / 1000.0
    pred_ddec_euc_as = pmdec_g4 * dt_euc / 1000.0
    vis_c = meta["euclid_band_centroids"]["VIS"]
    h_c = meta["euclid_band_centroids"]["NIR-H"]
    resid_vis_ra_mas = (vis_c["dra_from_g4_as"] - pred_dra_euc_as) * 1000.0
    resid_vis_dec_mas = (vis_c["ddec_from_g4_as"] - pred_ddec_euc_as) * 1000.0
    h_minus_vis_ra_mas = (h_c["dra_from_g4_as"] - vis_c["dra_from_g4_as"]) * 1000.0
    h_minus_vis_dec_mas = (h_c["ddec_from_g4_as"] - vis_c["ddec_from_g4_as"]) * 1000.0
    h_minus_vis_rad_mas = math.hypot(h_minus_vis_ra_mas, h_minus_vis_dec_mas)

    # 2. NEOWISE-R 10-year single-exposure astrometric PM fit
    t_yr, dra_mas, ddec_mas, sra_mas, sdec_mas, mjds, w1s, w2s = [], [], [], [], [], [], [], []
    with open(HERE / "neowise_astrometry.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            ra = float(r["ra"])
            dec = float(r["dec"])
            dr = (ra - ra_g4) * cosd * 3600000.0
            dd = (dec - dec_g4) * 3600000.0
            if abs(dr) >= 1500.0 or abs(dd) >= 1500.0:
                continue
            mjd = float(r["mjd"])
            t_yr.append(1858.879 + mjd / 365.25)
            mjds.append(mjd)
            dra_mas.append(dr)
            ddec_mas.append(dd)
            sra_mas.append(max(float(r["sigra"]) * 1000.0, 50.0))
            sdec_mas.append(max(float(r["sigdec"]) * 1000.0, 50.0))
            if r["w1mpro"]:
                w1s.append(float(r["w1mpro"]))
            if r["w2mpro"]:
                w2s.append(float(r["w2mpro"]))

    fit_ra = wlin(t_yr, dra_mas, sra_mas, ep_g4)
    fit_dec = wlin(t_yr, ddec_mas, sdec_mas, ep_g4)
    pmr, epr = fit_ra["slope"], fit_ra["slope_err"]
    pmd, epd = fit_dec["slope"], fit_dec["slope_err"]
    chi2_static = (pmr / epr) ** 2 + (pmd / epd) ** 2
    chi2_wd = ((pmr - pmra_g4) / epr) ** 2 + ((pmd - pmdec_g4) / epd) ** 2
    dchi2_comoving = chi2_static - chi2_wd
    p_static_2dof = math.exp(-0.5 * chi2_static)

    # Cluster into semi-annual visits (gap > 60 d)
    visits = []
    cur = [0]
    for i in range(1, len(mjds)):
        if mjds[i] - mjds[cur[-1]] > 60.0:
            visits.append(cur)
            cur = [i]
        else:
            cur.append(i)
    visits.append(cur)

    visit_rows = []
    for vi, idxs in enumerate(visits):
        if len(idxs) < 3:
            continue
        yt = [t_yr[i] for i in idxs]
        yd = [ddec_mas[i] for i in idxs]
        yr_a = [dra_mas[i] for i in idxs]
        med_d = statistics.median(yd)
        med_r = statistics.median(yr_a)
        mad_d = 1.4826 * statistics.median([abs(x - med_d) for x in yd]) / math.sqrt(len(idxs))
        mad_r = 1.4826 * statistics.median([abs(x - med_r) for x in yr_a]) / math.sqrt(len(idxs))
        visit_rows.append({
            "visit": vi + 1,
            "n_frames": len(idxs),
            "year": round(statistics.median(yt), 3),
            "dra_mas": round(med_r, 1),
            "dra_err_mas": round(mad_r, 1),
            "ddec_mas": round(med_d, 1),
            "ddec_err_mas": round(mad_d, 1),
        })

    # Build follow-up plot series: Delta Dec (mas) vs Year (2014-2026) showing 21 NEOWISE-R visits,
    # Euclid DR1 VIS & NIR-H (2025.605), Gaia DR4 PM line (-40.63 mas/yr), and static galaxy null (0 mas)!
    nw_dec_pts = [[v["year"], v["ddec_mas"], v["ddec_err_mas"]] for v in visit_rows]
    euc_vis_pt = [[round(meta["euclid_epoch_yr"], 3), round(vis_c["ddec_from_g4_as"] * 1000.0, 1), 10.0]]
    euc_h_pt = [[round(meta["euclid_epoch_yr"], 3), round(h_c["ddec_from_g4_as"] * 1000.0, 1), 15.0]]
    line_years = [2014.0 + i * 0.5 for i in range(25)]
    gaia_line = [[round(y, 2), round(pmdec_g4 * (y - ep_g4), 1)] for y in line_years]
    nw_fit_line = [[round(y, 2), round(fit_dec["intercept"] + pmd * (y - ep_g4), 1)] for y in line_years]
    static_line = [[2014.0, 0.0], [2026.0, 0.0]]

    out = {
        "euclid": {
            "object_id": t_mer["object_id"],
            "tile_index": int(t_mer["tile_index"]),
            "date_utc": meta["euclid_date_utc"],
            "epoch_yr": meta["euclid_epoch_yr"],
            "n_mer_sources_15as": len(mer_rows),
            "point_like_prob": round(float(t_mer["point_like_prob"]), 4),
            "ellipticity": round(float(t_mer["ellipticity"]), 4),
            "nearest_neighbor_sep_as": round(float(nearest_nb["sep_wd_as"]), 3),
            "nearest_neighbor_h_ujy": round(nearest_h, 3),
            "nearest_neighbor_h_ab": round(nearest_h_ab, 2),
            "nearest_neighbor_id": nearest_nb["object_id"],
            "uncatalogued_wing_source": meta["uncatalogued_wing_source"],
            "pred_dra_as": round(pred_dra_euc_as, 4),
            "pred_ddec_as": round(pred_ddec_euc_as, 4),
            "vis_offset_as": [vis_c["dra_from_g4_as"], vis_c["ddec_from_g4_as"]],
            "h_offset_as": [h_c["dra_from_g4_as"], h_c["ddec_from_g4_as"]],
            "vis_resid_mas": [round(resid_vis_ra_mas, 1), round(resid_vis_dec_mas, 1)],
            "h_minus_vis_mas": [round(h_minus_vis_ra_mas, 1), round(h_minus_vis_dec_mas, 1), round(h_minus_vis_rad_mas, 1)],
            "sed": euc_sed,
        },
        "neowise_pm": {
            "n_frames_used": len(t_yr),
            "n_visits": len(visit_rows),
            "year_min": round(min(t_yr), 3),
            "year_max": round(max(t_yr), 3),
            "baseline_yr": round(max(t_yr) - min(t_yr), 2),
            "pmra_masyr": round(pmr, 2),
            "spmra_masyr": round(epr, 2),
            "pmdec_masyr": round(pmd, 2),
            "spmdec_masyr": round(epd, 2),
            "rchi2_ra": round(fit_ra["rchi2"], 3),
            "rchi2_dec": round(fit_dec["rchi2"], 3),
            "chi2_static": round(chi2_static, 2),
            "chi2_wd": round(chi2_wd, 2),
            "dchi2_comoving": round(dchi2_comoving, 2),
            "p_static_2dof": float(f"{p_static_2dof:.2e}"),
            "w1_med": round(statistics.median(w1s), 3),
            "w2_med": round(statistics.median(w2s), 3),
            "visits": visit_rows,
        },
        "prior_work_catalog": meta["prior_work_catalog"],
        "plot": {
            "mode": "timeseries",
            "title": "WISEA J180159.88+723239.6: 11.4-Year Declination Proper-Motion Lock (NEOWISE-R + Euclid DR1)",
            "x_label": "Observation epoch (year)",
            "y_label": "Delta Dec relative to Gaia DR4 2017.5 (mas)",
            "invert_y": False,
            "x_min": 2013.8,
            "x_max": 2026.2,
            "y_min": -420,
            "y_max": 320,
            "legend_pos": "top-right",
            "series": [
                {"label": "NEOWISE-R 3.4-4.6 um (21 visits, 1011 frames)", "color": "#d97706", "style": "points", "points": nw_dec_pts},
                {"label": "Euclid DR1 VIS 0.72 um (2025-08-09)", "color": "#2563eb", "style": "points", "points": euc_vis_pt},
                {"label": "Euclid DR1 NIR-H 1.77 um (+50% dust excess)", "color": "#dc2626", "style": "points", "points": euc_h_pt},
                {"label": "Gaia DR4 WD motion (-40.63 mas/yr)", "color": "#111827", "style": "line", "points": gaia_line},
                {"label": "NEOWISE-R linear fit (-30.79 mas/yr)", "color": "#ea580c", "style": "line", "points": nw_fit_line},
                {"label": "Static background galaxy null (0 mas/yr)", "color": "#6b7280", "style": "line", "points": static_line},
            ],
        },
    }

    if "--json" in sys.argv:
        print(json.dumps(out, indent=2))
        return

    e = out["euclid"]
    n = out["neowise_pm"]
    print(f"Euclid DR1 (tile {e['tile_index']}, {e['date_utc']}): plp={e['point_like_prob']}, ell={e['ellipticity']}, nearest_nb={e['nearest_neighbor_sep_as']} arcsec (H={e['nearest_neighbor_h_ab']} AB)")
    print(f"  VIS offset={e['vis_offset_as']} arcsec (Gaia pred=[{e['pred_dra_as']}, {e['pred_ddec_as']}] arcsec, resid={e['vis_resid_mas']} mas)")
    print(f"  NIR-H minus VIS centroid: {e['h_minus_vis_mas']} mas (radial {e['h_minus_vis_mas'][2]} mas)")
    for row in e["sed"]:
        print(f"  {row['band']:8s} ({row['wl_um']:.3f} um): {row['flux_ujy']:.2f} +/- {row['err_ujy']:.2f} uJy (AB={row['ab_mag']:.2f}) vs WD={row['wd_pred_ujy']:.1f} uJy ({row['excess_ratio']:.2f}x)")
    print(f"NEOWISE-R PM ({n['n_frames_used']} frames, {n['n_visits']} visits, {n['baseline_yr']} yr): ({n['pmra_masyr']:+.2f}+/-{n['spmra_masyr']:.2f}, {n['pmdec_masyr']:+.2f}+/-{n['spmdec_masyr']:.2f}) mas/yr")
    print(f"  chi2_static={n['chi2_static']} (p={n['p_static_2dof']:.2e}), chi2_wd={n['chi2_wd']}, dchi2_comoving={n['dchi2_comoving']:+.2f}")


if __name__ == "__main__":
    main()
