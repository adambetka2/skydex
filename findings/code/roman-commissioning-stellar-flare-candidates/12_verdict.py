#!/usr/bin/env python
"""Apply the pixel tests P1-P5 (operational definitions of amendment 5) to the output of 07_pixvet.py.

Usage: 12_verdict.py <pixvet.csv> [more.csv ...] -> work/flare/results/final_status.csv, pixel_verdicts.txt
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import flib as L
RES = L.RES_DIR


def verdict(r, vetdir):
    out = {}; why = []
    if str(r.get("status", "ok")) != "ok":
        return dict(P1="not done", P2="not done", P3="not done", P4="not done", P5="not done", status="pixel test not possible" if str(r.get("status")) == "too few exposures" else "pixel test failed to run", status_note=str(r.get("status")) + (" (fewer than two event exposures above 10 % of the fitted peak, or fewer than four reference exposures)" if str(r.get("status")) == "too few exposures" else ""))
    # P1.  Two references for "the star": (a) its own first-moment centroid before the event, in the same aperture (amendment 5);
    # (b) its catalogue (PSF-fit) position, corrected by the mean offset between first-moment centroid and catalogue position of
    # the comparison stars in the same exposures (amendment 7).  In a crowded field (a) is pulled toward any neighbour inside the
    # aperture, so (b) decides; (a) is reported.
    ph = pd.read_csv(os.path.join(vetdir, f"pix_{r['name']}_phot.csv"))
    sgn = -1.0 if str(r.get("mode", "real")) in ("inv", "invrev") else 1.0
    tg = ph[ph.star == 0]; a_ = tg[tg.kind == "pre"].dropna(subset=["m0c"]); b_ = tg[tg.kind == "ev"].dropna(subset=["m0c"])
    out["P1a_off"] = r.get("exc_off", np.nan); out["P1a_err"] = np.nanmax([r.get("exc_off_err", np.nan), r.get("exc_off_err_comp", np.nan)]) if np.isfinite(r.get("exc_off", np.nan)) else np.nan
    cs = ph[ph.star > 0].dropna(subset=["m0c"]); cs = cs[cs.m0c > 0]
    co = cs.assign(ox=cs.mxc / cs.m0c, oy=cs.myc / cs.m0c).groupby("star")[["ox", "oy"]].median()
    d0 = sgn * (b_.m0c.mean() - a_.m0c.mean())
    if len(co) >= 2 and len(a_) >= 3 and len(b_) >= 2 and d0 > 0:
        dx = sgn * (b_.mxc.mean() - a_.mxc.mean()) / d0 - co.ox.median(); dy = sgn * (b_.myc.mean() - a_.myc.mean()) / d0 - co.oy.median()
        e_map = float(np.hypot(1.4826 * np.median(np.abs(co.ox - co.ox.median())), 1.4826 * np.median(np.abs(co.oy - co.oy.median()))) / np.sqrt(len(co)))
        off_b = float(np.hypot(dx, dy)); sig = float(np.hypot(np.nanmax([r.exc_off_err, r.get("exc_off_err_comp", np.nan)]), e_map))
        out.update(P1b_dx=float(dx), P1b_dy=float(dy), P1b_off=off_b, P1b_err=sig, P1b_map_err=e_map, P1b_ncomp=int(len(co)))
    else:
        off_b, sig = np.nan, np.nan
    if not np.isfinite(sig) or sig > 0.3: out["P1"] = "not demonstrated"; why.append(f"P1 centroid error {sig:.2f} pix > 0.3")
    elif off_b <= 0.3 and off_b <= 3 * sig: out["P1"] = "pass"
    else: out["P1"] = "fail"; why.append(f"P1 excess displaced {off_b:.2f}+-{sig:.2f} pix from the catalogue position")
    out["P2"] = "pass" if r.P2_n_ap_3sig >= 2 else "fail"
    if out["P2"] == "fail": why.append(f"P2 only {int(r.P2_n_ap_3sig)} aperture(s) at 3 sigma")
    ev = ph[(ph.star == 0) & (ph.kind == "ev")]
    pk = ev.loc[ev["f1.5c"].idxmax()] if len(ev) else None
    p3 = []
    if r.sat_core_ev > 0: p3.append("saturated core pixel in event")
    if r.dnu_core_ev > r.dnu_core_pre: p3.append("new DO_NOT_USE core pixel in event")
    if r.diff_peak_share > r.peak_share_pre + 0.20: p3.append(f"{100 * r.diff_peak_share:.0f} % of the excess in one pixel (PSF share {100 * r.peak_share_pre:.0f} %)")
    if pk is not None and pk.n_jump_core > 0 and pk.peak_share > r.peak_share_pre + 0.20: p3.append("brightest event exposure has jump flags in the core and a single-pixel profile")
    out["P3"] = "pass" if not p3 else "fail"; why += ["P3 " + x for x in p3]
    p4 = []
    if not str(r.sb_status).startswith("ok"): out["P4"] = "NOT CHECKED (query failed)"; why.append("P4 small-body query failed")
    else:
        dmin = r.get("sb_min_dist_arcsec", np.nan)
        if r.sb_n > 0 and (not np.isfinite(dmin) or dmin <= 10): p4.append(f"known small body in the field ({r.sb_names}, nearest {dmin} arcsec)")
        if np.isfinite(r.get("track_n", np.nan)) and r.track_n >= 4:
            drift = np.hypot(r.track_slope_x, r.track_slope_y) * (r.track_n - 1)
            if drift > 0.3 and drift > 3 * r.track_rms / np.sqrt(r.track_n): p4.append(f"excess centroid drifts {drift:.2f} pix")
            out["P4"] = "pass" if not p4 else "fail"
        else:
            out["P4"] = "pass (drift not testable, < 4 event exposures)" if not p4 else "fail"
        why += ["P4 " + x for x in p4]
    f_c = r.get("frac_ap3", np.nan)
    bad5 = (r.comp_snr_max >= 3) and (r.comp_frac_max >= 0.3 * abs(f_c))
    out["P5"] = "pass" if not bad5 else "fail"
    if bad5: why.append(f"P5 comparison star brightens {100 * r.comp_frac_max:.1f} % at {r.comp_snr_max:.1f} sigma")
    ok = all(str(out[k]).startswith("pass") for k in ("P1", "P2", "P3", "P4", "P5"))
    out["status"] = "flare candidate (passes P1-P5)" if ok else "not verified at pixel level"
    out["status_note"] = "; ".join(why)
    return out


if __name__ == "__main__":
    rows = []
    for f in sys.argv[1:]:
        d = pd.read_csv(f)
        for _, r in d.iterrows():
            v = verdict(r, os.path.dirname(os.path.abspath(f))); v["name"] = r["name"]; v["table"] = os.path.basename(f)
            for k in ("snr_ap1.5", "snr_ap3", "snr_ap5", "frac_ap3", "exc_off", "exc_off_err", "exc_off_err_comp", "diff_peak_share", "peak_share_pre", "comp_snr_max", "sb_n", "sb_status", "sb_query_utc", "n_ev"):
                v[k] = r.get(k, np.nan)
            rows.append(v)
    o = pd.DataFrame(rows).drop_duplicates("name", keep="last")
    o.to_csv(os.path.join(RES, "final_status.csv"), index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
    for k in ("P1a_off", "P1a_err", "P1b_off", "P1b_err"):
        if k not in o: o[k] = np.nan
    txt = o[["name", "P1a_off", "P1a_err", "P1b_off", "P1b_err", "P1", "P2", "P3", "P4", "P5", "status", "status_note"]].round(3).to_string(index=False)
    open(os.path.join(RES, "pixel_verdicts.txt"), "w").write(txt + "\n"); print(txt); print(o.status.value_counts().to_string())
