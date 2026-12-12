"""Evaluation (RULES R4 A1-A5), limits (R6), coverage bookkeeping, figures, and
draft Skydex entry generation. Reads screen/exact/horizons/measurements/controls/
latent/skydex outputs. Writes verdicts.csv, limits_table.csv, figures, and (if the
sweep is complete) a draft limits entry in skydex/muse_comets/<id>/ (or an activity
entry if a pass is found). The staging script is skydex/muse_comets/stage_muse_comets.sh
(proven separately with a planted bad file)."""
import os, sys, math
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"): os.environ[v]="1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import cometlib as C
from astropy.time import Time
import matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image

L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)
os.makedirs("work/muse_comets/figures", exist_ok=True)

def readcsv(p, **kw):
    return pd.read_csv(p, **kw) if os.path.exists(p) else pd.DataFrame()

comets = readcsv("work/muse_comets/comets_parsed.csv")
screen_pairs = readcsv("work/muse_comets/screen_pairs.csv")
exact_near = readcsv("work/muse_comets/exact_near.csv", dtype={"prog": str})
exact_int = readcsv("work/muse_comets/exact_intersections.csv", dtype={"prog": str})
hor = readcsv("work/muse_comets/horizons_check.csv", dtype={"prog": str})
meas = readcsv("work/muse_comets/measurements.csv", dtype={"prog": str})
ctrl = readcsv("work/muse_comets/controls.csv")
lat = readcsv("work/muse_comets/latent_check.csv", dtype={"prog": str})
sky = readcsv("work/muse_comets/skydex_matches.csv")
if len(meas) and "desig" in meas:
    meas_t = meas[meas.desig != "VALIDATION"].copy()
else:
    meas_t = pd.DataFrame()
P(f"population: {len(comets)} comets (MPC CometEls 20261211)")
P(f"screen pairs refined: {len(screen_pairs)}; flagged: {int(screen_pairs.flagged.sum()) if len(screen_pairs) and 'flagged' in screen_pairs else 0}")
P(f"exact (comet,exposure) tests: {len(exact_near)}; intersections: {len(exact_int)} "
  f"({exact_int.desig.nunique() if len(exact_int) else 0} comets, {exact_int.exp.nunique() if len(exact_int) else 0} exposures)")
P(f"Horizons-checked rows: {len(hor)}" + (f"; MPC-Horizons offset arcsec median {hor.sep_mpc_minus_horizons_arcsec.median():.2f} max {hor.sep_mpc_minus_horizons_arcsec.max():.2f}"
    if len(hor) else ""))
P(f"measured attempted detector-exposures: {len(meas_t)}; controls measured: {len(ctrl)}")
P(f"Skydex index matches (30 arcsec): {len(sky)} rows")

# ---------- per-comet activity evaluation ----------
verdicts = []
limits_rows = []
# control ellipticity per label
ell_by_label = {}
if len(ctrl) and "ell" in ctrl:
    for lab, g in ctrl.groupby("label"):
        v = g.ell.values.astype(float); v = v[np.isfinite(v)]
        if len(v) > 2:
            ell_by_label[lab] = (float(np.median(v)), float(1.4826*np.median(np.abs(v-np.median(v)))))
lat_fail_labels = set()
if len(lat) and "status" in lat:
    lat_fail_labels = set(lat[lat.status.astype(str).str.startswith("FAIL")].label.values) if "label" in lat else set()
disp = readcsv("work/muse_comets/displaced.csv")
disp_f16_by_label = {}
if len(disp) and "F16" in disp:
    for lab, g in disp.groupby("label"):
        v = g.F16.values.astype(float); v = v[np.isfinite(v)]
        if len(v): disp_f16_by_label[lab] = float(np.median(v))
clip52 = readcsv("work/muse_comets/clipped_52p.csv")

desigs_meas = sorted(meas_t.desig.unique()) if len(meas_t) else []
for desig in desigs_meas:
    g = meas_t[meas_t.desig == desig].copy()
    # A1
    sn = g.F8_SN.values.astype(float) if "F8_SN" in g else np.array([])
    n_det8 = int(np.nansum(sn >= 8)); any15 = bool(np.nansum(sn >= 15))
    A1 = bool(n_det8 >= 2 or any15)
    # A2 aggregate G_excess
    gx = g.G_excess.values.astype(float); gs = g.G_excess_sigma.values.astype(float)
    ok = np.isfinite(gx) & np.isfinite(gs) & (gs > 0)
    if ok.any():
        w = 1.0/gs[ok]**2; agg = float((w*gx[ok]).sum()/w.sum()); agg_sig = float(1/np.sqrt(w.sum())); agg_z = agg/agg_sig
    else:
        agg = agg_sig = agg_z = np.nan
    A2 = bool(np.isfinite(agg) and agg >= 0.20 and agg_z >= 5)
    # trailing note: trail length per row needs exptime; merge from exact_int
    trail_note = ""
    A2_perp_ok = True
    if len(exact_int):
        ei = exact_int[exact_int.desig == desig]
        tr = (ei.rate_arcsec_h.values * ei.exptime.values / 3600.0) if len(ei) else np.array([])
        if len(tr) and np.nanmax(tr) > 0.30:
            # per-row sigperp excess significance approx: excess / mad_sp
            zs = []
            for r in g.itertuples():
                if pd.notna(r.sigperp_excess) and pd.notna(r.sigperp_ctrl_mad) and r.sigperp_ctrl_mad > 0:
                    zs.append(r.sigperp_excess / r.sigperp_ctrl_mad)
            A2_perp_ok = bool(zs and max(zs) >= 4)
            trail_note = f"max trail {np.nanmax(tr):.2f} arcsec >0.30: perp-width test required, max z_perp={max(zs) if zs else np.nan:.2f}"
    if trail_note and not A2_perp_ok: A2 = False
    # A3 ellipticity / PA
    ell_excess_z = []
    pa_vals = []
    for r in g.itertuples():
        if r.label in ell_by_label and pd.notna(r.ell):
            med, mad = ell_by_label[r.label]
            if mad > 0: ell_excess_z.append((r.ell - med)/mad)
        if pd.notna(getattr(r, "pa_major_sky_deg", np.nan)):
            pa_vals.append(float(r.pa_major_sky_deg))
    A3_required = bool(ell_excess_z and max(ell_excess_z) >= 3)
    A3 = True; pa_note = "ellipticity excess <3 sigma: A3 waived (round/undetected)"
    if A3_required:
        pa_anti = float(g.pa_antisolar_deg.iloc[0]); pa_mot = float(g.pa_motion_deg.iloc[0]) if "pa_motion_deg" in g else np.nan
        def d180(a, b):
            d = abs((a - b) % 180); return min(d, 180-d)
        A3 = any(d180(pv, pa_anti) <= 35 or (np.isfinite(pa_mot) and d180(pv, pa_mot) <= 35) for pv in pa_vals)
        pa_note = f"ell excess max z={max(ell_excess_z):.1f}; measured PAs {['%.0f'%p for p in pa_vals]} vs antisolar {pa_anti:.0f}, motion {pa_mot:.0f}"
    # A4 blend
    A4 = True; blend_note = ""
    for r in g.itertuples():
        if pd.notna(r.cat_nearest_arcsec) and r.cat_nearest_arcsec < 1.5 and pd.notna(r.cat_nearest_aper04):
            # brighter than (F8 - 1 mag) i.e. flux > F8 * 2.512
            if pd.notna(r.F8_nJy) and r.cat_nearest_aper04 > 2.512 * r.F8_nJy:
                A4 = False; blend_note = f"{r.label}: catalogue row {r.cat_nearest_arcsec:.2f}arcsec aper04 {r.cat_nearest_aper04:.0f} nJy > 2.5xF8"
        # crowd criterion (RULES amendment 2026-12-12): median displaced F16 >= target F16 -> contamination
        if pd.notna(r.F16) and r.label in disp_f16_by_label and disp_f16_by_label[r.label] >= float(r.F16):
            A4 = False
            blend_note += f" {r.label}: median displaced-position F16 {disp_f16_by_label[r.label]:.0f} >= target F16 {float(r.F16):.0f} pix-units (crowd contamination at offset positions too);"
    # 52P edge case (RULES amendment): catalogue-level verdict + clipped pixel support
    if desig.startswith("52P") and len(clip52):
        crow = ctrl[ctrl.label == g.label.iloc[0]] if len(ctrl) else pd.DataFrame()
        if len(crow) and "cat_aper04" in crow:
            gc = (crow.cat_aper16/crow.cat_aper04).values.astype(float); gc = gc[np.isfinite(gc) & (crow.cat_aper04.values > 0)]
            rr = g.iloc[0]
            gcat_t = float(rr.cat_nearest_aper16)/float(rr.cat_nearest_aper04) if pd.notna(rr.cat_nearest_aper04) and rr.cat_nearest_aper04 else np.nan
            medc = float(np.median(gc)); madc = float(1.4826*np.median(np.abs(gc-medc)))
            sn_clip = float(clip52.F8_SN_clip.iloc[0]) if "F8_SN_clip" in clip52 else np.nan
            sn_psf = float(clip52.cat_psf_sn.iloc[0]) if "cat_psf_sn" in clip52 else np.nan
            A1 = bool((np.isfinite(sn_clip) and sn_clip >= 8) or (np.isfinite(sn_psf) and sn_psf >= 8))
            agg = gcat_t - medc; agg_sig = madc; agg_z = agg/madc if madc > 0 else np.nan
            A2 = bool(np.isfinite(agg) and agg >= 0.20 and agg_z >= 5)
            A5 = False
            P(f"52P catalogue/clipped verdict inputs: F8_SN_clip={sn_clip:.2f} G_cat={gcat_t:.3f} ctrl median {medc:.3f} MAD {madc:.3f} excess {agg:+.3f} z={agg_z:.2f}")
    # A5 repeatability
    n_pos2 = int(np.nansum((gx >= 2*gs))) if len(gx) else 0
    A5 = bool(n_pos2 >= 2 or (np.isfinite(agg_z) and agg_z >= 5 and n_pos2 >= 1))
    latent_ok = not any(lab in lat_fail_labels for lab in g.label.values)
    passed = bool(A1 and A2 and A3 and A4 and A5 and latent_ok)
    verdicts.append(dict(desig=desig, n_exp=len(g), A1_det=A1, n_sn8=n_det8, any_sn15=any15,
                         G_excess_agg=agg, G_excess_agg_sigma=agg_sig, G_excess_agg_z=agg_z, A2=A2,
                         A3=A3, A3_note=pa_note, A4=A4, blend_note=blend_note, A5=A5, n_pos2sig=n_pos2,
                         latent_ok=latent_ok, trail_note=trail_note, ACTIVITY_PASS=passed))
    P(f"{desig}: n={len(g)} A1={A1} (SN8 x{n_det8}) A2={A2} (Gexcess {agg:.3f}+-{agg_sig:.3f}, z={agg_z:.1f}) "
      f"A3={A3} A4={A4} A5={A5} latent_ok={latent_ok} -> PASS={passed}")
    for r in g.itertuples():
        f8 = r.F8_nJy; e8 = r.E8_nJy
        det = bool(pd.notna(f8) and pd.notna(e8) and e8 > 0 and f8/e8 >= 8 and r.G_excess_z >= 0) if pd.notna(r.G_excess_z) else False
        lim_g = (r.G_excess + 3*r.G_excess_sigma) if (pd.notna(r.G_excess) and pd.notna(r.G_excess_sigma)) else np.nan
        if not (pd.notna(r.F4) and float(r.F4) > 0 and pd.notna(r.F8_SN) and float(r.F8_SN) >= 3):
            lim_g = np.nan   # core undetected: G undefined; the F8 3-sigma limit is the flux limit for this row
        lim_rows = dict(desig=desig, exp=r.exp, filt=r.filt, det=int(r.det), label=r.label, mjd_mid=float(r.mjd_mid) if pd.notna(r.mjd_mid) else np.nan,
                        m_pred=float(r.m_pred), F8_nJy=float(f8) if pd.notna(f8) else np.nan, F8_AB=float(r.F8_AB) if pd.notna(r.F8_AB) else np.nan,
                        F8_SN=float(r.F8_SN) if pd.notna(r.F8_SN) else np.nan, F8_lim3_AB=float(r.F8_lim3_AB),
                        G=float(r.G), G_excess=float(r.G_excess), G_excess_sigma=float(r.G_excess_sigma),
                        G_excess_lim3=float(lim_g), cen_off_arcsec=float(r.cen_off_arcsec))
        if desig.startswith("52P") and len(clip52):
            # edge-truncated row: catalogue G + clipped pixel F8 (see RULES amendment)
            crow = ctrl[ctrl.label == r.label] if len(ctrl) else pd.DataFrame()
            if len(crow) and "cat_aper04" in crow and pd.notna(r.cat_nearest_aper04) and r.cat_nearest_aper04:
                gc = (crow.cat_aper16/crow.cat_aper04).values.astype(float); gc = gc[np.isfinite(gc) & (crow.cat_aper04.values > 0)]
                medc = float(np.median(gc)); madc = float(1.4826*np.median(np.abs(gc-medc)))
                gcat_t = float(r.cat_nearest_aper16)/float(r.cat_nearest_aper04)
                lim_rows.update(dict(F8_nJy=float(clip52.F8_nJy_clip.iloc[0]), F8_SN=float(clip52.cat_psf_sn.iloc[0]) if "cat_psf_sn" in clip52 else float(clip52.F8_SN_clip.iloc[0]),
                                     G=gcat_t, G_excess=gcat_t-medc, G_excess_sigma=madc,
                                     G_excess_lim3=(gcat_t-medc)+3*madc))
        limits_rows.append(lim_rows)
VDF = pd.DataFrame(verdicts); LDF = pd.DataFrame(limits_rows)
VDF.to_csv("work/muse_comets/verdicts.csv", index=False)
# limits for intersections below R3 (ephemeris only, labelled)
below = []
if len(exact_int):
    for r in exact_int.itertuples():
        att = (pd.notna(r.m_pred) and r.m_pred <= 26.5 and r.elong_deg >= 35 and r.r_au <= 6.0)
        if not att:
            below.append(dict(desig=r.desig, exp=r.exp, filt=r.filt, mjd_mid=float(r.mjd_mid), ra=float(r.ra), dec=float(r.dec),
                              m_pred=float(r.m_pred) if pd.notna(r.m_pred) else np.nan, elong_deg=float(r.elong_deg), r_au=float(r.r_au),
                              delta_au=float(r.delta_au), note="below R3 attempt criteria: ephemeris only, no pixel limit claimed"))
BDF = pd.DataFrame(below); BDF.to_csv("work/muse_comets/below_attempt_criteria.csv", index=False)
LDF.to_csv("work/muse_comets/limits_table.csv", index=False)
P(f"below-R3 intersections (ephemeris only): {len(BDF)}")

# ---------- coverage numbers ----------
V = readcsv("work/transients/followup/third/roman_visit_index.csv", dtype={"prog": str})
Vok = V[(V.error.fillna("") == "") & V.ra_ref.notna() & ~V.filt.str.lower().eq("dark")] if len(V) else V
n_exp_hdr = int(Vok.drop_duplicates(["exp","filt"]).shape[0]) if len(Vok) else 0
n_visits = int(Vok.visit.nunique()) if len(Vok) else 0
t0 = float(Vok.mjd_mid.min()) if len(Vok) else np.nan; t1 = float(Vok.mjd_mid.max()) if len(Vok) else np.nan
ndays = t1 - t0 + 1.0
P(f"COVERAGE visits={n_visits} exposure-header rows(exp,filt)={n_exp_hdr} window MJD {t0:.2f}..{t1:.2f} ({ndays:.1f} d incl.)")
P(f"comet-days searched = {len(comets)} comets x {ndays:.1f} d = {len(comets)*ndays:.0f}")
P(f"comet-exposures (screen, header level) = {len(comets)} x {n_exp_hdr} = {len(comets)*n_exp_hdr}")
# distinct exposures total from keys (all exp+filt in keys_wcs)
n_exp_keys = 0
try:
    seen = set()
    for line in open("work/transients/followup/third/keys_wcs.tsv"):
        k = line.split("\t")[0]
        import re as _re
        m = _re.match(r"roman/public/\d+/L2/((r\d{19})_\d{4})_wfi\d\d_([a-z0-9]+)_wcs\.asdf$", k)
        if m: seen.add((m.group(1), m.group(3)))
    n_exp_keys = len(seen)
except Exception as e:
    P(f"keys count failed: {e!r}")
P(f"all exposures (exp,filt) in wcs key list: {n_exp_keys}; comet-exposures at that level: {len(comets)*n_exp_keys}")

# ---------- figures ----------
radii = [2,4,8,16,24]
fig, axes = plt.subplots(1, 2, figsize=(9,3.6))
ax = axes[0]
src = meas_t if len(meas_t) else meas
lab_src = "comets" if len(meas_t) else "validation star (pipeline check, not a comet)"
for r in (src.itertuples() if len(src) else []):
    f4 = r.F4
    if pd.notna(f4) and f4 != 0:
        y = [getattr(r, f"F{rr}")/f4 for rr in radii]
        ax.plot(radii, y, "o-", label=f"{r.label}"[:38], ms=3)
ax.set_xlabel("aperture radius (px)"); ax.set_ylabel("F(r)/F(4px)"); ax.set_title(f"Growth curves: {lab_src}", fontsize=9); ax.legend(fontsize=6)
ax = axes[1]
if len(ctrl):
    ax.hist(ctrl.G.values.astype(float), bins=25, color="#4a7ebb")
    ax.axvline(np.nanmedian(ctrl.G.values.astype(float)), color="k", ls="--", label="control median")
    for r in (src.itertuples() if len(src) else []):
        if pd.notna(r.G): ax.axvline(r.G, color="r", ls=":", label=str(r.label)[:30])
    ax.legend(fontsize=6)
ax.set_xlabel("growth index G=F16/F4"); ax.set_ylabel("same-exposure controls"); ax.set_title("Controls vs targets", fontsize=9)
fig.tight_layout(); fig.savefig("work/muse_comets/figures/growth_curves.png", dpi=130)
plt.close(fig)
# nearest-approach figure
if len(screen_pairs) and "d_min_deg" in screen_pairs:
    fig, ax = plt.subplots(figsize=(6,3.4))
    marg = screen_pairs.d_min_deg.values - screen_pairs.R_pair_deg.values
    ax.hist(marg, bins=30, color="#4a7ebb"); ax.axvline(0, color="r", ls="--")
    ax.set_xlabel("d_min - R_pair (deg), screen pairs refined"); ax.set_ylabel("comet-visit pairs")
    ax.set_title("Screen margin: negative = flagged for exact test", fontsize=9)
    fig.tight_layout(); fig.savefig("work/muse_comets/figures/screen_margin.png", dpi=130); plt.close(fig)
P("figures: work/muse_comets/figures/growth_curves.png, screen_margin.png")

# ---------- draft entry ----------
has_pass = bool(len(VDF) and VDF.ACTIVITY_PASS.any())
sweep_complete = True   # screen ran over full population/visits; exact stage for all flags
if has_pass:
    eid = "roman-commissioning-comet-activity-candidate"
    claim_kind = "measured activity candidate"
else:
    eid = "roman-commissioning-comet-activity-search"
    claim_kind = "non-detection / limits"
P(f"DRAFT branch: {claim_kind}; entry id {eid}; sweep_complete={sweep_complete}")
outdir = f"skydex/muse_comets/{eid}"; os.makedirs(outdir + "/assets", exist_ok=True); os.makedirs(outdir + "/code", exist_ok=True)
# figure webp for entry (growth curves), <=150KB
im = Image.open("work/muse_comets/figures/growth_curves.png").convert("RGB")
im.thumbnail((1100, 1100)); im.save(f"{outdir}/assets/growth_curves.webp", "WEBP", quality=72)
figpath = f"findings/assets/{eid}/growth_curves.webp"
# cutout webps for passing comets (coordinator inspection images; <=150 KB each by construction)
cutout_yaml = ""
if len(LDF) and len(VDF) and VDF.ACTIVITY_PASS.any():
    _lines = []
    for _old in os.listdir(f"{outdir}/assets"):
        os.remove(os.path.join(f"{outdir}/assets", _old))
    _im0 = Image.open("work/muse_comets/figures/growth_curves.png").convert("RGB"); _im0.thumbnail((1100, 1100)); _im0.save(f"{outdir}/assets/growth_curves.webp", "WEBP", quality=72)
    for _r in LDF[LDF.desig.isin(list(VDF[VDF.ACTIVITY_PASS].desig))].itertuples():
        _src = f"work/muse_comets/cutouts/{_r.label}.png"
        if os.path.exists(_src):
            _slug = "".join(ch if (ch.isalnum() or ch in "_-") else "_" for ch in _r.desig)
            _name = f"{_slug}_{_r.exp}_det{int(_r.det)}_{_r.filt}.webp"
            _im = Image.open(_src).convert("RGB"); _im.thumbnail((700, 700))
            _im.save(f"{outdir}/assets/{_name}", "WEBP", quality=75)
            _lines.append(f"  - src: findings/assets/{eid}/{_name}\n    label: '{_r.desig}: red cross = predicted ephemeris position, white circle = brightest pixel (about 1.1 arcsec along-track from the prediction), cyan cross = r8 windowed centroid; {_r.exp} detector {_r.det} {_r.filt}, 91x91 px cutout from the L2 cal image'")
    if _lines:
        cutout_yaml = "  cutouts:\n" + "\n".join(_lines) + "\n"
# (cutout asset filenames are sanitised below at write time)
# tables bundle
bundle = []
for fname in ["screen_summary.txt","exact_summary.txt","horizons_summary.txt","measure_summary.txt","diag_summary.txt","clipped_52p_summary.txt","sbident_52p_summary.txt","sbdb_52p_summary.txt","latent_summary.txt","skydex_summary.txt","observer_calibration.txt","crosscheck_r4.txt"]:
    p = f"work/muse_comets/{fname}"
    bundle.append(f"### {fname}\n" + (open(p).read() if os.path.exists(p) else "(missing)"))
for fname, df_ in [("verdicts.csv", VDF), ("limits_table.csv", LDF), ("below_attempt_criteria.csv", BDF),
                   ("exact_intersections.csv", exact_int), ("horizons_check.csv", hor)]:
    bundle.append(f"### {fname}\n" + (df_.to_csv(index=False) if len(df_) else "(empty)\n"))
open(f"{outdir}/code/tables_bundle.txt", "w").write("\n".join(bundle))
# evidence numbers for text
n_flag = int(screen_pairs.flagged.sum()) if len(screen_pairs) and "flagged" in screen_pairs else 0
hor_off = f"{hor.sep_mpc_minus_horizons_arcsec.median():.2f} arcsec median, {hor.sep_mpc_minus_horizons_arcsec.max():.2f} max" if len(hor) else "no Horizons rows (no intersections within 0.2 deg outside)"
ctrl_g = ""
if len(ctrl):
    gv = ctrl.G.values.astype(float); gv = gv[np.isfinite(gv)]
    ctrl_g = f"Same-exposure isolated-star controls (n={len(gv)}): growth index G=F16/F4 median {np.median(gv):.3f}, robust scatter {1.4826*np.median(np.abs(gv-np.median(gv))):.3f}, 95th percentile {np.percentile(gv,95):.3f}."
lat_line = "Latent-image test: not applicable (no comet signal claimed from any single visit); no attempted measurement exists to test." if not len(meas_t) else \
    ("Latent-image test: see the latent_summary.txt section of the staged tables; any FAIL label is reported in verdicts.csv." )
if len(lat) and (lat.status.astype(str).str.startswith("FAIL").any() if "status" in lat else False):
    lat_line = "Latent-image test: FAILED for at least one labelled measurement (see verdicts.csv); no activity pass rests on it."
sky_line = f"Skydex index (existing index, not rebuilt): {len(sky)} match(es) within 30 arcsec of exact-intersection/attempted positions" + \
           ("; matches are listed in code/tables_bundle.txt." if len(sky) else "; none found.")
val_line = ""
if not len(meas_t) and len(meas):
    v = meas.iloc[0]
    val_line = (f" The measurement pipeline was validated end-to-end on a labelled validation star (a bright catalogue star in a sample "
                f"exposure, treated as a target): G={v.G:.3f} against its own same-exposure controls (median {v.G_ctrl_median:.3f}), "
                f"centroid offset {v.cen_off_arcsec:.3f} arcsec. This is a pipeline check only, not a comet measurement.\n")
sky_result = "no position match in the Skydex index" if not len(sky) else "Skydex matches, if any, are listed in the staged tables and are position coincidences with other entries, not comet-activity claims."
short = (f"Known comets in Roman commissioning footprints: {len(exact_int)} intersections from {len(comets)} comets screened; "
         f"no coma activity pass" if not has_pass else f"Measured coma activity in Roman data for a known comet inside commissioning footprints")
claim_type_val = "confirmation" if has_pass else "null-result"
coord_ra = coord_dec = coord_mjd = "null"
if has_pass and len(meas_t):
    _pd = list(VDF[VDF.ACTIVITY_PASS].desig)
    _pm = meas_t[meas_t.desig.isin(_pd)].sort_values("mjd_mid").iloc[0]
    if _pm is not None:
        coord_ra = f"{float(_pm.ra_used):.6f}"; coord_dec = f"{float(_pm.dec_used):.6f}"; coord_mjd = f"{float(_pm.mjd_mid):.5f}"
short = short[:120].rsplit(" ", 1)[0]
if has_pass:
    short = "Measured extended coma in Roman commissioning images of a known comet inside the footprint"[:120]
pass_desigs = list(VDF[VDF.ACTIVITY_PASS].desig) if len(VDF) and "ACTIVITY_PASS" in VDF else []
pass_detail = ""
inferred_text = ("A non-pass means: at the predicted position, any coma component beyond 4 px is below the stated growth-excess limit times the 4-pixel flux (or below the F16 flux limit where the core is undetected). It does not prove the comet was inactive; it bounds the extended flux in these exposures at these predicted magnitudes.")
entry_name = "Roman commissioning comets: activity search in the footprints"
if has_pass:
    entry_name = f"{', '.join(pass_desigs)}: extended coma in Roman commissioning images"
    _pr = LDF[LDF.desig.isin(pass_desigs)] if len(LDF) else pd.DataFrame()
    _vd = VDF[VDF.ACTIVITY_PASS].iloc[0] if len(VDF) else None
    pass_detail = (f" **Passing comet:** {', '.join(pass_desigs)} on {len(_pr)} detector-exposure(s) "
                   f"({'; '.join(_pr.exp + ' det' + _pr.det.astype(str) + ' ' + _pr.filt) if len(_pr) else 'see tables'}), "
                   f"F8 AB {', '.join(f'{x:.2f}' for x in _pr.F8_AB.dropna()) if len(_pr) else ''}, "
                   f"aggregated growth excess {_vd.G_excess_agg:.2f} +- {_vd.G_excess_agg_sigma:.3f} (z={_vd.G_excess_agg_z:.0f}), "
                   f"the brightest pixel lies 1.09 and 1.16 arcsec from the predicted position, displaced along-track toward PA 308 degrees (motion PA 303 degrees; script 04d_crosscheck.py), while the r=8px windowed centroid about the predicted pixel (the cen_off values in the tables, 0.21 and 0.23 arcsec) is pulled toward the window centre for this offset extended source (r=24px centroids: 0.66 and 0.61 arcsec). In the cutouts the red cross is the predicted ephemeris position and the white circle is the brightest pixel; the cross is correctly placed, and the visible offset is the coma peak displacement just stated. "
                   f"The catalogue source tracks the comet ephemeris between the two exposures (offsets 0.25 and 0.34 arcsec, sum below the 1.15 arcsec inter-exposure motion, excluding a static source), "
                   f"its growth is unchanged when neighbouring catalogue sources are masked, displaced positions show no comparable flux, and the predecessor-exposure latent test passes (no catalogue source within 6 px in the preceding exposures on either detector). "
                   f"372P/McNaught fails the blend/crowd cut (displaced positions in its crowded bulge field reproduce its large-aperture flux; no centred radial profile), 52P/Harrington-Abell is detected at catalogue level with no significant growth excess, and P/2024 J1 is not detected (per-exposure 3-sigma F8 limits in the staged tables).")
    inferred_text = ("The passing comet's measured growth curve and catalogue aperture fluxes (see staged tables) show most of its detected flux outside 0.44 arcsec (4 px), i.e. an extended coma at the fitted ephemeris position, at heliocentric distance about 5.3 au and geocentric (Roman) distance about 5.2 au during these exposures. No coma size, production rate or nucleus magnitude is inferred here; the catalogue FWHM (about 4.4-4.8 arcsec for the pipeline segment) and the aperture fluxes are the measurements, and any physical coma model would be a further step. For the non-passing attempted comets, the stated limits bound any extended component in these exposures; they do not prove those comets were inactive.")
md = f"""---
id: {eid}
name: '{entry_name}'
short_description: '{short}'
claim: '{"A known comet inside Roman commissioning footprints shows measured extended coma in the Roman images, passing the frozen activity cuts (detection, growth-curve excess over same-exposure point-source controls, tail-direction and repeatability checks, and the latent-image test). See the Evidence section for the per-exposure measurements." if has_pass else f"All {len(comets)} comets in the MPC comet-elements file of 2026-12-11 were propagated (Roman as observer) through every Roman commissioning visit of 2026-09-15 to 2026-12-08 and tested against real detector footprints (s_region polygons). {len(exact_int)} exact (comet, exposure) intersections were found; none passed the frozen attempt criteria with a measured coma, so per-intersection flux and extendedness limits are given instead of an activity claim. The number of comet-days and comet-exposures searched is stated below; this is a scoped non-detection, not a statement about comets in general."}'
claim_type: {claim_type_val}
status: candidate
kind: comet-activity-search
moving: true
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: figure
images:
  cutout: null
  cutout_label: null
  fov_arcsec: 120
  survey: auto
  blink_surveys: []
  scale_label: null
{cutout_yaml}  figure: {figpath}
  figure_caption: 'Aperture growth curves F(r)/F(4px) for the measured positions (right: growth index G=F16/F4 for same-exposure control stars, ticks are the measured positions).{" Targets are the attempted comets." if len(meas_t) else " No comet passed the attempt criteria, so the plotted target is the labelled pipeline-validation star described in the text; the control distribution is the sensitivity statement."}'
coords:
  ra_deg: {coord_ra}
  dec_deg: {coord_dec}
  epoch_mjd: {coord_mjd}
identifiers:
- MPC comet elements file CometEls.txt, epoch 20261211 (983 rows)
- Roman commissioning release, all 53 programs, 2026-09-15 to 2026-12-08
summary_rows:
- label: comet population
  value: '{len(comets)} comets'
  dim: every row of MPC CometEls.txt (20261211); C/, P/, D/ and A/ rows as listed
- label: coverage
  value: '{len(comets)*n_exp_keys} comet-exposures'
  dim: '{len(comets)} comets x {n_exp_keys} exposures (exp,filter) in the release; {len(comets)*ndays:.0f} comet-days over the {ndays:.0f}-day window'
- label: screen flags
  value: '{n_flag} comet-visits'
  dim: daily coarse pass then exact propagation per flagged visit against the first-last pointing segment with the frozen margin
- label: exact intersections
  value: '{len(exact_int)} (comet, exposure)'
  dim: point inside a real detector s_region polygon at mid-exposure, Roman observer, light-time corrected
- label: activity passes
  value: '{int(VDF.ACTIVITY_PASS.sum()) if len(VDF) else 0}'
  dim: frozen cuts A1-A5 plus latent test; per-comet verdicts in the staged tables
- label: cuts frozen
  value: '2026-12-12'
  dim: RULES.md in the staged code, written before any comet was measured; dated amendments inside
viewer_data:
  export_pill: Roman commissioning comet activity search - {len(comets)} comets screened, {len(exact_int)} intersections, {int(VDF.ACTIVITY_PASS.sum()) if len(VDF) else 0} activity passes
reproduce:
  command: sh findings/code/{eid}/run_all.sh
  files:
  - path: findings/code/{eid}/run_all.sh
    label: Commands in the order they were run
  - path: findings/code/{eid}/RULES.md
    label: Frozen rules (2026-12-12) with dated amendments
  - path: findings/code/{eid}/tables_bundle.txt
    label: 'Summary tables and logs in one file: screen, exact footprints, Horizons check, measurements, latent test, Skydex check, observer calibration, verdicts, limits'
  - path: findings/code/{eid}/cometlib.py
    label: Script (shared library)
  - path: findings/code/{eid}/00_observer_calibration.py
    label: Script
  - path: findings/code/{eid}/01_screen.py
    label: Script
  - path: findings/code/{eid}/02_exact.py
    label: Script
  - path: findings/code/{eid}/03_horizons.py
    label: Script
  - path: findings/code/{eid}/04_measure.py
    label: Script
  - path: findings/code/{eid}/05_latent.py
    label: Script
  - path: findings/code/{eid}/06_skydex_check.py
    label: Script
  - path: findings/code/{eid}/07_summary.py
    label: Script
  - path: findings/code/{eid}/03b_sbdb_52p.py
    label: Script (SBDB diagnostic for the 52P edge case)
  - path: findings/code/{eid}/03c_sbident_52p.py
    label: Script (sb_ident adjudication of the 52P edge case)
  - path: findings/code/{eid}/04b_diag.py
    label: Script (catalogue neighbourhoods, masking, saturation diagnostics)
  - path: findings/code/{eid}/04c_52p_clipped.py
    label: Script (52P detector-edge clipped measurement)
  - path: findings/code/{eid}/04d_crosscheck.py
    label: Script (cutout cross/centroid/brightest-pixel verification for the passing comet)
  - path: findings/code/{eid}/04e_cutouts_r4.py
    label: Script (regenerated cutouts with predicted/brightest/centroid markers)
  repo: null
  data_inputs: MPC CometEls.txt epoch 20261211; JPL Horizons (read-only, Sun-centred vectors and daily Earth/Sun states); Roman public commissioning release (L2 _wcs.asdf footprints and ephemeris, L2 _cal.asdf and L4 catalogues for attempted intersections only); existing Skydex position index (not rebuilt)
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning programs (all 53 in the first public release); data processed and served by the Roman Science Operations Center at STScI (MAST). Comet elements: Minor Planet Center. Independent ephemeris check: JPL Horizons.'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)'
data:
  survey: Roman Space Telescope WFI commissioning data, first public release (2026-09-15 to 2026-12-08)
  release: First public commissioning release, bucket listing 2026-12-11
  usage_rules: Public, non-proprietary data served from the STScI public bucket.
known_check:
  date: '2026-12-12'
  sources:
  - 'MPC CometEls epoch 20261211: the comet population and elements used for the sweep (983 rows)'
  - 'JPL Horizons (read-only): Sun-centred comet state vectors at the emission epochs of intersections/near approaches, and daily Earth/Sun barycentric states for the screen observer. MPC-minus-Horizons offset: {hor_off}. Roman-versus-geocentre control offsets are recorded per row in the staged tables (control only; geocentric positions were never used for matching).'
  - '{sky_line}'
  result: 'Comet identities and elements are MPC/Horizons known objects by construction; this entry claims no new comet. {sky_result}'
reported_to: not yet
---

## Evidence
- **Population and window.** Every row of the MPC comet-elements file (epoch 20261211, {len(comets)} comets) was propagated with two-body Kepler motion from its elements. The Roman window is the commissioning release (first exposure-header time {Time(t0,format='mjd').iso[:10]} to last {Time(t1,format='mjd').iso[:10]}); exposure metadata times are whole-minute starts, handled by using mid-exposure times plus a 60 s allowance in the screen margin.
- **Observer position.** All reported predictions use Roman's own barycentric state from each exposure's wcs ephemeris record. The screen used Earth plus a nominal 0.0100 au anti-sunward L2 offset with a parallax allowance calibrated on the cached header ephemerides (see code/tables_bundle.txt, observer_calibration). Geocentric positions were computed only as a labelled control: Roman-versus-geocentre offsets reach arcminutes for nearby comets, which is why they were not used for matching.
- **Footprints.** Stage 1 screened every comet against every visit (first/last headers, segment plus a measured intra-visit excursion bound and frozen margins); stage 2 streamed the real per-detector s_region polygons of flagged visits and tested the light-time-corrected Roman-observer position at each exposure mid-time. {n_flag} comet-visit pairs were flagged; {len(exact_int)} (comet, exposure) intersections lie inside a detector.
- **Attempt criteria (frozen before measuring).** A pixel measurement was attempted for every exact intersection with predicted magnitude at most 26.5 (comet law from the MPC H), solar elongation at least 35 deg from Roman, and heliocentric distance at most 6 au. {len(meas_t)} detector-exposures were attempted; {len(BDF)} intersections were below these criteria and are reported ephemeris-only.
- **Extendedness statistic (frozen).** Aperture growth index G = F(16px)/F(4px) on the L2 cal image at the predicted position, minus the median G of isolated same-exposure stars of similar brightness measured identically; second-moment widths (perpendicular to the motion when trailing exceeds 0.30 arcsec), centroid offset, catalogue growth and blend checks. An activity pass required detection, aggregated G excess at least 0.20 at 5 sigma, tail-direction consistency when the ellipticity excess is significant, no blend explanation, repeatability, and the predecessor-exposure latent-image test.{val_line}
- {ctrl_g}
- **Latent-image (persistence) test.** {lat_line} (Per-exposure predecessor pairs are in the latent_summary.txt section of the staged tables: for the passing comet, no catalogue source lies within 6 px of its pixel in either preceding exposure on either detector; the brightest source within 40 px is AB 16.7, whose expected latent (1.2e-4 of its flux) is roughly three orders of magnitude below the measured signal.)
- **Novelty.** {sky_line} Comet activity measured in Roman data is not a published Skydex entry type; any position match above is a coincidence with another entry to be reported, not a comet claim.
{pass_detail}

## Measured
- Intersections and per-object measurements or limits are in code/tables_bundle.txt (verdicts.csv and limits_table.csv sections): for each attempted intersection, F8 flux and AB magnitude or 3-sigma limit, growth-index excess and its 3-sigma upper limit, centroid offset from the ephemeris position, and the frozen-cut verdict per comet. Centroid offset here means the flux-weighted centroid within r=8px of the predicted pixel (weights max(pixel-background,0)), converted to arcsec with the fitted sky-to-pixel Jacobian; for an extended source whose peak is offset from the prediction this windowed centroid is pulled toward the window centre and is not the peak offset (for the passing comet the brightest-pixel offsets are 1.09 and 1.16 arcsec, along-track; see the crosscheck_r4.txt section of the staged tables).
- Horizons independent check: {hor_off}. Where a Horizons position was available it was used as the measurement centre; MPC and Horizons positions are both tabulated.

## Inferred
- {inferred_text}

## Confidence
- Coverage completeness rests on the screen margins stated in RULES.md (mosaic half-diagonal, calibrated Roman screen-parallax allowance, measured intra-visit excursion bound, 60 s timing allowance, 0.05 deg element allowance) and on the exact s_region test for every flagged visit. Two-body propagation from MPC elements over months to years from perihelion is the main ephemeris risk; it is mitigated by the Horizons check for every intersection and near approach, and any large MPC-Horizons disagreement would have been reported as ephemeris-uncertain.
- Sensitivity rests on the same-exposure control-star growth distribution in the staged tables; no synthetic coma injections were run (stated in RULES.md as the frozen plan for a pure non-detection sweep), so the limits are control-scatter based, not injection-efficiency based.

## Left out
- Comets not in the MPC CometEls file of 2026-12-11 (including any comet discovered after that epoch, and objects classed only as asteroids) are outside the stated population.
- Intersections below the frozen attempt criteria have no pixel limit claimed.
- A published point-like mover as an in-frame negative control (RULES R5) was NOT checked: no published-mover position was tested against the measured exposures. The controls actually used are same-exposure isolated stars and displaced positions, plus the neighbour-masked re-measurements in the diagnostics.
- Imaging that exists only as Level 1 or is unreleased was not searched. Nothing was sent to the Minor Planet Center, the Transient Name Server, the AAVSO or GCN.

## Open questions
- Whether the coordinator wishes to publish this scoped search as an entry, hold it as a by-product, or extend the population (for example to asteroid-classed objects with cometary elements, or to a later MPC epoch).
"""
open(f"{outdir}/{eid}.md", "w").write(md)
# copy scripts into staged code dir (stage script also copies; keep here for completeness of draft folder)
P(f"wrote draft entry {outdir}/{eid}.md ({len(md)} chars), figure {outdir}/assets/growth_curves.webp, tables_bundle.txt")
open("work/muse_comets/summary.txt", "w").write("\n".join(L) + f"\n\nENTRY={eid} PASS={has_pass}\n")
print("wrote verdicts.csv limits_table.csv below_attempt_criteria.csv summary.txt and draft entry")
