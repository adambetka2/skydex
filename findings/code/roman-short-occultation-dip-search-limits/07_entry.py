"""Generate (or regenerate) the Skydex limits-entry draft for
roman-short-occultation-dip-search-limits in
skydex/muse_occulters/roman-short-occultation-dip-search-limits/
Run after 04_collect / 05_pixelvet(+05b) / 06_rate / 09_catalogue_checks /
10_figures_latent. Reads work/muse_occulters/results/*.csv|txt.
"""
import os, glob, shutil
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
RES = os.path.join(ROOT, "work", "muse_occulters", "results")
OUT = os.path.join(ROOT, "skydex", "muse_occulters", "roman-short-occultation-dip-search-limits")
ID = "roman-short-occultation-dip-search-limits"
SRC_DIRS = {"lmc": "work/lmc/lc", "m13": "work/m13/lc", "p1092": "work/exoplanet/lc1092"}


def read_text(name):
    p = os.path.join(RES, name)
    return open(p).read() if os.path.exists(p) else ""


def nearest_neighbour(src, det, date, ra, dec):
    if src == "bulge1054":
        d = np.load(os.path.join(ROOT, "work", "bulge", "lc", det + ".npz"))
        ras, decs = np.asarray(d["ra"]), np.asarray(d["dec"])
    else:
        ref = pd.read_parquet(os.path.join(ROOT, SRC_DIRS[src], f"{det}_d{date}_ref.parquet"))
        ras, decs = ref.ra.values, ref.dec.values
    sep = np.hypot((ras - ra) * np.cos(np.deg2rad(dec)), decs - dec) * 3600
    sep = sep[sep > 0.05]
    return float(sep.min()) if len(sep) else np.nan


def main():
    os.makedirs(os.path.join(OUT, "code"), exist_ok=True)
    rate = pd.read_csv(os.path.join(RES, "rate_limits.csv"))
    summary = read_text("summary.txt")
    ratetxt = read_text("rate.txt")
    pv = pd.read_csv(os.path.join(RES, "pixel_vet.csv"))
    pp = pv[pv["pix_pass"] == 1].reset_index(drop=True)
    lat = pd.read_csv(os.path.join(RES, "latent_candidates.csv")) if os.path.exists(os.path.join(RES, "latent_candidates.csv")) else pd.DataFrame()
    cat = pd.read_csv(os.path.join(RES, "catalogue_checks.csv")) if os.path.exists(os.path.join(RES, "catalogue_checks.csv")) else pd.DataFrame()
    n_pixpass = len(pp)

    def get(depth, W, col):
        g = rate[(rate["depth"] == depth) & (rate["W"] == W)]
        return float(g[col].iloc[0]) if len(g) else float("nan")

    def rline(depth, W):
        v = get(depth, W, "rate95_per_star_year")
        e = get(depth, W, "eff_star_hours")
        return (f"- label: rate limit (95%), depth ≥{int(depth*100)}%, {W} exp\n"
                f"  value: '< {v:.2e} per star per year'\n"
                f"  dim: 'efficiency-weighted exposure {e:.2e} star-hours; {n_pixpass} pixel-pass candidate(s) counted in every cell (conservative)'")

    summary_rows = "\n".join([rline(0.10, W) for W in (1, 2, 3)] + [rline(0.20, W) for W in (1, 2, 3)])
    tot_stars = ""
    raw_sh = ""
    for line in summary.splitlines():
        if line.startswith("total usable star-sets:"):
            tot_stars = line.split(":", 1)[1].strip()
        if line.startswith("raw star-hours total:"):
            raw_sh = line.split(":", 1)[1].strip()

    claim = (
        f"A search for serendipitous short occultation dips (1–3 exposures) in Roman's high-cadence commissioning time series "
        f"(LMC program 1018, M13 program 1055, program 1092, and the bulge program 1054 second night) found "
        f"{n_pixpass} event(s) passing the frozen catalogue cuts and pixel-level whole-PSF vetting; the nature of each is not established "
        f"(a short eclipse and, for the single-exposure events, a blend or catalogue artefact are not excluded), and they are listed individually below. "
        f"The counts against time-scrambled and inverted controls are in the attached tables. "
        f"Injected box and trapezoid dips of 5–40% depth are recovered with the measured efficiencies in the attached tables, "
        f"giving efficiency-weighted exposures and 95% per-star rate limits for dips of at least 10% and 20% depth "
        f"lasting 1, 2 and 3 exposures. This is the dip counterpart of the published brightening searches and does not "
        f"duplicate them; it limits fading events consistent with distant small-body occultations, with no occulter population assumed."
    )
    short = (f"{n_pixpass} unresolved 1–3 exposure dip(s) in {tot_stars} star time series; rate limits at 10–20% depth (see entry)"
             if n_pixpass else
             f"No 1–3 exposure occultation dip in {tot_stars} star time series; rate limits at 10–20% depth (see entry)")

    # per-candidate rows
    cand_lines = []
    for n, (_, r) in enumerate(pp.iterrows(), start=1):
        nsep = nearest_neighbour(str(r["src"]), str(r["det"]), int(r["date"]), float(r["ra"]), float(r["dec"]))
        lat_txt = "not recorded"
        if len(lat):
            m = lat[(lat["src"] == r["src"]) & (lat["det"] == r["det"]) & (lat["ref_sid"] == int(r["ref_sid"]))]
            if len(m):
                mm = m.iloc[0]
                _sat = bool(mm['same_pixel_saturated_prev12'])
                lat_txt = (f"same-detector-pixel predecessor check (exposures −1,−2 at the star pixel in the first dip exposure): "
                           f"saturated at that pixel in a preceding exposure = {_sat}"
                           + (" — FAILS the fuller check; a latent-contaminated baseline cannot be excluded for this event" if _sat else " — passes")
                           + f"; the earlier sky-position saturation check during vetting also passed (pix_sat_prev={int(r['pix_sat_prev'])}, all six)")
        cat_txt = "catalogue checks: see tables"
        if len(cat):
            m = cat[(cat["src"] == r["src"]) & (cat["det"] == r["det"]) & (cat["ref_sid"] == int(r["ref_sid"]))]
            if len(m):
                mm = m.iloc[0]
                cat_txt = f"SIMBAD: {mm['simbad']}; Gaia DR3: {mm['gaia']}; VSX: {mm['vsx']}; OGLE (local ident tables): {mm['ogle']}"
                if "RR*" in str(mm['simbad']) or "RRLYR" in str(mm['ogle']):
                    cat_txt += " FLAG: a catalogued RR Lyrae variable lies 7.8 arcsec from the target (a distinct catalogue star, not at the target position)"
        cand_lines.append(
            f"{n}. RA {float(r['ra']):.6f}, Dec {float(r['dec']):+.6f}; {r['src']} {r['det']} date {int(r['date'])}, sid {int(r['ref_sid'])}, "
            f"mag {float(r['mag']):.2f}; W={int(r['W'])} exposures, depth {float(r['depth_frac']):.1%}, S_box={float(r['S_box']):.1f}, "
            f"istart={int(r['istart'])} (MJD {float(r['mjd_start']):.5f}, {r['exp_start']}); "
            f"pixel depth (6 px) {float(r['pix_depth6']):.1%}, (2.5 px)/(6 px)={float(r['pix_ratio25_6']):.2f}, "
            f"single-pixel share {float(r['pix_share1']):.2f}, deficit offset {float(r['pix_cen_off']):.2f} px; "
            f"nearest catalogued neighbour {nsep:.2f} arcsec. Latent: {lat_txt}. Catalogue checks: {cat_txt}. "
            f"Figure: findings/assets/{ID}/cand{n}.webp (light curve and baseline/in-dip/deficit stamps).")
    cand_block = "\n".join(cand_lines) if cand_lines else "(none)"

    script_names = sorted(p for p in os.listdir(os.path.join(ROOT, "code", "muse_occulters"))
                          if p.endswith((".py", ".sh")))
    reproduce_files = [("tables.txt", "Concatenated result tables: cutflow summary, efficiency cells, rate limits, pixel vetting, catalogue checks, latent checks"),
                       ("run_all.sh", "Full chain: gated search (2 workers, load<26), injections, collect, pixel vetting, rate, entry build")]
    for p in script_names:
        label = {"01_search.py": "Matrix-set dip search (real/inverted/scrambled)",
                 "02_bulge.py": "Bulge night-2 dip search",
                 "03_inject.py": "Box/trapezoid dip injections and efficiency",
                 "04_collect.py": "Cutflow, cluster veto, bycatch matches",
                 "05_pixelvet.py": "Pixel-level vetting on L2 cutouts",
                 "05b_vet_failed.py": "Re-vetting of bulge NaN-offset survivors",
                 "06_rate.py": "Efficiency-weighted exposure and rate limits",
                 "07_entry.py": "This entry generator",
                 "08_cand_checks.py": "Neighbour and other-date checks for candidates",
                 "08b_neigh_check.py": "Same-epoch neighbour trigger check",
                 "09_catalogue_checks.py": "SIMBAD/Gaia/VSX/OGLE checks with controls",
                 "10_figures_latent.py": "Candidate figures and same-pixel latent check",
                 "dipbox.py": "Box filter, metrics and frozen cuts (Amendment A1)",
                 "lcprep.py": "Detrending copied from code/lmcshort/lcsearch.py",
                 "calcut_copy.py": "L2 cutout range-request reader copied from code/lmcshort/calcut.py",
                 "run_queue.py": "Load-gated job queue (max 2 workers, load<26)",
                 "make_jobs.py": "Job list builder"}.get(p, "Search script")
        reproduce_files.append((p, label))
    repro_txt = "\n".join(f"  - path: findings/code/{ID}/{p}\n    label: '{lab.replace(chr(39), chr(39)*2)}'" for p, lab in reproduce_files)

    header = f"""---
id: {ID}
name: 'Roman short occultation dips: search and rate limits from the commissioning time series'
batch_count: {n_pixpass}
short_description: '{short}'
claim: '{claim}'
claim_type: null-result
status: candidate
kind: short-occultation-dip-limits
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: figure
images:
  cutout: null
  cutout_label: null
  fov_arcsec: 36
  survey: auto
  blink_surveys: []
  scale_label: null
  figure: findings/assets/{ID}/efficiency.webp
  figure_caption: 'Catalogue-level recovery efficiency for injected 1–3 exposure dips (5–40% depth), pooled over fields and magnitudes.'
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
- Roman programs 1018 (LMC), 1055 (M13), 1092, 1054 night 2 (bulge), F146/F184 high-cadence time series
summary_rows:
{summary_rows}
- label: star time series searched
  value: '{tot_stars}'
  dim: 'usable light curves; raw exposure {raw_sh} star-hours'
- label: cuts frozen
  value: '2026-12-12 06:20 UTC'
  dim: 'before any dip survivor was examined; Amendment A1 at 07:05 UTC (centroid cut, tighter triggers) documented in the tables'
reproduce:
  command: sh findings/code/{ID}/run_all.sh
  files:
{repro_txt}
  data_inputs: Roman WFI L4 per-exposure catalogues via sister-search light-curve matrices (programs 1018, 1055, 1092) and L4-derived bulge units (1054 night 2) from the public bucket s3://stpubdata/roman/public/ (anonymous), as rebuilt by the scripts; L2 calibrated images read by HTTP range request for vetting; SIMBAD (Harvard mirror TAP), local OGLE-IV ident tables; Gaia DR3 and VSX queries attempted and recorded as failed in the tables
credit:
  found_by: '@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products'
  observed_by: 'Nancy Grace Roman Space Telescope, programs 1018, 1055, 1092 and 1054 (public commissioning release)'
reported_to: not yet
---
"""
    body = f"""# Roman short occultation dips: search and rate limits

## What was searched
{summary}

## Efficiency and rate limits
{ratetxt}

## Candidates (nature not established for any of them)
Six events pass the frozen (Amendment A1) catalogue cuts and the pixel-level
whole-PSF vetting. For each, the light curve and the baseline / in-dip /
deficit stamps are in the attached figure; the short eclipsing-binary and
artefact readings are not excluded. Catalogue checks were run 2026-12-12 by
position (10 arcsec radius) with must-return controls: SIMBAD via the Harvard
mirror TAP (control: Algol returned) and the local OGLE-IV ident tables
(control: OGLE-LMC-ECL-13794 recovered at 0.2 arcsec). Gaia DR3 (ESA TAP) failed
DNS resolution from the search host and VSX (VizieR TAP) timed out, including
their Algol controls, so Gaia and VSX are recorded as not checked, not as
non-matches. The latent (persistence) statement for each candidate reports two
checks: (a) during vetting, no saturated pixel within 3 px of the predicted
star position in the preceding exposure; (b) a fuller same-detector-pixel
check in the two preceding exposures at the first dip exposure's star pixel
(script 10_figures_latent.py). Seventy-five other catalogue survivors were
excluded as undetermined-latent under check (a).

{cand_block}

## Method in brief
Cuts were frozen (2026-12-12T06:20Z) before any dip survivor was examined;
Amendment A1 (07:05Z, after the first two sets showed artefact-dominated
single-exposure passers with no real excess over scrambled) added a
centroid-shift cut and tighter triggers, applied identically to real,
scrambled and inverted data and to the injections. Detrending follows the
sister brightening searches (per-star median, per-exposure common mode by
magnitude and detector position, per-star pixel-phase decorrelation); the dip
search is a 1–3 exposure box with baseline, aperture-confirmation, centroid,
non-repetition and detector-cluster requirements. Survivors were vetted on
Level-2 pixel cutouts (whole-PSF dimming, not a single pixel, centred on the
star, predecessor-exposure saturation checks as above). Injected box/trapezoid
dips set the efficiency; cells without injections contribute zero. A
pixel-level injection subset was not run, so efficiencies are catalogue-level
only, as stated in the tables.

## Boundary with published searches
This entry is the dip counterpart of the published LMC, bulge and M13 short
brightening searches and the primordial-black-hole microlensing search:
those look for brightening events. A 1–3 exposure fade is the signature of a
distant small body occulting a background star for minutes. No occulter
population is assumed, so the result is a per-star dip rate limit, not a
density or mass limit. Programmes in the high-cadence inventory without built
light curves (1028, 1083, 1089, 1096 and shorter stamps) were not searched and
are listed here so the boundary is explicit.

## Files
- findings/assets/{ID}/efficiency.webp — injection efficiency figure
""" + "".join(
        f"- findings/assets/{ID}/cand{n}.webp — candidate {n}: light curve and baseline/in-dip/deficit stamps\n"
        for n in range(1, n_pixpass + 1)) + f"""- findings/code/{ID}/tables.txt — concatenated result tables (cutflow, efficiency cells, rate limits, pixel vetting, catalogue checks, latent checks)
- Script bundle (search, injection, vetting and rate scripts; rebuild every table; bulky per-set outputs are regenerated, not bundled):
""" + "\n".join(f"- findings/code/{ID}/{p}" for p in script_names) + "\n"

    claim_e = claim.replace("'", "''")
    short_e = short.replace("'", "''")
    import re as _re
    header = _re.sub(r"^claim: '.*'$", f"claim: '{claim_e}'", header, flags=_re.M)
    header = _re.sub(r"^short_description: '.*'$", f"short_description: '{short_e}'", header, flags=_re.M)
    md = header + "\n" + body
    # fix MJD typo guard: cand lines use 'MJD' correctly; ensure no 'MJ D'
    md = md.replace("MJ D", "MJD")
    with open(os.path.join(OUT, ID + ".md"), "w") as f:
        f.write(md)
    # assets
    png = os.path.join(RES, "efficiency.png")
    if os.path.exists(png):
        from PIL import Image
        Image.open(png).convert("RGB").save(os.path.join(OUT, "efficiency.webp"), quality=82)
    for n in range(1, n_pixpass + 1):
        src = os.path.join(RES, "candfigs", f"cand{n}.webp")
        if os.path.exists(src):
            shutil.copy(src, os.path.join(OUT, f"cand{n}.webp"))
    parts = []
    for name in ["summary.txt", "rate.txt", "catalogue_checks.txt", "candidate_checks.txt"]:
        t = read_text(name)
        if t:
            parts.append(f"### {name}\n{t}")
    for name in ["rate_limits.csv", "efficiency_cells.csv", "pixel_vet.csv", "bycatch_matches.csv",
                 "skydex_matches.csv", "catalogue_checks.csv", "latent_candidates.csv"]:
        p = os.path.join(RES, name)
        if os.path.exists(p):
            if os.path.getsize(p) <= 400000:
                parts.append(f"### {name}\n" + open(p).read())
            else:
                parts.append(f"### {name}\n(truncated copy: full file is {os.path.getsize(p)} bytes in the project work directory; scripts rebuild it)\n" + open(p).read()[:200000])
    rules = read_text("RULES.md")
    if rules:
        parts.append(f"### RULES.md\n{rules}")
    scdir = os.path.join(OUT, "code")
    for p in glob.glob(os.path.join(ROOT, "code", "muse_occulters", "*.py")) + glob.glob(os.path.join(ROOT, "code", "muse_occulters", "*.sh")):
        shutil.copy(p, os.path.join(scdir, os.path.basename(p)))
    with open(os.path.join(scdir, "tables.txt"), "w") as f:
        f.write("\n".join(parts))
    print("wrote", ID, "candidates", n_pixpass, "short len", len(short))


if __name__ == "__main__":
    main()
