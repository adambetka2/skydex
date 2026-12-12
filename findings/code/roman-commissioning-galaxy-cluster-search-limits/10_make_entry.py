import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[_v]="1"
# Generates the Skydex draft entry for muse_clusters into skydex/muse_clusters/<id>/.
import json
import numpy as np, pandas as pd
from PIL import Image
ID="roman-commissioning-galaxy-cluster-search-limits"
OUT=f"skydex/muse_clusters/{ID}"; os.makedirs(OUT,exist_ok=True)
# --- figures: three example artefact cutouts as webp <=150KB
examples=[("1084_00","bright_star"),("1062_12","coverage_edge"),("1062_53","projection_no_concentration")]
for label,tag in examples:
    im=Image.open(f"work/muse_clusters/figs/batch/{label}.png").convert("RGB")
    im.thumbnail((600,600))
    im.save(f"{OUT}/{tag}.webp",quality=62)
# --- injection recovery plot data (overall by excess, per field)
series=[]
colours={"1049":"#257de0","1062":"#f47230","1084":"#2aa56b"}
names={"1049":"COSMOS 1049","1062":"EDFS 1062","1084":"PFAC 1084"}
for p in ("1049","1062","1084"):
    d=pd.read_csv(f"work/muse_clusters/results/injection3_{p}.csv")
    pts=[]
    for ex,sub in d.groupby("excess"):
        pts.append([float(ex),round(float(sub.recovered.mean()),3),0.0])
    series.append(dict(label=names[p],color=colours[p],points=pts))
plot_yaml="""  plot:
    mode: line
    x_label: Injected excess members within 90 arcsec
    y_label: Fraction recovered at the frozen threshold
    y_ref: 0.5
    series:"""
for s in series:
    plot_yaml+=f'\n    - label: "{s["label"]}"\n      color: "{s["color"]}"\n      points:'
    for pt in s["points"]:
        plot_yaml+=f"\n      - [{pt[0]:.0f}, {pt[1]}, 0.0]"
entry=f"""---
id: {ID}
name: 'Roman commissioning fields: red-sequence galaxy-cluster search and its limits'
short_description: 'Red-sequence cluster search in three Roman fields: no new cluster survives pixel checks; limits stated'
claim: 'A red-sequence overdensity search of the Roman commissioning fields 1049 (COSMOS), 1062 (Euclid Deep Field South) and 1084 (PFAC deep field) finds no new galaxy cluster that survives all pre-set checks. The finder (90 arcsec apertures, colour slices, slice-fraction statistic; significance at least 7, excess at least 10 members) returns 15, 58 and 57 candidates in the three fields against 0 in colour-shuffled and position-scrambled controls, but 4, 49 and 74 candidates at colour slices displaced by 1.25 mag, so it detects red-galaxy clustering in general rather than one red sequence. Of the 130 candidates, 22 (including all 15 in COSMOS) match a known SIMBAD galaxy cluster within 180 arcsec. Every one of the remaining 73 unique unmatched positions was inspected in Roman L3 F158 pixel cutouts: 54 are coverage-edge artefacts, 15 are bright-star (diffraction/halo) artefacts and 4 are projections without a central concentration or plausible brightest-cluster galaxy; none is credible as a new cluster. The same finder recovers the known cluster Abell 3128 in the program 1061 field (positive control). Catalogue-level injections show the search is sensitive only to rich, compact systems: recovery at 80 excess members is 66%, 36% and 57% in the three fields, and near zero at 20 or fewer.'
claim_type: null-result
status: candidate
kind: galaxy-cluster-search-limits
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutout: null
  cutout_label: null
  cutouts:
  - src: findings/assets/{ID}/bright_star.webp
    label: 'Unmatched candidate at RA 266.2296, Dec +73.1532 (program 1084): a saturated bright star with diffraction spikes at the aperture centre; the catalogue slice members are spike artefacts'
  - src: findings/assets/{ID}/coverage_edge.webp
    label: 'Unmatched candidate at RA 59.25796, Dec -49.28337 (program 1062): the 90 arcsec aperture extends beyond the image coverage edge'
  - src: findings/assets/{ID}/projection_no_concentration.webp
    label: 'Unmatched candidate at RA 59.29633, Dec -49.25837 (program 1062): complete coverage, but slice members are uniform with no central concentration or central brightest-cluster galaxy'
  crosshair: false
  fov_arcsec: 240
  survey: auto
  blink_surveys: []
  scale_label: 240 arcsec across
  figure: null
  figure_caption: null
coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null
identifiers:
- Roman WFI program 1049
- Roman WFI program 1062
- Roman WFI program 1084
- Roman WFI program 1061
summary_rows:
- label: Searched
  value: 140,022 + 439,792 + 658,682 sources in programs 1049, 1062, 1084
  dim: de-duplicated multi-filter samples (F158 S/N at least 5, colour partner at least 3), 12,856 to 22,625 aperture centres per field
- label: Candidates at the frozen threshold
  value: 15 (1049), 58 (1062), 57 (1084)
  dim: colour-shuffled controls 0 in all fields; position-scrambled controls 0; displaced-slice controls 4, 49, 74
- label: Known-cluster matches
  value: 22 of 130 within 180 arcsec in SIMBAD
  dim: all 15 COSMOS candidates match known clusters; the program 1061 field recovers Abell 3128 as a positive control
- label: Unmatched positions pixel-checked
  value: '73 unique positions: 54 coverage-edge, 15 bright-star, 4 projection, 0 credible'
  dim: Roman L3 F158 coadd cutouts, 240 arcsec across, slice members marked
- label: Injection recovery (80 excess members)
  value: 66% (1049), 36% (1062), 57% (1084)
  dim: catalogue-level injections only; 0-9% at 20 excess members; compact (sigma 30 arcsec) recovered better than diffuse (60 arcsec)
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning programs 1049, 1061, 1062 and 1084; data processed and served by the Roman Science Operations Center at STScI (MAST). Known-cluster positions: SIMBAD (Harvard mirror TAP).'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)'
data:
  survey: Roman Space Telescope WFI commissioning data, programs 1049, 1061, 1062, 1084
  release: First public commissioning release (bucket listing of 2026-12-09)
viewer_data:
  export_pill: No new galaxy cluster survives the pixel checks; recovery is rich-and-compact only
{plot_yaml}
reproduce:
  command: 'See attach/ scripts and run_all.sh in the attached code bundle; they rebuild every table in the bundle from the public bucket catalogues.'
  data_inputs: 'Public Roman bucket L3 sky-cell L4 catalogues and L3 coadd images (anonymous read-only); SIMBAD Harvard TAP cone searches'
---

## What was searched

Programs 1049 (COSMOS; F062 and F158, 60 s exposures), 1062 (Euclid Deep Field South; F062, F087, F106, F129, F158, F184, 307 s) and 1084 (PFAC deep field; F087, F106, F129, F158, F184, 294-601 s), plus program 1061 (field containing Abell 3128) as a positive control. Multi-filter source samples were built from the public L3 sky-cell source catalogues, de-duplicated within 1.5 arcsec, and searched on a 30 arcsec grid of 90 arcsec apertures in colour slices (primary colour F062-F158, or F106-F158 in program 1084; slice centres 0.50 to 3.00 mag in steps of 0.25, half-width 0.20 mag). The frozen candidate conditions, written before the survivors were examined, are a slice-fraction significance of at least 7, an excess of at least 10 members and at least 15 slice members in the aperture. Two earlier versions of the statistic failed their controls and were replaced by dated amendments recorded in the attached rules file; only the final version is used here.

## Real against controls

At the frozen threshold the three fields give 15, 58 and 57 candidates. Colour-shuffled catalogues (three realisations each) and position-scrambled catalogues (three each) give 0 candidates in every field, so the statistic is calibrated against those nulls. Colour slices displaced by +1.25 mag, however, give 4, 49 and 74 candidates: the finder responds to red-galaxy clustering at many colours, not only to a single red sequence. Every candidate therefore requires individual verification, which is what the rest of this entry reports.

## Known clusters and the positive control

Cross-matching by position against SIMBAD (Harvard TAP; the control cone on Abell 3128 returns cluster rows, so the query path is confirmed): 22 of the 130 candidates lie within 180 arcsec of a known galaxy cluster, including all 15 in COSMOS (for example [KLI2012] clusters). These are repeats of published structures, not new findings. In the program 1061 field the same finder returns candidates tiling Abell 3128 (z = 0.060), e.g. at RA 52.731, Dec -52.463 with significance 12.2 and 147 excess members: the positive control passes at the rich end.

## Pixel verification of every unmatched candidate

The remaining 108 candidate rows group into 73 unique positions (44 in program 1062, 29 in program 1084; none in 1049). Each was rendered from the Roman L3 F158 sky-cell coadd covering it (240 arcsec across, slice members marked) and classified against criteria stated in advance:

- **Coverage-edge artefact (54)**: the aperture extends over a detector/pointing gap or outside the coadd footprint, so the aperture/annulus comparison is biased. This is the dominant failure mode in the mosaic fields.
- **Bright-star artefact (15)**: a saturated star with diffraction spikes or a halo inside the aperture; the catalogue slice members lie along the spikes. In program 1084, 14 of the 29 unmatched positions are of this kind.
- **Projection without central concentration (4)**: coverage is complete and no bright star explains the signal, but the slice members are uniformly distributed with no central concentration and no plausible brightest-cluster galaxy near the centre.
- **Credible (0)**: no candidate shows both a central brightest-cluster galaxy and a concentrated red membership under complete coverage.

The three attached cutouts show one example of each artefact/projection class. Because none of the 73 survives, no new cluster is claimed and the latent-image test (required for single-visit sources) is not applicable: nothing is claimed from any single visit.

## Sensitivity (injections)

Synthetic red-sequence clusters injected into scrambled catalogues (excess 10 to 80 members, colour scatter 0.12 mag, spatial sigma 30 or 60 arcsec, 20 trials per configuration; catalogue level only, not pixel level) are recovered at the frozen threshold with fractions: at 80 excess members, 0.66 (1049), 0.36 (1062) and 0.57 (1084) overall, higher for sigma 30 arcsec (0.82, 0.50, 0.63) than for sigma 60 arcsec (0.50, 0.22, 0.51); at 40 members, 0.18, 0.14 and 0.37; at 20 members, 0.09 or less in all fields; at 10 members, zero. The search therefore constrains only rich, compact overdensities, and the non-detection of a new cluster is scoped accordingly: this search would often have missed a poor or diffuse cluster, especially in the deep 1062 field where the background is dense.

## What was not checked

- Programs 1020 and 1089 were catalogued but not searched: they consist of many disjoint pointings, so the whole-field grid used here does not apply (a per-pointing tiling would be a different method).
- Known-cluster checks beyond SIMBAD (NED cluster catalogues, redMaPPer, SPT/ACT cluster lists) were not run; SIMBAD galaxy-cluster coverage is incomplete at high redshift, so "unmatched" above means unmatched in SIMBAD within 180 arcsec, not certified new. The pixel classification is what removes these candidates, not the catalogue absence.
- Pixel-level completeness (source detection on the images) was not measured; injections are catalogue-level.
- Redshifts are not measured for any candidate; slice colours are reported as colours only.

## Reproduce

The attached code bundle contains the catalogue builder, de-duplication, the v3 search with its three control types, the injection script, the SIMBAD/Skydex checks, the batch pixel renderer and montage/classification scripts, plus the rules file with its dated amendments and the output tables (candidate lists with nearest known cluster, injection recovery, and the 73 pixel classifications). `run_all.sh` lists the commands in order. L3 coadd images are not bundled; the pixel script downloads only the needed sky cells from the public bucket and deletes them after rendering.
"""
open(f"{OUT}/{ID}.md","w").write(entry)
print("wrote",f"{OUT}/{ID}.md","short_desc_len",len("Red-sequence cluster search in three Roman fields: no new cluster survives pixel checks; limits stated"))
# bundled tables text
parts=[]
for f in ["work/muse_clusters/results/summary3_1049.json","work/muse_clusters/results/summary3_1062.json","work/muse_clusters/results/summary3_1084.json","work/muse_clusters/results/summary3_1061.json"]:
    parts.append(f"### {f}\n"+open(f).read())
for f in ["work/muse_clusters/results/pixel_classifications.csv","work/muse_clusters/results/nearest_clg_all.csv"]:
    parts.append(f"### {f}\n"+open(f).read())
import pandas as pd
for p in (1049,1062,1084):
    d=pd.read_csv(f"work/muse_clusters/results/injection3_{p}.csv")
    summ=d.groupby(["excess","cen","bcg","sig"]).recovered.agg(["sum","count"]).reset_index()
    parts.append(f"### injection_recovery_{p}.csv\n"+summ.to_csv(index=False))
open(f"{OUT}/tables.txt","w").write("\n".join(parts))
print("wrote tables.txt bytes",os.path.getsize(f"{OUT}/tables.txt"))
