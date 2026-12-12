---
parent: roman-j034215-471306-transient
id: latent-image-check
title: "Latent-image check: G1089_T01 is not a latent image; one exposure after a saturated grism trace measured directly"
kind: follow-up
author: "@pmcao, Anna Cao, Alex Cao"
date: 2026-12-12
summary: "Predecessor test on 40 detection exposures (80 earlier images): upper latent below 10% of the signal in 39. The 40th follows a saturated grism trace by 37 min; its latent there is at most 22 +- 11 nJy against 448 +- 163 nJy."
credit:
  found_by: "@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)"
  measured_by: "@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products"
  observed_by: "Nancy Grace Roman Space Telescope, Wide Field Instrument, public commissioning data (MAST, STScI)"
evidence:
- label: "Why"
  value: "a star that saturates a detector pixel leaves a latent image at that pixel in the next exposure (about 1.2e-4 of its flux 5.7 min later, 0.19 of that one exposure on); in a three-exposure mosaic visit the latents of one star land on one sky position at two pixel positions in every filter, so two pixel positions and several filters do not exclude a latent (found in program 1084: 1518 such sky positions on one date)"
- label: "Detection exposures checked"
  value: "40 (F062 F087 F106 F129 F158 F184 F213; 2026-11-16, 2026-11-17)"
- label: "Predecessor images read"
  value: "80: the one and two exposures taken immediately before on the instrument, any program, filter or type (programs 1019, 1089; 77 WFI_IMAGE, 3 WFI_SPECTRAL); 1.3 to 40.6 min earlier, start to start"
- label: "Saturated pixel within 6 px of the object's pixel in a predecessor"
  value: "1 of 40 detection exposures"
- label: "Largest expected latent / claimed signal"
  value: "0.0016"
- label: "Largest upper estimate / claimed signal"
  value: "0.0049 (largest latent fraction, 2.4e-4, applied to the brightest source within 6 px)"
- label: "Detection exposures with the upper estimate below 10 percent of the signal"
  value: "39 of 40"
- label: "Controls"
  value: "two known latent images of program 1084 (P1084_T67, P1084_T61) fail: expected latent 0.6 to 1.3 times their flux in all 4 exposures of each"
- label: "Outcome"
  value: "pass"
images:
  cutouts:
  - src: findings/followups/roman-j034215-471306-transient/assets/latent-image-check/g1089_grism.png
    label: "Grism exposure before the first F158 exposure of 2026-11-16 (saturated pixels) and the F158 exposure 37 min later"
plot:
  mode: scatter
  x_label: Minutes since the start of the exposure before (start to start)
  x_log: true
  y_label: log10 of upper latent estimate / claimed signal (floor -5; pass line -1)
  y_ref: -1
  legend_pos: center-left
  series:
  - label: "G1089_T01 (40 exposures)"
    color: '#1d4ed8'
    style: points
    points:
    - [2.15, -5.0]
    - [1.84, -4.04]
    - [1.84, -4.135]
    - [1.79, -2.307]
    - [1.79, -4.26]
    - [1.89, -5.0]
    - [1.26, -3.6]
    - [1.79, -4.0]
    - [2.41, -4.27]
    - [1.26, -3.831]
    - [1.84, -3.605]
    - [2.0, -4.467]
    - [1.84, -4.171]
    - [1.89, -4.415]
    - [1.89, -4.842]
    - [1.26, -3.534]
    - [1.79, -4.198]
    - [1.89, -4.971]
    - [1.26, -3.569]
    - [1.79, -5.0]
    - [1.79, -5.0]
    - [1.84, -5.0]
    - [1.79, -3.525]
    - [22.72, -2.897]
    - [1.84, -3.847]
    - [1.84, -5.0]
    - [1.84, -4.528]
    - [1.79, -4.446]
    - [1.84, -3.593]
    - [1.79, -5.0]
    - [1.79, -5.0]
    - [1.84, -5.0]
    - [1.84, -4.109]
    - [1.79, -5.0]
    - [1.84, -5.0]
    - [1.89, -4.12]
    - [1.79, -3.793]
    - [1.84, -5.0]
  - label: "known latent images, controls (8 exposures)"
    color: '#dc2626'
    style: points
    points:
    - [5.79, 0.324]
    - [5.74, 0.411]
    - [5.74, 0.282]
    - [5.85, 0.403]
    - [5.69, 0.115]
    - [5.74, 0.241]
    - [5.69, 0.058]
    - [5.69, 0.259]
reproduce:
  command: null
  files:
  - path: findings/followups/roman-j034215-471306-transient/code/latent-image-check/latent_summary.csv
    label: "One row per object: exposures checked, predecessors read, gaps, saturated pixels, largest expected and upper latent over the signal, verdict (two known latent images of program 1084 as controls)"
  - path: findings/followups/roman-j034215-471306-transient/code/latent-image-check/latent_rows.csv
    label: "One row per detection exposure and predecessor (one and two exposures before): what sat on the object's pixel and the latent expected from it"
  - path: findings/followups/roman-j034215-471306-transient/code/latent-image-check/latent_footprint.csv
    label: "Footprint test per filter: raw 0.4/0.2 arcsec aperture ratio of the added light against stars and against a latent image, brightest-pixel share"
  - path: findings/followups/roman-j034215-471306-transient/code/latent-image-check/g1089_grism.txt
    label: "Direct measurement of the grism latent in the F158 exposure 37 min later"
  - path: findings/followups/roman-j034215-471306-transient/code/latent-image-check/latent_code.txt
    label: "The scripts, concatenated (split at the '### <file name>' lines): latent_plan.py, plan: time-ordered list of every exposure with Level 2 products (53 programs), the detection exposures and their one and two predecessors; cls_cover.py, helper of latent_plan.py: exposure coverage and WCS from the public bucket; latent_read.py, reads 51-row strips of each predecessor image (data and dq) and measures what sat on the object's pixel; latent_io.py, helper of latent_read.py: partial reads of the public Level 2 files; calio.py, helper: reads the public Level 2 calibrated images; latent_gate.sh, starts each single-threaded worker only below the shared machine's load ceiling; latent_l1list.py, lists Level 1 keys in the public bucket (there are none, so exposures that exist only at Level 1 cannot be ordered); latent_verdict.py, expected and upper latent flux per detection exposure, the pass/fail rule and the tables; latent_shape.py, footprint test; latent_g1089_grism.py, direct measurement of the grism latent; t2latent_notes.py, writes this note from the tables"
  data_inputs: "Roman public Level 2 calibrated images and WCS files (anonymous HTTPS from the public bucket; only 51-row strips of each predecessor image are read) and the detection lists of the parent entry; the scripts are run from the root of the search's project directory"
---

## Findings
- **No object of this entry is a latent image of a saturated star.** For every detection exposure the one and two exposures taken just before it on the instrument (whatever the program, filter or exposure type) were read at the same detector pixel, and the latent flux they could leave was compared with the claimed signal. The rule, as written in latent_verdict.py: fail if the expected latent is at least half the signal in at least half of the detection exposures; pass if the upper estimate is below 10 percent of the signal in every exposure, or in at least two thirds of them (at least two) and the others carry no more signal; otherwise not decided.
- **39 of 40 detection exposures pass with a wide margin**: the largest upper estimate is 0.49 percent of the signal.
- **One exposure follows a saturated dispersed trace.** The first F158 exposure of 2026-11-16 on detector wfi02 (r0108905037001002001_0001) follows a program 1019 grism exposure that started 38.7 min earlier (37.3 min end to start). That grism exposure has 44 saturated pixels within 6 px of the object's pixel (a 15 x 121 px saturated strip), so the latent fraction cannot be applied (no usable count rate under saturation). It was measured directly instead: in the F158 exposure the sky inside the saturated strip is brighter than in a ring 2 to 8 px outside it by 2.11 +- 1.07 nJy per pixel (object's own pixels left out). A latent of that surface brightness adds 21.9 +- 11.2 nJy to the 0.2 arcsec aperture before the local background is removed; the object's flux in this exposure is 448 +- 163 nJy.
- **Same pointing, same flux.** In 4 pairs at the same pointing, the second exposure carries 0.82 +- 0.21 of the first (a latent would fall to 0.2 to 0.4).
- **Footprint.** Over five filters the aperture ratio matches stars (+0.026 +- 0.072) and is 4.3 sigma below a latent image (chi-square 1.1 against stars, 19.9 against a latent); brightest-pixel share 0.37.
- **The test catches real latent images.** Two known latent images of program 1084 (P1084_T67 and P1084_T61, never published) fail it: a star of AB 16.3 or 17.1, saturated in 16 to 38 pixels at the same detector pixel 5.7 min earlier, predicts 0.6 to 1.3 times their measured flux in each of their 4 detection exposures.

| Object | Detection exposures | Predecessors read (from other programs) | Gap to the exposure before, min, start to start (median, largest) | Exposures with a saturated pixel within 6 px in a predecessor | Largest expected latent / signal | Largest upper estimate / signal | Exposures with upper below 10 percent | Outcome |
|---|---|---|---|---|---|---|---|---|
| G1089_T01 | 40 | 80 (3) | 3.1, 40.6 | 1 | 0.0016 | 0.0049 | 39 | pass |
| P1084_T67 (control) | 4 | 8 (0) | 8.7, 12.0 | 4 | 1.2862 | 2.5760 | 0 | fails (latent image) |
| P1084_T61 (control) | 4 | 8 (0) | 8.6, 11.7 | 4 | 0.9050 | 1.8159 | 0 | fails (latent image) |

Expected latent = 1.2e-4 x (raw 0.4 arcsec sum at the object's pixel in the predecessor, local background removed) x (flux scale of the detection exposure) x 1.35 (0.2 arcsec aperture to total, as for the claimed fluxes), and 0.19 of that for the exposure two before; the two are summed. The upper estimate uses 2.4e-4 and the larger of that sum and the raw 0.4 arcsec sum centred on the brightest pixel within 6 px.

## Limits
- Two detection exposures follow their listed predecessor by more than 1.5 min (37.3 min after the grism exposure, and 21.7 min), so an unlisted exposure in between cannot be excluded from here.
- The aperture-ratio part of the footprint test does not separate the two control latent images from stars (chi-square 1.3 and 0.6 against stars, 1.2 and 3.4 against a latent image); their brightest-pixel shares (0.14 and 0.24) do lie below those of stars. The footprint is supporting evidence only; the outcome rests on the predecessor images.
- The latent fraction (1.2e-4, range 0.7e-4 to 2.4e-4, of the star's raw 0.4 arcsec sum, and 0.19 of that one exposure later) was measured in program 1084 at gaps of 5.7 min between exposures. It was not re-measured in other programs, other filters or other gaps.
- The time-ordered list holds only exposures that have Level 2 products in the public bucket (17035 exposures in 6670 visits; the bucket holds no Level 1 files). An exposure that exists only as Level 1 at MAST, or was not released, cannot be placed in the sequence; this matters only where the gap between the end of the listed predecessor and the start of the detection exposure is longer than about 1.5 min.
- Dispersed (grism, prism) and dark predecessors have no flux scale; their pixels were measured in DN/s, and saturated pixels were counted.
- Only the detector rows within 25 px of the object's pixel were read in each predecessor image.
