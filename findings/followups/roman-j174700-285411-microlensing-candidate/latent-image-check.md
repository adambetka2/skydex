---
parent: roman-j174700-285411-microlensing-candidate
id: latent-image-check
title: "Latent-image check: the brightening of S00200 is not a latent image of a saturated star"
kind: follow-up
author: "@pmcao, Anna Cao, Alex Cao"
date: 2026-12-12
summary: "Predecessor test on 10 detection exposures (one per filter and date; 20 earlier images read): three predecessors have a saturated star 5.7-5.9 px away, but the upper latent estimate is at most 0.17 percent of the flux change."
credit:
  found_by: "@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)"
  measured_by: "@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products"
  observed_by: "Nancy Grace Roman Space Telescope, Wide Field Instrument, public commissioning data (MAST, STScI)"
evidence:
- label: "Why"
  value: "a star that saturates a detector pixel leaves a latent image at that pixel in the next exposure (about 1.2e-4 of its flux 5.7 min later, 0.19 of that one exposure on); in a three-exposure mosaic visit the latents of one star land on one sky position at two pixel positions in every filter, so two pixel positions and several filters do not exclude a latent (found in program 1084: 1518 such sky positions on one date)"
- label: "Detection exposures checked"
  value: "10 (F129 F146 F158 F184 F213; 2026-09-15, 2026-09-16, 2026-09-29, 2026-09-30, 2026-10-07, 2026-10-08, 2026-10-12, 2026-10-19, 2026-10-20)"
- label: "Predecessor images read"
  value: "20: the one and two exposures taken immediately before on the instrument, any program, filter or type (programs 1054; 20 WFI_IMAGE); 1.6 to 4.2 min earlier, start to start"
- label: "Saturated pixel within 6 px of the object's pixel in a predecessor"
  value: "3 of 10 detection exposures"
- label: "Largest expected latent / claimed signal"
  value: "0.0000"
- label: "Largest upper estimate / claimed signal"
  value: "0.0017 (largest latent fraction, 2.4e-4, applied to the brightest source within 6 px)"
- label: "Detection exposures with the upper estimate below 10 percent of the signal"
  value: "10 of 10"
- label: "Controls"
  value: "two known latent images of program 1084 (P1084_T67, P1084_T61) fail: expected latent 0.6 to 1.3 times their flux in all 4 exposures of each"
- label: "Outcome"
  value: "pass"
plot:
  mode: scatter
  x_label: Minutes since the start of the exposure before (start to start)
  x_log: true
  y_label: log10 of upper latent estimate / claimed signal (floor -5; pass line -1)
  y_ref: -1
  legend_pos: center-left
  series:
  - label: "S00200 (10 exposures)"
    color: '#1d4ed8'
    style: points
    points:
    - [1.69, -4.458]
    - [2.2, -2.766]
    - [2.58, -4.25]
    - [1.63, -5.0]
    - [1.75, -5.0]
    - [2.05, -3.532]
    - [2.2, -3.878]
    - [2.57, -5.0]
    - [1.7, -5.0]
    - [2.06, -3.794]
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
  - path: findings/followups/roman-j174700-285411-microlensing-candidate/code/latent-image-check/latent_summary.csv
    label: "One row per object: exposures checked, predecessors read, gaps, saturated pixels, largest expected and upper latent over the signal, verdict (two known latent images of program 1084 as controls)"
  - path: findings/followups/roman-j174700-285411-microlensing-candidate/code/latent-image-check/latent_rows.csv
    label: "One row per detection exposure and predecessor (one and two exposures before): what sat on the object's pixel and the latent expected from it"
  - path: findings/followups/roman-j174700-285411-microlensing-candidate/code/latent-image-check/latent_code.txt
    label: "The scripts, concatenated (split at the '### <file name>' lines): latent_plan.py, plan: time-ordered list of every exposure with Level 2 products (53 programs), the detection exposures and their one and two predecessors; cls_cover.py, helper of latent_plan.py: exposure coverage and WCS from the public bucket; latent_read.py, reads 51-row strips of each predecessor image (data and dq) and measures what sat on the object's pixel; latent_io.py, helper of latent_read.py: partial reads of the public Level 2 files; calio.py, helper: reads the public Level 2 calibrated images; latent_gate.sh, starts each single-threaded worker only below the shared machine's load ceiling; latent_l1list.py, lists Level 1 keys in the public bucket (there are none, so exposures that exist only at Level 1 cannot be ordered); latent_verdict.py, expected and upper latent flux per detection exposure, the pass/fail rule and the tables; t2latent_notes.py, writes this note from the tables"
  data_inputs: "Roman public Level 2 calibrated images and WCS files (anonymous HTTPS from the public bucket; only 51-row strips of each predecessor image are read) and the detection lists of the parent entry; the scripts are run from the root of the search's project directory"
---

## Findings
- **No object of this entry is a latent image of a saturated star.** For every detection exposure the one and two exposures taken just before it on the instrument (whatever the program, filter or exposure type) were read at the same detector pixel, and the latent flux they could leave was compared with the claimed signal. The rule, as written in latent_verdict.py: fail if the expected latent is at least half the signal in at least half of the detection exposures; pass if the upper estimate is below 10 percent of the signal in every exposure, or in at least two thirds of them (at least two) and the others carry no more signal; otherwise not decided.
- **All 10 detection exposures pass.** The predecessors are program 1054 exposures 1.6 to 4.2 min earlier. In three of them a saturated star (AB 15.3 to 17.0) lies 5.7 to 5.9 px from the star's pixel; the latent expected at the pixel is 1.5 to 1.9 nJy, and even centred on that star with the largest latent fraction it is at most 188 nJy, against flux changes of 1.1e5 to 1.9e6 nJy in those three exposures (largest ratio over all ten: 0.17 percent).
- The claimed signal here is the change of the star's flux between the dates of each filter (the star's flux where a filter has one date).
- **The test catches real latent images.** Two known latent images of program 1084 (P1084_T67 and P1084_T61, never published) fail it: a star of AB 16.3 or 17.1, saturated in 16 to 38 pixels at the same detector pixel 5.7 min earlier, predicts 0.6 to 1.3 times their measured flux in each of their 4 detection exposures.

| Object | Detection exposures | Predecessors read (from other programs) | Gap to the exposure before, min, start to start (median, largest) | Exposures with a saturated pixel within 6 px in a predecessor | Largest expected latent / signal | Largest upper estimate / signal | Exposures with upper below 10 percent | Outcome |
|---|---|---|---|---|---|---|---|---|
| S00200 | 10 | 20 (0) | 3.0, 4.2 | 3 | 0.0000 | 0.0017 | 10 | pass |
| P1084_T67 (control) | 4 | 8 (0) | 8.7, 12.0 | 4 | 1.2862 | 2.5760 | 0 | fails (latent image) |
| P1084_T61 (control) | 4 | 8 (0) | 8.6, 11.7 | 4 | 0.9050 | 1.8159 | 0 | fails (latent image) |

Expected latent = 1.2e-4 x (raw 0.4 arcsec sum at the object's pixel in the predecessor, local background removed) x (flux scale of the detection exposure) x 1.35 (0.2 arcsec aperture to total, as for the claimed fluxes), and 0.19 of that for the exposure two before; the two are summed. The upper estimate uses 2.4e-4 and the larger of that sum and the raw 0.4 arcsec sum centred on the brightest pixel within 6 px.

## Limits
- Capped at one detection exposure per filter and date (10 of the exposures of the event); the others were not read.
- The cadence here (1.6 to 4.2 min) is shorter than the 5.7 min at which the latent fraction was measured. A latent ten times larger than assumed would still be under 2 percent of the change.
- The latent fraction (1.2e-4, range 0.7e-4 to 2.4e-4, of the star's raw 0.4 arcsec sum, and 0.19 of that one exposure later) was measured in program 1084 at gaps of 5.7 min between exposures. It was not re-measured in other programs, other filters or other gaps.
- The time-ordered list holds only exposures that have Level 2 products in the public bucket (17035 exposures in 6670 visits; the bucket holds no Level 1 files). An exposure that exists only as Level 1 at MAST, or was not released, cannot be placed in the sequence; this matters only where the gap between the end of the listed predecessor and the start of the detection exposure is longer than about 1.5 min.
- Dispersed (grism, prism) and dark predecessors have no flux scale; their pixels were measured in DN/s, and saturated pixels were counted.
- Only the detector rows within 25 px of the object's pixel were read in each predecessor image.
