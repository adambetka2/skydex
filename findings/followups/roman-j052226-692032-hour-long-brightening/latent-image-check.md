---
parent: roman-j052226-692032-hour-long-brightening
id: latent-image-check
title: "Latent-image check: the hour-long brightening of LMC star 46793 is not a latent image"
kind: follow-up
author: "@pmcao, Anna Cao, Alex Cao"
date: 2026-12-12
summary: "Predecessor test on 10 exposures across the rise, plateau and fall (20 earlier images, all program 1018 F146): no saturated pixel within 20 px; upper latent estimate at most 2.6 nJy, 0.5 percent of the 510 nJy peak excess."
credit:
  found_by: "@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)"
  measured_by: "@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products"
  observed_by: "Nancy Grace Roman Space Telescope, Wide Field Instrument, public commissioning data (MAST, STScI)"
evidence:
- label: "Why"
  value: "a star that saturates a detector pixel leaves a latent image at that pixel in the next exposure (about 1.2e-4 of its flux 5.7 min later, 0.19 of that one exposure on); in a three-exposure mosaic visit the latents of one star land on one sky position at two pixel positions in every filter, so two pixel positions and several filters do not exclude a latent (found in program 1084: 1518 such sky positions on one date)"
- label: "Detection exposures checked"
  value: "10 (F146; 2026-11-30)"
- label: "Predecessor images read"
  value: "20: the one and two exposures taken immediately before on the instrument, any program, filter or type (programs 1018; 20 WFI_IMAGE); 1.8 to 4.1 min earlier, start to start"
- label: "Saturated pixel within 6 px of the object's pixel in a predecessor"
  value: "0 of 10 detection exposures"
- label: "Largest expected latent / claimed signal"
  value: "0.0019"
- label: "Largest upper estimate / claimed signal"
  value: "0.0060 (largest latent fraction, 2.4e-4, applied to the brightest source within 6 px)"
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
  - label: "LMC star 46793 (10 exposures)"
    color: '#1d4ed8'
    style: points
    points:
    - [1.85, -2.464]
    - [2.08, -2.431]
    - [1.89, -2.424]
    - [1.95, -2.224]
    - [1.95, -2.487]
    - [1.95, -2.232]
    - [1.89, -2.392]
    - [1.89, -2.397]
    - [2.01, -2.436]
    - [1.95, -2.422]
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
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/latent-image-check/latent_summary.csv
    label: "One row per object: exposures checked, predecessors read, gaps, saturated pixels, largest expected and upper latent over the signal, verdict (two known latent images of program 1084 as controls)"
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/latent-image-check/latent_rows.csv
    label: "One row per detection exposure and predecessor (one and two exposures before): what sat on the object's pixel and the latent expected from it"
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/latent-image-check/timeline_a.csv
    label: "Every exposure of 2026-11-30 09:00-13:00 UT on this field: start, pointing offsets, flux ratio"
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/latent-image-check/latent_code.txt
    label: "The scripts, concatenated (split at the '### <file name>' lines): latent_plan.py, plan: time-ordered list of every exposure with Level 2 products (53 programs), the detection exposures and their one and two predecessors; cls_cover.py, helper of latent_plan.py: exposure coverage and WCS from the public bucket; latent_read.py, reads 51-row strips of each predecessor image (data and dq) and measures what sat on the object's pixel; latent_io.py, helper of latent_read.py: partial reads of the public Level 2 files; calio.py, helper: reads the public Level 2 calibrated images; latent_gate.sh, starts each single-threaded worker only below the shared machine's load ceiling; latent_l1list.py, lists Level 1 keys in the public bucket (there are none, so exposures that exist only at Level 1 cannot be ordered); latent_verdict.py, expected and upper latent flux per detection exposure, the pass/fail rule and the tables; t2latent_notes.py, writes this note from the tables"
  data_inputs: "Roman public Level 2 calibrated images and WCS files (anonymous HTTPS from the public bucket; only 51-row strips of each predecessor image are read) and the detection lists of the parent entry; the scripts are run from the root of the search's project directory"
---

## Findings
- **No object of this entry is a latent image of a saturated star.** For every detection exposure the one and two exposures taken just before it on the instrument (whatever the program, filter or exposure type) were read at the same detector pixel, and the latent flux they could leave was compared with the claimed signal. The rule, as written in latent_verdict.py: fail if the expected latent is at least half the signal in at least half of the detection exposures; pass if the upper estimate is below 10 percent of the signal in every exposure, or in at least two thirds of them (at least two) and the others carry no more signal; otherwise not decided.
- **All 10 exposures pass.** Every predecessor is a program 1018 F146 exposure of the same field 1.8 to 4.1 min earlier, with pointing steps of 0.2 to 0.6 arcsec. No pixel within 20 px of the star's pixel is saturated in any of them; the brightest source within 6 px is AB 21.7 to 22.3 (the star and its neighbours). The latent expected at the pixel is at most 0.81 nJy and the upper estimate at most 2.57 nJy, against the peak excess of 510 nJy.
- **Nothing else was observed in between.** All 123 exposures of the release between 09:00 and 13:00 UT on 2026-11-30 on this detector are program 1018 F146 exposures (cadence 110.7 to 137.6 s). The dither offsets repeat every 12 exposures (difference from 12 exposures earlier: median 0.11 px), while the flux rises over about 20 min, stays up for about 65 min and falls over about 20 min; the brightening does not follow the dither cycle.
- The star itself is not saturated (no saturated pixel within 20 px of its pixel in any predecessor), so its own persistence cannot make the signal.
- **The test catches real latent images.** Two known latent images of program 1084 (P1084_T67 and P1084_T61, never published) fail it: a star of AB 16.3 or 17.1, saturated in 16 to 38 pixels at the same detector pixel 5.7 min earlier, predicts 0.6 to 1.3 times their measured flux in each of their 4 detection exposures.

| Object | Detection exposures | Predecessors read (from other programs) | Gap to the exposure before, min, start to start (median, largest) | Exposures with a saturated pixel within 6 px in a predecessor | Largest expected latent / signal | Largest upper estimate / signal | Exposures with upper below 10 percent | Outcome |
|---|---|---|---|---|---|---|---|---|
| LMC star 46793 | 10 | 20 (0) | 2.9, 4.1 | 0 | 0.0019 | 0.0060 | 10 | pass |
| P1084_T67 (control) | 4 | 8 (0) | 8.7, 12.0 | 4 | 1.2862 | 2.5760 | 0 | fails (latent image) |
| P1084_T61 (control) | 4 | 8 (0) | 8.6, 11.7 | 4 | 0.9050 | 1.8159 | 0 | fails (latent image) |

Expected latent = 1.2e-4 x (raw 0.4 arcsec sum at the object's pixel in the predecessor, local background removed) x (flux scale of the detection exposure) x 1.35 (0.2 arcsec aperture to total, as for the claimed fluxes), and 0.19 of that for the exposure two before; the two are summed. The upper estimate uses 2.4e-4 and the larger of that sum and the raw 0.4 arcsec sum centred on the brightest pixel within 6 px.

## Limits
- The cadence here (about 2 min) is shorter than the 5.7 min at which the latent fraction was measured. A latent ten times larger than assumed would still be 5 percent of the excess.
- The latent fraction (1.2e-4, range 0.7e-4 to 2.4e-4, of the star's raw 0.4 arcsec sum, and 0.19 of that one exposure later) was measured in program 1084 at gaps of 5.7 min between exposures. It was not re-measured in other programs, other filters or other gaps.
- The time-ordered list holds only exposures that have Level 2 products in the public bucket (17035 exposures in 6670 visits; the bucket holds no Level 1 files). An exposure that exists only as Level 1 at MAST, or was not released, cannot be placed in the sequence; this matters only where the gap between the end of the listed predecessor and the start of the detection exposure is longer than about 1.5 min.
- Dispersed (grism, prism) and dark predecessors have no flux scale; their pixels were measured in DN/s, and saturated pixels were counted.
- Only the detector rows within 25 px of the object's pixel were read in each predecessor image.
