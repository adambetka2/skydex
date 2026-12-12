---
parent: roman-j174023p730300-transient
id: latent-image-check
title: "Latent-image check: P1084_T57 is not a latent image of a saturated star"
kind: follow-up
author: "@pmcao, Anna Cao, Alex Cao"
date: 2026-12-12
summary: "Predecessor test on all 18 detection exposures over four dates (36 earlier images read): no saturated pixel near the object's pixel; upper latent estimate at most 3.7 percent of the signal. The footprint is a star's."
credit:
  found_by: "@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)"
  measured_by: "@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products"
  observed_by: "Nancy Grace Roman Space Telescope, Wide Field Instrument, public commissioning data (MAST, STScI)"
evidence:
- label: "Why"
  value: "a star that saturates a detector pixel leaves a latent image at that pixel in the next exposure (about 1.2e-4 of its flux 5.7 min later, 0.19 of that one exposure on); in a three-exposure mosaic visit the latents of one star land on one sky position at two pixel positions in every filter, so two pixel positions and several filters do not exclude a latent (found in program 1084: 1518 such sky positions on one date)"
- label: "Detection exposures checked"
  value: "18 (F106 F129 F158 F184; 2026-10-29, 2026-11-06, 2026-12-01, 2026-12-07)"
- label: "Predecessor images read"
  value: "36: the one and two exposures taken immediately before on the instrument, any program, filter or type (programs 1039, 1042, 1084; 34 WFI_IMAGE, 2 WFI_FLAT); 5.6 to 104.4 min earlier, start to start"
- label: "Saturated pixel within 6 px of the object's pixel in a predecessor"
  value: "0 of 18 detection exposures"
- label: "Largest expected latent / claimed signal"
  value: "0.0000"
- label: "Largest upper estimate / claimed signal"
  value: "0.0370 (largest latent fraction, 2.4e-4, applied to the brightest source within 6 px)"
- label: "Detection exposures with the upper estimate below 10 percent of the signal"
  value: "18 of 18"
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
  - label: "P1084_T57 (18 exposures)"
    color: '#1d4ed8'
    style: points
    points:
    - [101.76, -1.432]
    - [5.74, -3.442]
    - [6.21, -5.0]
    - [5.69, -5.0]
    - [8.24, -4.494]
    - [5.74, -4.132]
    - [6.34, -4.389]
    - [5.69, -5.0]
    - [6.31, -4.421]
    - [5.69, -4.836]
    - [5.79, -4.485]
    - [5.74, -3.754]
    - [5.74, -4.424]
    - [5.85, -4.937]
    - [5.74, -5.0]
    - [5.74, -4.503]
    - [5.91, -5.0]
    - [5.59, -3.976]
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
  - path: findings/followups/roman-j174023p730300-transient/code/latent-image-check/latent_summary.csv
    label: "One row per object: exposures checked, predecessors read, gaps, saturated pixels, largest expected and upper latent over the signal, verdict (two known latent images of program 1084 as controls)"
  - path: findings/followups/roman-j174023p730300-transient/code/latent-image-check/latent_rows.csv
    label: "One row per detection exposure and predecessor (one and two exposures before): what sat on the object's pixel and the latent expected from it"
  - path: findings/followups/roman-j174023p730300-transient/code/latent-image-check/latent_footprint.csv
    label: "Footprint test per filter: raw 0.4/0.2 arcsec aperture ratio of the added light against stars and against a latent image, brightest-pixel share"
  - path: findings/followups/roman-j174023p730300-transient/code/latent-image-check/latent_code.txt
    label: "The scripts, concatenated (split at the '### <file name>' lines): latent_plan.py, plan: time-ordered list of every exposure with Level 2 products (53 programs), the detection exposures and their one and two predecessors; cls_cover.py, helper of latent_plan.py: exposure coverage and WCS from the public bucket; latent_read.py, reads 51-row strips of each predecessor image (data and dq) and measures what sat on the object's pixel; latent_io.py, helper of latent_read.py: partial reads of the public Level 2 files; calio.py, helper: reads the public Level 2 calibrated images; latent_gate.sh, starts each single-threaded worker only below the shared machine's load ceiling; latent_l1list.py, lists Level 1 keys in the public bucket (there are none, so exposures that exist only at Level 1 cannot be ordered); latent_verdict.py, expected and upper latent flux per detection exposure, the pass/fail rule and the tables; latent_shape.py, footprint test; t2latent_notes.py, writes this note from the tables"
  data_inputs: "Roman public Level 2 calibrated images and WCS files (anonymous HTTPS from the public bucket; only 51-row strips of each predecessor image are read) and the detection lists of the parent entry; the scripts are run from the root of the search's project directory"
---

## Findings
- **No object of this entry is a latent image of a saturated star.** For every detection exposure the one and two exposures taken just before it on the instrument (whatever the program, filter or exposure type) were read at the same detector pixel, and the latent flux they could leave was compared with the claimed signal. The rule, as written in latent_verdict.py: fail if the expected latent is at least half the signal in at least half of the detection exposures; pass if the upper estimate is below 10 percent of the signal in every exposure, or in at least two thirds of them (at least two) and the others carry no more signal; otherwise not decided.
- **All 18 detection exposures pass**: no saturated pixel within 6 px of the object's pixel in any of the 36 predecessors (programs 1084, 1039, 1042); largest upper estimate 3.7 percent of the signal.
- **Detected on several dates.** The object is measured on 2026-10-29, 11-06, 12-01 and 12-07, at different pointings; a latent lasts minutes, not days.
- **Seen after a long gap.** One F158 exposure starts 101 min after the end of the preceding exposure (a program 1039 dark) and carries the object at S/N 5.7.
- **Footprint.** Over three filters the aperture ratio matches stars (-0.113 +- 0.109) and is 2.7 sigma below a latent image (chi-square 1.1 against stars, 7.5 against a latent); brightest-pixel share 0.29.
- **The test catches real latent images.** Two known latent images of program 1084 (P1084_T67 and P1084_T61, never published) fail it: a star of AB 16.3 or 17.1, saturated in 16 to 38 pixels at the same detector pixel 5.7 min earlier, predicts 0.6 to 1.3 times their measured flux in each of their 4 detection exposures.

| Object | Detection exposures | Predecessors read (from other programs) | Gap to the exposure before, min, start to start (median, largest) | Exposures with a saturated pixel within 6 px in a predecessor | Largest expected latent / signal | Largest upper estimate / signal | Exposures with upper below 10 percent | Outcome |
|---|---|---|---|---|---|---|---|---|
| P1084_T57 | 18 | 36 (4) | 10.5, 104.4 | 0 | 0.0000 | 0.0370 | 18 | pass |
| P1084_T67 (control) | 4 | 8 (0) | 8.7, 12.0 | 4 | 1.2862 | 2.5760 | 0 | fails (latent image) |
| P1084_T61 (control) | 4 | 8 (0) | 8.6, 11.7 | 4 | 0.9050 | 1.8159 | 0 | fails (latent image) |

Expected latent = 1.2e-4 x (raw 0.4 arcsec sum at the object's pixel in the predecessor, local background removed) x (flux scale of the detection exposure) x 1.35 (0.2 arcsec aperture to total, as for the claimed fluxes), and 0.19 of that for the exposure two before; the two are summed. The upper estimate uses 2.4e-4 and the larger of that sum and the raw 0.4 arcsec sum centred on the brightest pixel within 6 px.

## Limits
- Two detection exposures follow their listed predecessor by more than 1.5 min (101.0 min after a dark, 7.1 min after a program 1042 F062 exposure).
- The aperture-ratio part of the footprint test does not separate the two control latent images from stars (chi-square 1.3 and 0.6 against stars, 1.2 and 3.4 against a latent image); their brightest-pixel shares (0.14 and 0.24) do lie below those of stars. The footprint is supporting evidence only; the outcome rests on the predecessor images.
- The latent fraction (1.2e-4, range 0.7e-4 to 2.4e-4, of the star's raw 0.4 arcsec sum, and 0.19 of that one exposure later) was measured in program 1084 at gaps of 5.7 min between exposures. It was not re-measured in other programs, other filters or other gaps.
- The time-ordered list holds only exposures that have Level 2 products in the public bucket (17035 exposures in 6670 visits; the bucket holds no Level 1 files). An exposure that exists only as Level 1 at MAST, or was not released, cannot be placed in the sequence; this matters only where the gap between the end of the listed predecessor and the start of the detection exposure is longer than about 1.5 min.
- Dispersed (grism, prism) and dark predecessors have no flux scale; their pixels were measured in DN/s, and saturated pixels were counted.
- Only the detector rows within 25 px of the object's pixel were read in each predecessor image.
