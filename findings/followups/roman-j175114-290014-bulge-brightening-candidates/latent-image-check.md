---
parent: roman-j175114-290014-bulge-brightening-candidates
id: latent-image-check
title: "Latent-image check: none of the thirteen bulge brightenings is a latent image of a saturated star"
kind: follow-up
author: "@pmcao, Anna Cao, Alex Cao"
date: 2026-12-12
summary: "Predecessor test on 63 detection exposures of all 13 stars (126 earlier images read): four stars have a saturated neighbour 3.5-5.4 px away in a predecessor, but every upper latent estimate is below 0.9 percent of the flux change."
credit:
  found_by: "@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)"
  measured_by: "@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products"
  observed_by: "Nancy Grace Roman Space Telescope, Wide Field Instrument, public commissioning data (MAST, STScI)"
evidence:
- label: "Why"
  value: "a star that saturates a detector pixel leaves a latent image at that pixel in the next exposure (about 1.2e-4 of its flux 5.7 min later, 0.19 of that one exposure on); in a three-exposure mosaic visit the latents of one star land on one sky position at two pixel positions in every filter, so two pixel positions and several filters do not exclude a latent (found in program 1084: 1518 such sky positions on one date)"
- label: "Detection exposures checked"
  value: "63 (F062 F184 F213; 2026-10-07, 2026-10-08, 2026-10-19, 2026-10-20)"
- label: "Predecessor images read"
  value: "126: the one and two exposures taken immediately before on the instrument, any program, filter or type (programs 1054; 126 WFI_IMAGE); 1.6 to 4.5 min earlier, start to start"
- label: "Saturated pixel within 6 px of the object's pixel in a predecessor"
  value: "8 of 63 detection exposures"
- label: "Largest expected latent / claimed signal"
  value: "0.0038"
- label: "Largest upper estimate / claimed signal"
  value: "0.0085 (largest latent fraction, 2.4e-4, applied to the brightest source within 6 px)"
- label: "Detection exposures with the upper estimate below 10 percent of the signal"
  value: "63 of 63"
- label: "Controls"
  value: "two known latent images of program 1084 (P1084_T67, P1084_T61) fail: expected latent 0.6 to 1.3 times their flux in all 4 exposures of each"
- label: "Outcome"
  value: "pass for all 13 objects"
plot:
  mode: scatter
  x_label: Minutes since the start of the exposure before (start to start)
  x_log: true
  y_label: log10 of upper latent estimate / claimed signal (floor -5; pass line -1)
  y_ref: -1
  legend_pos: center-left
  series:
  - label: "these 13 stars (63 exposures)"
    color: '#1d4ed8'
    style: points
    points:
    - [2.05, -5.0]
    - [1.75, -4.197]
    - [2.06, -4.592]
    - [2.05, -4.19]
    - [2.05, -3.947]
    - [2.05, -4.105]
    - [2.05, -3.942]
    - [1.63, -2.178]
    - [2.16, -3.623]
    - [1.69, -2.23]
    - [2.05, -3.819]
    - [1.75, -4.199]
    - [2.16, -4.314]
    - [1.74, -4.35]
    - [2.05, -4.409]
    - [2.05, -5.0]
    - [2.05, -5.0]
    - [2.05, -5.0]
    - [2.06, -5.0]
    - [2.05, -4.349]
    - [2.05, -2.663]
    - [2.05, -4.431]
    - [2.05, -2.643]
    - [2.05, -3.559]
    - [2.31, -3.341]
    - [2.05, -3.712]
    - [2.41, -3.525]
    - [1.75, -2.846]
    - [2.05, -3.662]
    - [1.75, -2.989]
    - [2.06, -3.738]
    - [1.7, -3.762]
    - [2.17, -3.923]
    - [1.7, -3.847]
    - [2.05, -3.856]
    - [1.69, -2.229]
    - [2.1, -2.519]
    - [1.69, -2.252]
    - [2.1, -2.49]
    - [1.58, -3.134]
    - [2.05, -3.682]
    - [1.69, -3.132]
    - [2.05, -3.621]
    - [1.69, -5.0]
    - [2.06, -5.0]
    - [1.69, -5.0]
    - [2.05, -4.686]
    - [1.74, -5.0]
    - [2.06, -4.701]
    - [2.0, -4.064]
    - [1.75, -3.097]
    - [2.07, -2.071]
    - [2.05, -4.566]
    - [2.05, -3.295]
    - [2.05, -4.423]
    - [2.05, -3.306]
    - [2.11, -5.0]
    - [1.69, -5.0]
    - [2.05, -5.0]
    - [2.11, -4.477]
    - [2.17, -5.0]
    - [2.05, -4.425]
    - [2.18, -5.0]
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
  - path: findings/followups/roman-j175114-290014-bulge-brightening-candidates/code/latent-image-check/latent_summary.csv
    label: "One row per object: exposures checked, predecessors read, gaps, saturated pixels, largest expected and upper latent over the signal, verdict (two known latent images of program 1084 as controls)"
  - path: findings/followups/roman-j175114-290014-bulge-brightening-candidates/code/latent-image-check/latent_rows.csv
    label: "One row per detection exposure and predecessor (one and two exposures before): what sat on the object's pixel and the latent expected from it"
  - path: findings/followups/roman-j175114-290014-bulge-brightening-candidates/code/latent-image-check/latent_code.txt
    label: "The scripts, concatenated (split at the '### <file name>' lines): latent_plan.py, plan: time-ordered list of every exposure with Level 2 products (53 programs), the detection exposures and their one and two predecessors; cls_cover.py, helper of latent_plan.py: exposure coverage and WCS from the public bucket; latent_read.py, reads 51-row strips of each predecessor image (data and dq) and measures what sat on the object's pixel; latent_io.py, helper of latent_read.py: partial reads of the public Level 2 files; calio.py, helper: reads the public Level 2 calibrated images; latent_gate.sh, starts each single-threaded worker only below the shared machine's load ceiling; latent_l1list.py, lists Level 1 keys in the public bucket (there are none, so exposures that exist only at Level 1 cannot be ordered); latent_verdict.py, expected and upper latent flux per detection exposure, the pass/fail rule and the tables; t2latent_notes.py, writes this note from the tables"
  data_inputs: "Roman public Level 2 calibrated images and WCS files (anonymous HTTPS from the public bucket; only 51-row strips of each predecessor image are read) and the detection lists of the parent entry; the scripts are run from the root of the search's project directory"
---

## Findings
- **No object of this entry is a latent image of a saturated star.** For every detection exposure the one and two exposures taken just before it on the instrument (whatever the program, filter or exposure type) were read at the same detector pixel, and the latent flux they could leave was compared with the claimed signal. The rule, as written in latent_verdict.py: fail if the expected latent is at least half the signal in at least half of the detection exposures; pass if the upper estimate is below 10 percent of the signal in every exposure, or in at least two thirds of them (at least two) and the others carry no more signal; otherwise not decided.
- **All 13 stars pass, in every exposure checked.** The predecessors are program 1054 exposures 1.6 to 4.5 min earlier. Four stars (J174320.01-292329.7, J174813.10-275316.2, J174853.34-300212.1, J174500.74-272329.1) have a saturated neighbour (AB 14.6 to 15.7) 3.5 to 5.4 px from their pixel in one or two predecessors. The latent expected at the pixel is at most 358 nJy, and the upper estimate at most 1742 nJy, against flux changes of 1.1e5 to 1.5e6 nJy in those exposures; the largest ratio over all 13 stars is 0.85 percent (J174500.74-272329.1).
- The claimed signal is the change of the star's flux between the two dates of each filter (the star's flux itself where a filter has one date).
- **The test catches real latent images.** Two known latent images of program 1084 (P1084_T67 and P1084_T61, never published) fail it: a star of AB 16.3 or 17.1, saturated in 16 to 38 pixels at the same detector pixel 5.7 min earlier, predicts 0.6 to 1.3 times their measured flux in each of their 4 detection exposures.

| Object | Detection exposures | Predecessors read (from other programs) | Gap to the exposure before, min, start to start (median, largest) | Exposures with a saturated pixel within 6 px in a predecessor | Largest expected latent / signal | Largest upper estimate / signal | Exposures with upper below 10 percent | Outcome |
|---|---|---|---|---|---|---|---|---|
| J175114.97-290014.5 | 7 | 14 (0) | 2.8, 4.1 | 0 | 0.0000 | 0.0001 | 7 | pass |
| J174320.01-292329.7 | 4 | 8 (0) | 2.8, 4.2 | 2 | 0.0012 | 0.0066 | 4 | pass |
| J174435.85-294234.2 | 4 | 8 (0) | 2.8, 4.2 | 0 | 0.0000 | 0.0001 | 4 | pass |
| J174511.01-275818.6 | 4 | 8 (0) | 2.9, 4.2 | 0 | 0.0000 | 0.0000 | 4 | pass |
| J175059.42-285329.8 | 4 | 8 (0) | 2.9, 4.1 | 0 | 0.0004 | 0.0023 | 4 | pass |
| J174519.65-301653.8 | 4 | 8 (0) | 3.1, 4.5 | 0 | 0.0001 | 0.0005 | 4 | pass |
| J174813.10-275316.2 | 4 | 8 (0) | 2.7, 4.4 | 2 | 0.0003 | 0.0014 | 4 | pass |
| J174635.98-281952.0 | 4 | 8 (0) | 2.8, 4.2 | 0 | 0.0000 | 0.0002 | 4 | pass |
| J174853.34-300212.1 | 4 | 8 (0) | 2.9, 4.5 | 2 | 0.0005 | 0.0059 | 4 | pass |
| J174611.33-273443.6 | 4 | 8 (0) | 2.8, 4.1 | 0 | 0.0001 | 0.0007 | 4 | pass |
| J174322.75-274614.6 | 6 | 12 (0) | 2.7, 4.2 | 0 | 0.0000 | 0.0000 | 6 | pass |
| J174500.74-272329.1 | 7 | 14 (0) | 2.8, 4.1 | 2 | 0.0038 | 0.0085 | 7 | pass |
| J174224.96-281533.3 | 7 | 14 (0) | 3.0, 4.3 | 0 | 0.0000 | 0.0000 | 7 | pass |
| P1084_T67 (control) | 4 | 8 (0) | 8.7, 12.0 | 4 | 1.2862 | 2.5760 | 0 | fails (latent image) |
| P1084_T61 (control) | 4 | 8 (0) | 8.6, 11.7 | 4 | 0.9050 | 1.8159 | 0 | fails (latent image) |

Expected latent = 1.2e-4 x (raw 0.4 arcsec sum at the object's pixel in the predecessor, local background removed) x (flux scale of the detection exposure) x 1.35 (0.2 arcsec aperture to total, as for the claimed fluxes), and 0.19 of that for the exposure two before; the two are summed. The upper estimate uses 2.4e-4 and the larger of that sum and the raw 0.4 arcsec sum centred on the brightest pixel within 6 px.

## Limits
- Capped at one detection exposure per star, filter and date; the other exposures were not read.
- The cadence here (1.6 to 4.5 min) is shorter than the 5.7 min at which the latent fraction was measured. A latent ten times larger than assumed would still be under 9 percent of the change for every star.
- The latent fraction (1.2e-4, range 0.7e-4 to 2.4e-4, of the star's raw 0.4 arcsec sum, and 0.19 of that one exposure later) was measured in program 1084 at gaps of 5.7 min between exposures. It was not re-measured in other programs, other filters or other gaps.
- The time-ordered list holds only exposures that have Level 2 products in the public bucket (17035 exposures in 6670 visits; the bucket holds no Level 1 files). An exposure that exists only as Level 1 at MAST, or was not released, cannot be placed in the sequence; this matters only where the gap between the end of the listed predecessor and the start of the detection exposure is longer than about 1.5 min.
- Dispersed (grism, prism) and dark predecessors have no flux scale; their pixels were measured in DN/s, and saturated pixels were counted.
- Only the detector rows within 25 px of the object's pixel were read in each predecessor image.
