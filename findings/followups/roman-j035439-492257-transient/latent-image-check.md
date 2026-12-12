---
parent: roman-j035439-492257-transient
id: latent-image-check
title: "Latent-image check: T03 is not a latent image of a saturated star (one exposure and the prism gap noted)"
kind: follow-up
author: "@pmcao, Anna Cao, Alex Cao"
date: 2026-12-12
summary: "Predecessor test on all 24 detection exposures (48 earlier images read): no saturated star under the pixel; upper latent below 10% of the signal in 23 of 24. A latent fades, but T03 keeps its flux in 12 same-pixel pairs (1.00 +- 0.05)."
credit:
  found_by: "@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)"
  measured_by: "@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products"
  observed_by: "Nancy Grace Roman Space Telescope, Wide Field Instrument, public commissioning data (MAST, STScI)"
evidence:
- label: "Why"
  value: "a star that saturates a detector pixel leaves a latent image at that pixel in the next exposure (about 1.2e-4 of its flux 5.7 min later, 0.19 of that one exposure on); in a three-exposure mosaic visit the latents of one star land on one sky position at two pixel positions in every filter, so two pixel positions and several filters do not exclude a latent (found in program 1084: 1518 such sky positions on one date)"
- label: "Detection exposures checked"
  value: "24 (F062 F087 F106 F129 F158 F184; 2026-10-11)"
- label: "Predecessor images read"
  value: "48: the one and two exposures taken immediately before on the instrument, any program, filter or type (programs 1028, 1062; 42 WFI_IMAGE, 6 WFI_SPECTRAL (Level 1 at MAST, local count-rate image)); 5.4 to 73.9 min earlier, start to start"
- label: "Saturated pixel within 6 px of the object's pixel in a predecessor"
  value: "0 of 24 detection exposures"
- label: "Largest expected latent / claimed signal"
  value: "0.0002"
- label: "Largest upper estimate / claimed signal"
  value: "0.5155 (largest latent fraction, 2.4e-4, applied to the brightest source within 6 px)"
- label: "Detection exposures with the upper estimate below 10 percent of the signal"
  value: "23 of 24"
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
  - label: "T03 (24 exposures)"
    color: '#1d4ed8'
    style: points
    points:
    - [68.51, -0.288]
    - [5.37, -1.28]
    - [32.04, -4.136]
    - [5.37, -3.496]
    - [7.85, -3.344]
    - [5.37, -3.246]
    - [7.85, -3.621]
    - [5.37, -3.51]
    - [6.06, -4.621]
    - [5.37, -3.7]
    - [6.07, -3.848]
    - [5.37, -3.409]
    - [6.0, -3.676]
    - [5.37, -3.487]
    - [6.11, -3.465]
    - [5.37, -3.527]
    - [6.14, -5.0]
    - [5.37, -3.614]
    - [6.09, -5.0]
    - [5.37, -3.598]
    - [7.75, -3.646]
    - [7.06, -3.309]
    - [7.69, -3.643]
    - [7.06, -3.41]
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
  - path: findings/followups/roman-j035439-492257-transient/code/latent-image-check/latent_summary.csv
    label: "One row per object: exposures checked, predecessors read, gaps, saturated pixels, largest expected and upper latent over the signal, verdict (two known latent images of program 1084 as controls)"
  - path: findings/followups/roman-j035439-492257-transient/code/latent-image-check/latent_rows.csv
    label: "One row per detection exposure and predecessor (one and two exposures before): what sat on the object's pixel and the latent expected from it"
  - path: findings/followups/roman-j035439-492257-transient/code/latent-image-check/latent_footprint.csv
    label: "Footprint test per filter: raw 0.4/0.2 arcsec aperture ratio of the added light against stars and against a latent image, brightest-pixel share"
  - path: findings/followups/roman-j035439-492257-transient/code/latent-image-check/t03_prism.txt
    label: "Prism (Level 1 only) predecessors of the F158 exposures, measured on local count-rate images"
  - path: findings/followups/roman-j035439-492257-transient/code/latent-image-check/override_t03.csv
    label: "The same rows as used by latent_verdict.py"
  - path: findings/followups/roman-j035439-492257-transient/code/latent-image-check/latent_code.txt
    label: "The scripts, concatenated (split at the '### <file name>' lines): latent_plan.py, plan: time-ordered list of every exposure with Level 2 products (53 programs), the detection exposures and their one and two predecessors; cls_cover.py, helper of latent_plan.py: exposure coverage and WCS from the public bucket; latent_read.py, reads 51-row strips of each predecessor image (data and dq) and measures what sat on the object's pixel; latent_io.py, helper of latent_read.py: partial reads of the public Level 2 files; calio.py, helper: reads the public Level 2 calibrated images; latent_gate.sh, starts each single-threaded worker only below the shared machine's load ceiling; latent_l1list.py, lists Level 1 keys in the public bucket (there are none, so exposures that exist only at Level 1 cannot be ordered); latent_verdict.py, expected and upper latent flux per detection exposure, the pass/fail rule and the tables; latent_shape.py, footprint test; latent_t03prism.py, measures the prism predecessors of the F158 exposures; t2latent_notes.py, writes this note from the tables"
  data_inputs: "Roman public Level 2 calibrated images and WCS files (anonymous HTTPS from the public bucket; only 51-row strips of each predecessor image are read) and the detection lists of the parent entry; the scripts are run from the root of the search's project directory"
---

## Findings
- **No object of this entry is a latent image of a saturated star.** For every detection exposure the one and two exposures taken just before it on the instrument (whatever the program, filter or exposure type) were read at the same detector pixel, and the latent flux they could leave was compared with the claimed signal. The rule, as written in latent_verdict.py: fail if the expected latent is at least half the signal in at least half of the detection exposures; pass if the upper estimate is below 10 percent of the signal in every exposure, or in at least two thirds of them (at least two) and the others carry no more signal; otherwise not decided.
- **One exposure has a larger upper estimate than the others, and it does not fit a latent image.** The first F062 exposure on detector wfi01 (r0106202001001001001_0001) follows a program 1028 F146 exposure of another field (pointing step 88798 arcsec) taken 68.5 min earlier. No pixel within 6 px of T03's pixel was saturated there; the brightest source within 6 px is AB 20.4 at 5.5 px. The latent expected at T03's own pixel is 0; the upper estimate, centred on that neighbour with the largest latent fraction, is 20.4 + 6.9 nJy, 0.52 of the 52.8 nJy measured in that exposure. The second exposure at the same pixel is brighter, not fainter, while a latent fades from one exposure to the next, and 68.5 min is twelve times the gap at which the latent fraction was measured.
- **T03 keeps its flux when the pointing stays.** In 12 pairs of exposures taken at the same pointing one after the other, the second carries 1.00 +- 0.05 of the flux of the first. A latent image would fall to 0.2 to 0.4 of it.
- **The F158 predecessors are prism exposures that exist only as Level 1 at MAST.** The three prism exposures immediately before each F158 exposure were read from local count-rate images built from those Level 1 files: no saturated pixel within 20 px of T03's pixel, and the raw sum at the pixel between the 0.02nd and 71st percentiles of random positions on the same images (t03_prism.txt).
- **Footprint.** Over four filters the raw 0.4/0.2 arcsec aperture ratio of the added light matches stars on the same exposures (+0.095 +- 0.088) and is 2.3 sigma below the 1.5 of a latent image (chi-square 3.5 against stars, 8.6 against a latent); the brightest pixel holds 0.33 of the 0.2 arcsec flux (stars 0.29 to 0.34, latent images 0.16 to 0.22).
- **The test catches real latent images.** Two known latent images of program 1084 (P1084_T67 and P1084_T61, never published) fail it: a star of AB 16.3 or 17.1, saturated in 16 to 38 pixels at the same detector pixel 5.7 min earlier, predicts 0.6 to 1.3 times their measured flux in each of their 4 detection exposures.

| Object | Detection exposures | Predecessors read (from other programs) | Gap to the exposure before, min, start to start (median, largest) | Exposures with a saturated pixel within 6 px in a predecessor | Largest expected latent / signal | Largest upper estimate / signal | Exposures with upper below 10 percent | Outcome |
|---|---|---|---|---|---|---|---|---|
| T03 | 24 | 48 (3) | 11.4, 73.9 | 0 | 0.0002 | 0.5155 | 23 | pass |
| P1084_T67 (control) | 4 | 8 (0) | 8.7, 12.0 | 4 | 1.2862 | 2.5760 | 0 | fails (latent image) |
| P1084_T61 (control) | 4 | 8 (0) | 8.6, 11.7 | 4 | 0.9050 | 1.8159 | 0 | fails (latent image) |

Expected latent = 1.2e-4 x (raw 0.4 arcsec sum at the object's pixel in the predecessor, local background removed) x (flux scale of the detection exposure) x 1.35 (0.2 arcsec aperture to total, as for the claimed fluxes), and 0.19 of that for the exposure two before; the two are summed. The upper estimate uses 2.4e-4 and the larger of that sum and the raw 0.4 arcsec sum centred on the brightest pixel within 6 px.

## Limits
- Of the 24 prism exposures of program 1062 that exist only as Level 1, the last three before each F158 exposure of T03 were measured; the earlier ones (three or more exposures before) were not. A latent from those would have faded by at least another factor 0.19 per exposure.
- Two detection exposures follow their listed predecessor by more than 1.5 min (67.5 min and 26.9 min, end to start), so an unlisted exposure in between cannot be excluded from here.
- The aperture-ratio part of the footprint test does not separate the two control latent images from stars (chi-square 1.3 and 0.6 against stars, 1.2 and 3.4 against a latent image); their brightest-pixel shares (0.14 and 0.24) do lie below those of stars. The footprint is supporting evidence only; the outcome rests on the predecessor images.
- The latent fraction (1.2e-4, range 0.7e-4 to 2.4e-4, of the star's raw 0.4 arcsec sum, and 0.19 of that one exposure later) was measured in program 1084 at gaps of 5.7 min between exposures. It was not re-measured in other programs, other filters or other gaps.
- The time-ordered list holds only exposures that have Level 2 products in the public bucket (17035 exposures in 6670 visits; the bucket holds no Level 1 files). An exposure that exists only as Level 1 at MAST, or was not released, cannot be placed in the sequence; this matters only where the gap between the end of the listed predecessor and the start of the detection exposure is longer than about 1.5 min.
- Dispersed (grism, prism) and dark predecessors have no flux scale; their pixels were measured in DN/s, and saturated pixels were counted.
- Only the detector rows within 25 px of the object's pixel were read in each predecessor image.
