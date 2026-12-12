---
parent: roman-m13-periodic-variable-candidates
id: tier-b-latent-image-check
title: "The six tier B signals are not latent images of saturated stars"
kind: follow-up
author: "@pmcao, Anna Cao, Alex Cao"
date: 2026-12-12
summary: "Latent (persistence) test: no saturated or bright star within 6.6 arcsec of any tier B star, no saturated pixel within reach in the cutouts; the one star that is itself saturated shows eclipses, which a latent cannot make."
evidence:
- label: Why
  value: "a star that saturates a pixel leaves a latent image there in the next exposure (about 1.2e-4 of its flux, 0.19 of that one exposure later); in a dithered sequence it can land on another star (project note of 2026-12-12)"
- label: Sequences
  value: "2026-10-02 is dithered: steps of 1.2 pix (median) and at most 4.4 pix between consecutive exposures; 2026-11-04/05 is a stare (steps under 0.14 pix)"
- label: Reach of a latent
  value: "9.9 to 10.0 pix on the dithered date, 5.7 pix on the stare: largest two-exposure displacement, plus the 0.4 arcsec aperture, plus 2 pix"
- label: Saturated or bright (AB < 18) catalogued stars within 60 pix
  value: "none for all six stars"
- label: Saturated pixels within reach in the cached cutouts
  value: "none for five stars (240 to 275 exposures each); M13-R279888 (F146 16.66) is itself saturated"
- label: M13-R279888, own latent
  value: "at most 227 nJy against a semi-amplitude of 64988 nJy (0.3 percent); and a latent adds light, while this star's signal is an eclipse"
- label: Outcome
  value: "a latent image is excluded for all six tier B stars"
reproduce:
  command: null
  files:
  - path: findings/followups/roman-m13-periodic-variable-candidates/code/tier-b-latent-image-check/latent_tier_b.csv
    label: 'Per star: steps, reach, nearest bright star, saturated pixels, bounds and verdict'
  - path: findings/followups/roman-m13-periodic-variable-candidates/code/tier-b-latent-image-check/latent.py
    label: The test (geometry, catalogue bound, pixel check, sequence start)
  data_inputs: "Light-curve matrices and cached image cutouts of the M13 search (Roman program 1055, public bucket); no new download"
---

## Findings
- **None of the six tier B signals can be a latent image.** The test asks whether a saturated star sat, one or two exposures earlier, on the detector pixels that the target occupies. On the dithered date the telescope steps by 1.2 pixels (median, at most 4.4) between exposures, so a latent can reach a star's 0.4 arcsec aperture only from a saturated star within about 10 pixels (1.1 arcsec). No catalogued star that is saturated or brighter than AB 18 lies within 60 pixels (6.6 arcsec) of any of the six.
- **The pixels agree.** In the cutouts cached by the vetting (240 to 275 exposures per star, 25 x 25 pixels) no pixel within reach is saturated, except under M13-R279888, which is itself saturated (F146 16.66). Its own latent is at most 227 nJy, 0.3 percent of the semi-amplitude of its signal (64988 nJy), and has the wrong sign for an eclipse.
- **Two of the six were observed in the stare** (M13-R344388, M13-R370521): the pointing does not move, so another star's latent cannot fall on them at all.
- **None of the signals is tied to the start of a sequence.** The periodic signals run through the whole date; there is no gap longer than three cadences on either date.

| Star | Detector, date | F146 | Largest two-exposure step (pix) | Reach of a latent (pix) | Saturated or bright star within 60 pix | Saturated pixel in the cutouts | Upper bound of latent flux (nJy) | 10 percent of the signal's semi-amplitude (nJy) | Outcome |
|---|---|---|---|---|---|---|---|---|---|
| M13-R200756 | wfi07, 2026-10-02 | 21.40 | 3.89 | 9.9 | none | none | 0.0 | 8.4 | excluded |
| M13-R206548 | wfi08, 2026-10-02 | 18.61 | 3.92 | 9.9 | none | none | 0.0 | 1488.3 | excluded |
| M13-R344388 | wfi09, 2026-11-04/05 | 22.79 | 0.05 | 5.7 | none | none | 0.0 | 15.6 | excluded |
| M13-R370521 | wfi14, 2026-11-04/05 | 20.96 | 0.14 | 5.7 | none | none | 3.3 | 43.6 | excluded |
| M13-R279888 | wfi15, 2026-10-02 | 16.66 | 3.90 | 10.0 | none | the star itself (0.0 pix) | 226.7 | 6498.8 | excluded by amount |
| M13-R299428 | wfi18, 2026-10-02 | 19.17 | 3.91 | 10.0 | none | none | 0.0 | 126.6 | excluded |

## Limits
- The latent fractions are those measured elsewhere in this project (Roman program 1084) and were not re-measured in program 1055.
- The cutout cache of these stars holds no data-quality flags; a pixel was also taken as saturated above 4 x 10^4 nJy, which is where unflagged pixels end on a detector strip of the same data (99.99th percentile 4.3 x 10^4 nJy). The catalogue's own saturation flags were used for the star list.
- On the dithered date the cache holds every third exposure, so the flux that sat on the target's pixels one and two exposures earlier could not be read directly there; the catalogue and the saturated-pixel search carry the test.
- Tiers A and C repeat at the same position on both dates, one dithered and one not, with the same period; they were not run through this test.
