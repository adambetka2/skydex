---
parent: roman-commissioning-tde-search-null
id: correction-single-pixel-artefacts
title: "Correction: two objects above threshold are single-pixel detector artefacts"
kind: correction
author: "@pmcao, Anna Cao, Alex Cao"
date: 2026-12-12
summary: "Two objects above threshold are detector artefacts, not what the entry says: hltds1062_37065 (listed as an off-nuclear supernova candidate) and pfac1084_104260 (listed as a compact object). One pixel carries 0.95 or more of the change. Counts change; the null result does not."
images:
  figure: findings/followups/roman-commissioning-tde-search-null/assets/correction-single-pixel-artefacts/pixel_frames.webp
  figure_caption: "Difference frames in detector pixels (11 x 11 pixels, later date minus earlier date), one panel per detector position. Rows 6 and 7 are the two corrected objects: the change is one pixel on the date with a single detector position. Rows 1-5, for comparison, are real changes."
evidence:
  - label: "hltds1062_37065"
    value: "entry: off-nuclear transient (supernova candidate); now: detector artefact, one pixel carries 0.98 of the change (a star: at most 0.49); detector positions on the two dates: 2 and 1"
  - label: "pfac1084_104260"
    value: "entry: compact object; now: detector artefact, one pixel carries 0.97 of the change (a star: at most 0.39); detector positions on the two dates: 3 and 1"
  - label: Counts in the entry
    value: "off-centre transients (supernova candidates) 6 -> 5; artefacts among the 61 galaxies 4 -> 5; single-pixel events among the 39 compact objects 17 -> 18"
  - label: Unchanged
    value: "no candidate; the galaxy count, the efficiency and the expected number of detections"
reproduce:
  command: null
  files:
    - path: findings/followups/roman-commissioning-tde-search-null/code/correction-single-pixel-artefacts/correction_objects.csv
      label: "The two objects: tests and verdicts"
    - path: findings/followups/roman-commissioning-tde-search-null/code/correction-single-pixel-artefacts/correction_frames.csv
      label: "Their difference frames, pixel by pixel shares"
---
## Findings
- **Two classifications of the entry change (no candidate is gained or lost).** *hltds1062_37065* (RA 58.72628, Dec -49.79227), listed in the entry as "off-nuclear transient (supernova candidate)", is a detector artefact: 0.98 of the F062 change (158 nJy in a 0.2-arcsec aperture, S/N 18) sits in one detector pixel, (741,3944) of detector 18, on 2026-10-11, the only detector position of that date; that pixel is high in each of the 2 exposures of the date (188, 121 nJy); the F129 exposures of the same date, which cover the same detector pixel, show 20 nJy there (S/N 2.2). *pfac1084_104260* (RA 264.24012, Dec +73.01675), listed in the entry as "compact object", is a detector artefact: 0.95 of the F129 change (286 nJy in a 0.2-arcsec aperture, S/N 31) sits in one detector pixel, (1280,2546) of detector 1, on 2026-11-06, the only detector position of that date; that pixel is high in each of the 3 exposures of the date (272, 273, 270 nJy).
  A star puts at most 0.49 (F062) and 0.39 (F129) of that sum into one pixel (99th percentile of 581 and 620 star stamps). A signal confined to one pixel cannot have passed through the telescope. The entry's counts become: off-centre transients (supernova candidates) 6 -> 5 and artefacts 4 -> 5 among the 61 galaxies; single-pixel events 17 -> 18 among the 39 compact objects. Neither object was a candidate or one of the closest objects described in the entry.
- **How it was missed.** The entry tested the footprint with the ratio of the change in 0.2 and 0.4 arcsec apertures, with an upper limit of 1.30 set before the search. hltds1062_37065 has a ratio of 1.25, under that limit, although a point source gives at most 0.88; the brightest-pixel share was not looked at for galaxies. The brightest-pixel test is now being applied to every object above threshold; its results will be reported in a later follow-up to the same entry.
- **What does not change.** Neither object was a candidate, a closest object or part of the expected-number calculation. The statement of the entry (no tidal disruption event candidate; one open nuclear transient) stands.
