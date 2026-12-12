---
parent: roman-j052226-692032-hour-long-brightening
id: second-search-moving-object-test
title: "A second search recovers the event; its frozen moving-object test rejects it, and the cause is image registration"
kind: follow-up
author: "@pmcao, Anna Cao, Alex Cao"
date: 2026-12-12
summary: "A second short-event search recovered this event blind (S/N 31). Its moving-object test, frozen before unblinding, REJECTED it (half shift 0.78 pix); a neighbour shows the same frame offset and the catalogue centroid stays put. Amended after unblinding, it passes."
evidence:
- label: Recovery by a second search
  value: "selection frozen 2026-12-12T04:01:52Z (the M13 short-event cuts, unchanged) on the same catalogue light curves; event named as positive control before unblinding; recovered at trigger S/N 31.2, width at half maximum 0.875 h, peak 11.7 percent"
- label: Moving-object test as frozen (V6)
  value: "FAILED. Difference-image centroid moves 0.783 pix (0.086 arcsec) between the first and second half of the 27 in-event exposures, above every value in the test's null distribution (100th percentile; frozen limit 97.5th). The shift-and-stack part passed (best track holds 0.13 of the event flux; limit 0.3)"
- label: Same frame offset on a neighbour
  value: "between the halves the target's whole image moves by dx +0.121 +- 0.005 pix against its references; star 34397, 8.1 pix away with no event, moves by dx +0.116 +- 0.003. Times the star-to-event flux ratio (8.6) this offset predicts a 1.0 pix difference-centroid shift; 0.77 pix is measured in x"
- label: Catalogue centroid (no reference frames)
  value: "moves +0.005 +- 0.006 pix (x) and +0.009 +- 0.008 pix (y) between the halves; light moving fast enough to cause the measured half shift would move it by 0.075 pix"
- label: Frozen test on stationary injected events
  value: "1,375 events injected into the images (wfi08 and wfi11, both dates), which do not move: the half-shift part failed for 15 (1.1 percent); for the 162 whose peak adds less than 0.15 of the star's flux it failed for 8 (4.9 percent), and 5 of the 162 shifted by 0.78 pix or more"
- label: Amended test (2026-12-12T05:11Z, after unblinding)
  value: "a survivor failing only the half-shift part is retested with the catalogue centroid; this event passes. Verdict by the rules as frozen: rejected (V6). Verdict with the amendment: candidate"
- label: Other vetting tests of the second search
  value: "passed: catalogue centroid (V1), neighbours (V2), data-quality flags (V3), difference-image flux (V4), on the star (V4b), not a fixed detector pixel (V7), latent image of a saturated star (V10: none within the 11.1 pix reach)"
- label: Effect on the entry
  value: "the entry's statement that a moving object is excluded rests on its own centroid test (0.018 +- 0.019 arcsec); this note agrees with it on the catalogue centroid and does not change the claim, but a pre-registered moving-object test failed and the pass depends on an amendment made after seeing the result"
images:
  cutouts:
  - src: findings/followups/roman-j052226-692032-hour-long-brightening/assets/second-search-moving-object-test/halfshift_wfi04_d1_46793.png
    label: "Mean difference image of the first and second half of the event, their difference (target at the cross; the dipole 8 pix to the right is star 34397, which has no event), and the per-exposure difference centroid against exposure and pointing offset"
reproduce:
  command: null
  files:
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/vetting_wfi04_d1_46793.csv
    label: All vetting results of the second search for this star, with the verdict by the frozen and by the amended rules
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/halfshift_wfi04_d1_46793.txt
    label: Half-shift diagnostic (apertures, odd/even split, control windows, catalogue centroid, neighbour registration)
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/v6_stationary_injections.txt
    label: Frozen V6 applied to 1,375 stationary events injected into the images, by date and by peak excess
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/positive_control_46793.txt
    label: Positive-control record of the second search
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/cuts_lmcshort.json
    label: Rules of the second search, frozen 2026-12-12T04:01:52Z, with the dated amendments (V6_amendment) and what had been seen before each
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/07_vet.py
    label: Pixel vetting V1 to V7 (V6a half shift, V6b shift-and-stack)
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/07b_halfshift_diag.py
    label: Half-shift diagnostic and figure
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/07c_v6_check.py
    label: Amended V6 test with the catalogue centroid
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/lcsearch.py
    label: Light-curve loading and event model (module)
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/pixlib.py
    label: Cutouts from the public L2 images (module)
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/imginj.py
    label: Point-spread function and image helpers (module)
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/strip.py
    label: Detector-strip reader (module)
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/common.py
    label: Paths and bucket access (module)
  - path: findings/followups/roman-j052226-692032-hour-long-brightening/code/second-search-moving-object-test/calcut.py
    label: Calibrated-image block reader (module)
  data_inputs: "Roman program 1018 date 2026-11-29/30, detector wfi04: the per-exposure catalogue light curves built by the first LMC search (same input as the parent entry, so the recovery is not an independent detection) and 221 cutouts from the public L2 calibrated images"
---

## Findings
- **A second search recovered the event.** A short-event search of the whole Roman LMC series, using the selection frozen for the M13 search without change, picked this star up at trigger S/N 31.2 (width at half maximum 0.875 h, peak 11.7 percent). The star had been named as the positive control before any real light curve was evaluated. The search reads the same catalogue light curves as the parent entry, so this checks the selection, not the data.
- **Its moving-object test, as frozen, rejected the event.** The test compares the centroid of the mean difference image in the first and the second half of the event. Here it moves by 0.78 pixel (0.086 arcsec), more than in any window of the test's null distribution. With smaller apertures the shift is 0.66 pixel (radius 2 pix) and with larger ones 0.56 pixel (radius 6 pix). Odd against even exposures give 0.15 pixel.
- **The shift comes from how the frames line up with their references, not from moving light.** The difference images subtract reference frames matched in sub-pixel phase, and those match only within about 0.15 pixel. Between the two halves of the event the target's whole image is displaced by +0.121 +- 0.005 pixel in x against its references. A star 8.1 pixels away, 1.6 times brighter and with no event, is displaced by +0.116 +- 0.003 pixel. Because the event adds only one part in 8.6 to the star's light, such an offset moves the centroid of the positive difference by about 8.6 times as much: 1.0 pixel predicted in x, 0.77 pixel measured. The figure shows the same dipole at the target and at the neighbour in "second minus first half".
- **The catalogue centroid, which uses no reference frame, does not move.** Between the halves it moves by +0.005 +- 0.006 pixel in x and +0.009 +- 0.008 pixel in y. Light that moved fast enough to produce the measured half shift would have moved it by 0.075 pixel.
- **With the amended test the event passes.** The amendment (2026-12-12T05:11Z) retests a survivor that fails only the half-shift part with the catalogue centroid. It was written after unblinding and after this star had failed, so it is not a pre-registered result. The search's candidate table keeps both verdicts: rejected by the rules as frozen, candidate with the amendment.
- **All other tests of the second search pass**, including the latent-image test: no saturated or bright star and no saturated pixel lies within the 11.1-pixel reach of a latent in the event window.
- **The claim of the entry stands**, because its own centroid test (extra light within 0.018 +- 0.019 arcsec of the star) is the same kind of measurement as the catalogue centroid here. Readers should know that an independent moving-object test, fixed in advance, failed. The event passes only by a diagnosis made after the fact.

## Limits
- The frame offset rests on one neighbour: the diagnostic uses every catalogued star 4 to 10 pixels away that is at least half as bright as the target, and only one qualifies. In y the target and the neighbour differ by 0.039 +- 0.006 pixel. This difference is not seen in the catalogue centroid (+0.009 +- 0.008), so the residual registration error in y is not understood.
- In nine control windows outside the event, with the event's mean difference image added, the half shift was at most 0.47 pixel (median 0.14). The event window has a larger frame offset than any of those windows. The diagnosis explains the size of the shift but not why this window is the worst.
- The frozen test also rejects stationary events. 1,375 events were injected into the images and vetted in the same way (detectors wfi08 and wfi11, 300 rows each, both dates); they do not move. The half-shift part failed for 15 of them (1.1 percent). Among the 162 whose peak adds less than 0.15 of the star's flux (this event adds 0.11), it failed for 8 (4.9 percent), and 5 of the 162 shifted by 0.78 pixel or more. The whole frozen test, with its shift-and-stack part, rejected 67 of the 1,375 (4.9 percent). A failure of this test on a faint excess is therefore not rare for light that does not move, but it is not proof that this event's light stayed still.
- The recovery is not an independent detection. It uses the same catalogue light curves as the parent entry, and a different selection.

## Reproduce
The scripts run inside the code tree of the second search (`code/lmcshort/`), reading the light-curve matrices of the first LMC search and the public L2 images. They are attached as modules so they can be read; `07_vet.py` makes the cutouts and runs V1 to V7, `07b_halfshift_diag.py --list <vet list> --row <k>` writes the diagnostic and figure, `07c_v6_check.py` applies the amendment.
