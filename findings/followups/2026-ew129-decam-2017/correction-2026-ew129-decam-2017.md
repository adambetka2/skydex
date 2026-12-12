---
parent: 2026-ew129-decam-2017
id: correction-2026-ew129-decam-2017
title: "2026 EW129 errata: 2017 distance, orbit frame, and a probable fourth night"
kind: correction
author: Sam Shapley (@samshapley)
date: 2026-12-12
summary: "An independent review confirms 2026 EW129 in March 2017 DECam frames: the Rubin-only orbit predicted the 2017 track to 1.1σ. Errata: the 2017 distance is 39.2 AU, not 39.3; the elements are barycentric, which we did not say; February 2017 shows a probable fourth night."
evidence:
  - label: "Reproduced"
    value: "The Rubin-only orbit (25 MPC observations) predicts March 2017 to a 66\" × 4.6\" (1σ) ellipse; the DECam track is 1.1σ from its centre, at the predicted rate (to 0.04\"/h). In independently processed frames the object is in 15 of 15 exposures (S/N 3-8 each); motion stacks give S/N 8.9, 5.4 and 13.2"
  - label: "Distance"
    value: "Heliocentric distance in March 2017 is 39.18 AU; the 39.3 AU in our text is the 2026 value"
  - label: "Elements"
    value: "Our a 40.47 AU, e 0.034, i 26.49° are barycentric elements, which we did not say. They hold at every epoch from 2017 to 2026 (independent review: a 40.485 ± 0.013 AU, e 0.0342 ± 0.0003, i 26.492°)"
  - label: "February"
    value: "We wrote that 2017-02-12 'did not show the object'. The frames are UT 2017-02-13 (MJD 57797); a forced stack of the 5 with the object on the chip shows a 4.7σ source 0.3\" from the prediction (6.5σ formal in the independent review's stack). A probable, unconfirmed fourth night"
---

## Findings
- **What stands.** 2026 EW129 is in the March 2017 DECam images on three nights, and one orbit fits the Rubin and DECam data to their noise. The arc grows from 90 days to 9.2 years, or about 9.3 if the February night holds. The strongest evidence is that the Rubin-only orbit predicted both the 2017 position and its rate. Our 0 of 24 synthetic test only bounds the chance rate at about 4%.
- **Errata.**
  - The 2017 distance is 39.2 AU, not 39.3 (twice in our text).
  - The elements are barycentric, which we did not say.
  - February 2017 was not recovered by our blind search, but a forced stack shows a probable detection.
  - We wrote "118 exposures" without saying which. The archive holds about 150 distinct i-band exposures of this field on the three nights.
- **Not yet done.** The arc extension is not in any public record: nothing has been reported to the MPC. The positions in our table are three per night, generated from a stack position and a rate, not individual measurements. A per-exposure ADES report is next.
