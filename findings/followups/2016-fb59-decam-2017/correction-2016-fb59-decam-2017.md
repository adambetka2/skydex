---
parent: 2016-fb59-decam-2017
id: correction-2016-fb59-decam-2017
title: "2016 FB59 errata: the February 2017 'miss' is a detection, and April 2017 confirms the link"
kind: correction
author: Sam Shapley (@samshapley)
date: 2026-12-12
summary: "An independent review finds 2016 FB59 on all three March 2017 nights, and also on 13 Feb and 5 Apr 2017, frames we called a miss or did not use. One orbit fits all of them. The identification is stronger than our narrow chance test suggested."
evidence:
  - label: "Reproduced"
    value: "Template-subtracted shift-and-stack, UT 2017-03-20/21/22: S/N 32, 14 and 25, each night's halves detecting it independently; reversed-motion stacks 1.5-2.7. Joint barycentric orbit from 2016 + March 2017 only: a 56.47 AU (uncertain by about ± 3 AU), e 0.331, i 18.19°, rms 0.109\" (2017) / 0.467\" (2016). Adding 13 Feb and 5 Apr gives a ≈ 59.0 ± 0.7 AU, e ≈ 0.38 (independent review's positions)"
  - label: "February"
    value: "We wrote that 2017-02-12 showed no signal where ~4σ was expected. On UT 2017-02-13 a source of the right brightness (i ≈ 23.7) and rate sits 3.2\" from our 2016-anchored track at S/N 7.7, both halves agreeing; ~8-9σ was expected. The 3\" offset is the orbit's uncertainty, not a miss"
  - label: "April"
    value: "2017-04-05 (20 VR + 9 g + 9 i × 180 s, same programme, not used in our finding): the object is 0.3\" from the predicted place; the moving stack (S/N 36) beats the static one (S/N 16), and its position agrees in all three filters"
  - label: "Chance"
    value: "Our 0 of 22 synthetic test was underpowered: 1.05% of 13,177 synthetic TNOs at the same spot pass our limits. The decisive test: the 2017-only orbit (51-day arc) predicts March 2016 to 38\" × 1.75\" (1σ), and 2016 FB59 lies 0.3\" across it"
---

## Findings
- **What changes.** Our text said the identification "rests on a narrow chance test" and that a February 2017 miss was unexplained. Both understate the case. The object is detected in February, 3" from where the 2016-anchored orbit put it, and on 5 April 2017. One orbit fits the 2016 positions and stack positions from all five 2017 nights: in the independent review's fit, the 2017 rms is 0.14"; the largest residuals (0.27" and 0.21") are on our two March 21 stack positions, and February and April fit to 0.09" or better. Confidence in the identification is high.
- **Smaller fixes.**
  - "Within 0.06° of the 2016 orbit" holds for the MPC orbit (0.043°); JPL's orbit gives 0.26°.
  - The 0.11" rms for the March 2017 nights comes from stack positions moved along one rate, so it has few degrees of freedom.
- **Still open.** The 2017 positions are stack centroids, not per-exposure astrometry tied to Gaia. Within each 2016 night the three MPC positions are near-duplicates, which explains the 0.47" rms. Nothing has been reported to the MPC yet; a per-exposure ADES report including 13 Feb and 5 Apr is next.
