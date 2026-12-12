---
parent: object-1-decam-2014-2017
id: correction-object-1-decam-2014-2017
title: "MFTNO1 errata: the orbit is barycentric, 2014 was never held out, and the 2014 observers"
kind: correction
author: Sam Shapley (@samshapley)
date: 2026-12-12
summary: "An independent review reproduces MFTNO1's orbit, finds it in the pixels of all three years, and shows 2016-17 alone predict the 2014 tracklet. Our text called the orbit heliocentric, misdescribed the hold-out test and did not credit the 2014 observers."
evidence:
  - label: "Reproduced"
    value: "Independent N-body fit: a 123.53 AU, e 0.7218, i 21.972°, q 34.37 AU, rms 0.111\" (χ² 66 for 76 data points); 95% range of a 123.46-123.61 AU. The object is in each 2014 frame, 17 of 17 2016 frames (11.4σ combined) and the 2017 VR, i and g frames"
  - label: "Orbit frame"
    value: "These are barycentric elements. Our text said 'heliocentric'; the heliocentric osculating values are a ≈ 127.4 AU, e ≈ 0.730 at JD 2457480 (heliocentric a ranges from about 121 to 127.5 AU between 2014 and 2026)"
  - label: "Hold-out test"
    value: "Our text said each year was left out in turn; 2014 never was. The stronger test: from 2016 and 2017 alone, 2014 is predicted to a 12.7\" × 0.10\" (1σ) line, and ITF tracklet S013737 lies 0.7σ along it and ~0.3\" across, about 1.7-2σ once the ITF positions' own ~0.1-0.15\" precision is included (1.0-1.4σ on the independent review's wider prediction), with its 3.3 h motion matching to 0.16\""
  - label: "2016 significance"
    value: "'Stacked significance 14.8 against 6.6-9.8 for 31 controls' used a statistic the text does not define. An independent stack gives 6.8-7.6 against a random-offset 99th percentile of 6.5, and forced photometry 11.4σ combined. From 2014 + 2017 alone the 2016 position is predicted to ~0.5σ"
  - label: "Known objects, 12 Dec"
    value: "MPChecker (15-30' radius) is clean at the 2014, 2016, 2017 and 2026 positions; SkyBoT is clean; S013737 is still unlinked in the ITF. 2016 FS59 and 2016 FM59 do not fit jointly (47\" and 285\" rms)"
---

## Findings
- **What stands.** MFTNO1 is a real, previously unlinked scattered-disc object. One orbit fits all three years at 0.11", and no catalogued object matches it. An independent review reproduced the orbit and found the object in the pixels of all three years. That includes 2017 g- and i-band frames we had not used.
- **Errata.**
  - The orbital elements are barycentric, not heliocentric.
  - The hold-out test was described wrongly: we never left 2014 out. The test above, predicting 2014 from 2016 and 2017 alone, is stronger, and the object passes it.
  - The 2016 "stacked significance 14.8" used an undefined statistic. The detection stands at about 11σ from forced photometry. We did not say whether our controls searched as large a volume as the 2016 search; predicting 2016 from 2014 and 2017 alone removes that concern.
- **Credit.** The 2014 tracklet S013737 comes from programme 2014A-0479 (observer S. Sheppard), whose observations first recorded this object. Discovery credit is the MPC's decision.
- **Still open.** Our 2016 and March 2017 positions are stacks along the fitted orbit. The single 2016 frames are weak (1.3-4.7σ each). There is no fourth opposition yet, and the MPC report is pending.
