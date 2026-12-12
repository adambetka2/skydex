# J053507.8−061244

**Orion · 8 October 2026 · Candidate**  ·  Roman WFI 1083  ·  `HPF35078`

11 positions over 9.06 hours show 10.19″ of motion. Omitting each position in turn gives a 0.026″ radial RMS prediction error. 5 of 9 covered predictions matched (F062, F106, F146). Median positional offset 0.017″.

![Full Roman detector with a position ring and individual views of J053507.8-061244](../../assets/j053507.8-061244/field.webp)

The ring on the left marks the measured location in `r0108303005001005008_0003_wfi03_f146` at 2026-10-08 19:01:16 UTC. Dark masked pixels have no usable measurement.

## Measured motion and brightness

![Apparent motion and measured flux by passband for J053507.8-061244](../../assets/j053507.8-061244/motion.webp)

Positions are relative to the first measurement. East is to the left. Bars show catalog flux uncertainties. Compare brightness within the same filter. Changes between filters can reflect color.

| Quantity | Result |
| --- | --- |
| Reference position (ICRS) | 83.7825401°, -6.2122602° at MJD 61321.62500 UTC |
| First and last midpoints (UTC) | 2026-10-08 09:57:36 to 2026-10-08 19:01:16 |
| Linear motion | -0.603″/h east, -0.952″/h north |
| Radial prediction RMS | 0.0257″ |
| Illustrative diameter | 94.0–235.0 km (2.04–5.09 mas) at 64.0 AU |

I omitted each exposure in turn, fit an unweighted straight line in east and north to the remaining positions, and predicted the omitted one. The largest miss was 0.048″ at 09:57:36 UTC. This measures internal consistency within a single night. It cannot establish an orbit, a fresh observing epoch or discovery priority.

## Signal at the predicted position

![Roman moving-frame cutout of J053507.8-061244](../../assets/j053507.8-061244/cutout.webp)

**5 accepted predictions · F062, F106, F146** · 4.51″ wide · North up, east left. We aligned the 5 accepted held-out exposures on the predicted path. Each frame was sky-subtracted and divided by its robust local scatter before taking the pixel median. The 4 covered non-detections are in the checks table and excluded from this display. The stack illustrates the selected detections and cannot independently confirm the track.

The search threshold was selected after inspecting the field. Chance alignments and blending remain possible. The diameter range varies geometric albedo from 0.25 to 0.04 at one trial heliocentric distance. Roman does not resolve the disk. Different orbits can change the size substantially.

## Recheck the observations

The check uses the same Roman observations reported in [PR #669](https://github.com/macrogrants/skydex/pull/669). The [positions and source exposures](positions.csv), [checks](checks.csv) and [ADES draft for J053507.8-061244](J053507.8-061244.psv) belong to this track alone. Its name and ADES code are working identifiers. We have not submitted this draft to the Minor Planet Center.

Run [audit.py](audit.py) with Python 3.11 or later from this directory to reproduce the motion fit and each omitted-position error.

```sh
python3 audit.py
```

Henry Paradiz (@hparadiz) measured the public NASA Roman WFI Program 1083 data from STScI/MAST using Navi Harness with GPT 6-2/6.3 Astra. Funding is personal.
