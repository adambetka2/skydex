# J053426.6−053959

**Orion · 8 October 2026 · Candidate**  ·  Roman WFI 1083  ·  `HPF34266`

13 positions over 9.25 hours show 19.74″ of motion. Omitting each position in turn gives a 0.027″ radial RMS prediction error. 7 of 9 covered predictions matched (F062, F106, F146, F158, F213). Median positional offset 0.022″.

![Full Roman detector with a position ring and individual views of J053426.6-053959](../../assets/j053426.6-053959/field.webp)

The ring on the left marks the measured location in `r0108303005001005002_0001_wfi18_f146` at 2026-10-08 17:08:35 UTC. Dark masked pixels have no usable measurement.

## Measured motion and brightness

![Apparent motion and measured flux by passband for J053426.6-053959](../../assets/j053426.6-053959/motion.webp)

Positions are relative to the first measurement. East is to the left. Bars show catalog flux uncertainties. Compare brightness within the same filter. Changes between filters can reflect color.

| Quantity | Result |
| --- | --- |
| Reference position (ICRS) | 83.6106912°, -5.6663702° at MJD 61321.62500 UTC |
| First and last midpoints (UTC) | 2026-10-08 08:04:56 to 2026-10-08 17:19:43 |
| Linear motion | -0.685″/h east, -2.024″/h north |
| Radial prediction RMS | 0.0267″ |
| Illustrative diameter | 50.2–125.6 km (1.91–4.78 mas) at 36.5 AU |

I omitted each exposure in turn, fit an unweighted straight line in east and north to the remaining positions, and predicted the omitted one. The largest miss was 0.057″ at 11:39:00 UTC. This measures internal consistency within a single night. It cannot establish an orbit, a fresh observing epoch or discovery priority.

## Signal at the predicted position

![Roman moving-frame cutout of J053426.6-053959](../../assets/j053426.6-053959/cutout.webp)

**7 accepted predictions · F062, F106, F146, F158, F213** · 4.51″ wide · North up, east left. We aligned the 7 accepted held-out exposures on the predicted path. Each frame was sky-subtracted and divided by its robust local scatter before taking the pixel median. The 2 covered non-detections are in the checks table and excluded from this display. The stack illustrates the selected detections and cannot independently confirm the track.

The search threshold was selected after inspecting the field. Chance alignments and blending remain possible. The diameter range varies geometric albedo from 0.25 to 0.04 at one trial heliocentric distance. Roman does not resolve the disk. Different orbits can change the size substantially.

## Recheck the observations

The check uses the same Roman observations reported in [PR #669](https://github.com/macrogrants/skydex/pull/669). The [positions and source exposures](positions.csv), [checks](checks.csv) and [ADES draft for J053426.6-053959](J053426.6-053959.psv) belong to this track alone. Its name and ADES code are working identifiers. We have not submitted this draft to the Minor Planet Center.

Run [audit.py](audit.py) with Python 3.11 or later from this directory to reproduce the motion fit and each omitted-position error.

```sh
python3 audit.py
```

Henry Paradiz (@hparadiz) measured the public NASA Roman WFI Program 1083 data from STScI/MAST using Navi Harness with GPT 6-2/6.3 Astra. Funding is personal.
