# J053705.0−060827

**Orion · 8 October 2026 · Candidate**  ·  Roman WFI 1083  ·  `HPF37050`

11 positions over 8.97 hours show 11.67″ of motion. Omitting each position in turn gives a 0.022″ radial RMS prediction error. 6 of 9 covered predictions matched (F062, F106, F146, F158). Median positional offset 0.024″.

![Full Roman detector with a position ring and individual views of J053705.0-060827](../../assets/j053705.0-060827/field.webp)

The ring on the left marks the measured location in `r0108303005001005008_0002_wfi16_f146` at 2026-10-08 18:55:44 UTC. Dark masked pixels have no usable measurement.

## Measured motion and brightness

![Apparent motion and measured flux by passband for J053705.0-060827](../../assets/j053705.0-060827/motion.webp)

Positions are relative to the first measurement. East is to the left. Bars show catalog flux uncertainties. Compare brightness within the same filter. Changes between filters can reflect color.

| Quantity | Result |
| --- | --- |
| Reference position (ICRS) | 84.2708231°, -6.1409412° at MJD 61321.62500 UTC |
| First and last midpoints (UTC) | 2026-10-08 09:57:36 to 2026-10-08 18:55:44 |
| Linear motion | -0.758″/h east, -1.057″/h north |
| Radial prediction RMS | 0.0223″ |
| Illustrative diameter | 49.2–123.1 km (1.31–3.27 mas) at 52.3 AU |

I omitted each exposure in turn, fit an unweighted straight line in east and north to the remaining positions, and predicted the omitted one. The largest miss was 0.038″ at 18:55:44 UTC. This measures internal consistency within a single night. It cannot establish an orbit, a fresh observing epoch or discovery priority.

## Signal at the predicted position

![Roman moving-frame cutout of J053705.0-060827](../../assets/j053705.0-060827/cutout.webp)

**6 accepted predictions · F062, F106, F146, F158** · 4.51″ wide · North up, east left. We aligned the 6 accepted held-out exposures on the predicted path. Each frame was sky-subtracted and divided by its robust local scatter before taking the pixel median. The 3 covered non-detections are in the checks table and excluded from this display. The stack illustrates the selected detections and cannot independently confirm the track.

The search threshold was selected after inspecting the field. Chance alignments and blending remain possible. The diameter range varies geometric albedo from 0.25 to 0.04 at one trial heliocentric distance. Roman does not resolve the disk. Different orbits can change the size substantially.

## Recheck the observations

The check uses the same Roman observations reported in [PR #669](https://github.com/macrogrants/skydex/pull/669). The [positions and source exposures](positions.csv), [checks](checks.csv) and [ADES draft for J053705.0-060827](J053705.0-060827.psv) belong to this track alone. Its name and ADES code are working identifiers. We have not submitted this draft to the Minor Planet Center.

Run [audit.py](audit.py) with Python 3.11 or later from this directory to reproduce the motion fit and each omitted-position error.

```sh
python3 audit.py
```

Henry Paradiz (@hparadiz) measured the public NASA Roman WFI Program 1083 data from STScI/MAST using Navi Harness with GPT 6-2/6.3 Astra. Funding is personal.
