# J053827.8−051741

**Orion · 8 October 2026 · Tentative**  ·  Roman WFI 1083  ·  `HPF38278`

7 positions over 7.28 hours show 15.44″ of motion. Omitting each position in turn gives a 0.032″ radial RMS prediction error. 3 of 8 covered predictions matched (F062, F106). Median positional offset 0.048″.

![Full Roman detector with a position ring and individual views of J053827.8-051741](../../assets/j053827.8-051741/field.webp)

The ring on the left marks the measured location in `r0108303005001005005_0001_wfi14_f146` at 2026-10-08 17:59:24 UTC. Dark masked pixels have no usable measurement.

## Measured motion and brightness

![Apparent motion and measured flux by passband for J053827.8-051741](../../assets/j053827.8-051741/motion.webp)

Positions are relative to the first measurement. East is to the left. Bars show catalog flux uncertainties. Compare brightness within the same filter. Changes between filters can reflect color.

| Quantity | Result |
| --- | --- |
| Reference position (ICRS) | 84.6158707°, -5.2946523° at MJD 61321.62500 UTC |
| First and last midpoints (UTC) | 2026-10-08 10:48:07 to 2026-10-08 18:04:56 |
| Linear motion | -0.733″/h east, -1.992″/h north |
| Radial prediction RMS | 0.0324″ |
| Illustrative diameter | 20.2–50.6 km (0.76–1.89 mas) at 37.2 AU |

I omitted each exposure in turn, fit an unweighted straight line in east and north to the remaining positions, and predicted the omitted one. The largest miss was 0.046″ at 13:33:54 UTC. This measures internal consistency within a single night. It cannot establish an orbit, a fresh observing epoch or discovery priority.

## Signal at the predicted position

![Roman moving-frame cutout of J053827.8-051741](../../assets/j053827.8-051741/cutout.webp)

**3 accepted predictions · F062, F106** · 4.51″ wide · North up, east left. We aligned the 3 accepted held-out exposures on the predicted path. Each frame was sky-subtracted and divided by its robust local scatter before taking the pixel median. The 5 covered non-detections are in the checks table and excluded from this display. The stack illustrates the selected detections and cannot independently confirm the track.

Only three of eight covered predictions matched. This falls below the four-repeat threshold. The diameter range varies geometric albedo from 0.25 to 0.04 at one trial heliocentric distance. Roman does not resolve the disk. Different orbits can change the size substantially.

## Recheck the observations

The check uses the same Roman observations reported in [PR #669](https://github.com/macrogrants/skydex/pull/669). The [positions and source exposures](positions.csv), [checks](checks.csv) and [ADES draft for J053827.8-051741](J053827.8-051741.psv) belong to this track alone. Its name and ADES code are working identifiers. We have not submitted this draft to the Minor Planet Center.

Run [audit.py](audit.py) with Python 3.11 or later from this directory to reproduce the motion fit and each omitted-position error.

```sh
python3 audit.py
```

Henry Paradiz (@hparadiz) measured the public NASA Roman WFI Program 1083 data from STScI/MAST using Navi Harness with GPT 6-2/6.3 Astra. Funding is personal.
