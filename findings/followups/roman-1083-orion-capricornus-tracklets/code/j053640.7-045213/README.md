# J053640.7−045213

**Orion · 8 October 2026 · Tentative**  ·  Roman WFI 1083  ·  `HPF36407`

6 positions over 7.28 hours show 12.74″ of motion. Omitting each position in turn gives a 0.028″ radial RMS prediction error. 2 of 6 covered predictions matched (F062, F158). Median positional offset 0.032″.

![Full Roman detector with a position ring and individual views of J053640.7-045213](../../assets/j053640.7-045213/field.webp)

The ring on the left marks the measured location in `r0108303005001005005_0001_wfi08_f146` at 2026-10-08 17:59:24 UTC. Dark masked pixels have no usable measurement.

## Measured motion and brightness

![Apparent motion and measured flux by passband for J053640.7-045213](../../assets/j053640.7-045213/motion.webp)

Positions are relative to the first measurement. East is to the left. Bars show catalog flux uncertainties. Compare brightness within the same filter. Changes between filters can reflect color.

| Quantity | Result |
| --- | --- |
| Reference position (ICRS) | 84.1695005°, -4.8703594° at MJD 61321.62500 UTC |
| First and last midpoints (UTC) | 2026-10-08 10:48:07 to 2026-10-08 18:04:56 |
| Linear motion | -0.917″/h east, -1.492″/h north |
| Radial prediction RMS | 0.0282″ |
| Illustrative diameter | 18.5–46.3 km (0.71–1.78 mas) at 36.2 AU |

I omitted each exposure in turn, fit an unweighted straight line in east and north to the remaining positions, and predicted the omitted one. The largest miss was 0.042″ at 10:48:07 UTC. This measures internal consistency within a single night. It cannot establish an orbit, a fresh observing epoch or discovery priority.

## Signal at the predicted position

![Roman moving-frame cutout of J053640.7-045213](../../assets/j053640.7-045213/cutout.webp)

**2 accepted predictions · F062, F158** · 4.51″ wide · North up, east left. We aligned the 2 accepted held-out exposures on the predicted path. Each frame was sky-subtracted and divided by its robust local scatter before taking the pixel median. The 4 covered non-detections are in the checks table and excluded from this display. The stack illustrates the selected detections and cannot independently confirm the track.

Only two exposures support this exploratory selection. It fell below the original three-repeat threshold. The diameter range varies geometric albedo from 0.25 to 0.04 at one trial heliocentric distance. Roman does not resolve the disk. Different orbits can change the size substantially.

## Recheck the observations

The check uses the same Roman observations reported in [PR #669](https://github.com/macrogrants/skydex/pull/669). The [positions and source exposures](positions.csv), [checks](checks.csv) and [ADES draft for J053640.7-045213](J053640.7-045213.psv) belong to this track alone. Its name and ADES code are working identifiers. We have not submitted this draft to the Minor Planet Center.

Run [audit.py](audit.py) with Python 3.11 or later from this directory to reproduce the motion fit and each omitted-position error.

```sh
python3 audit.py
```

Henry Paradiz (@hparadiz) measured the public NASA Roman WFI Program 1083 data from STScI/MAST using Navi Harness with GPT 6-2/6.3 Astra. Funding is personal.
