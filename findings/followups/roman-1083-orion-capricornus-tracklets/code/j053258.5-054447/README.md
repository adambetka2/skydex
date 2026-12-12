# J053258.5−054447

**Orion · 8 October 2026 · Candidate**  ·  Roman WFI 1083  ·  `HPF32585`

10 positions over 5.12 hours show 7.16″ of motion. Omitting each position in turn gives a 0.024″ radial RMS prediction error. 6 of 9 covered predictions matched (F062, F106, F146, F158). Median positional offset 0.021″.

![Full Roman detector with a position ring and individual views of J053258.5-054447](../../assets/j053258.5-054447/field.webp)

The ring on the left marks the measured location in `r0108303005001005001_0001_wfi10_f146` at 2026-10-08 16:51:43 UTC. Dark masked pixels have no usable measurement.

## Measured motion and brightness

![Apparent motion and measured flux by passband for J053258.5-054447](../../assets/j053258.5-054447/motion.webp)

Positions are relative to the first measurement. East is to the left. Bars show catalog flux uncertainties. Compare brightness within the same filter. Changes between filters can reflect color.

| Quantity | Result |
| --- | --- |
| Reference position (ICRS) | 83.2437053°, -5.7463974° at MJD 61321.62500 UTC |
| First and last midpoints (UTC) | 2026-10-08 11:55:52 to 2026-10-08 17:02:50 |
| Linear motion | -0.704″/h east, -1.209″/h north |
| Radial prediction RMS | 0.0242″ |
| Illustrative diameter | 85.9–214.8 km (1.65–4.12 mas) at 72.3 AU |

I omitted each exposure in turn, fit an unweighted straight line in east and north to the remaining positions, and predicted the omitted one. The largest miss was 0.051″ at 12:06:59 UTC. This measures internal consistency within a single night. It cannot establish an orbit, a fresh observing epoch or discovery priority.

## Signal at the predicted position

![Roman moving-frame cutout of J053258.5-054447](../../assets/j053258.5-054447/cutout.webp)

**6 accepted predictions · F062, F106, F146, F158** · 4.51″ wide · North up, east left. We aligned the 6 accepted held-out exposures on the predicted path. Each frame was sky-subtracted and divided by its robust local scatter before taking the pixel median. The 3 covered non-detections are in the checks table and excluded from this display. The stack illustrates the selected detections and cannot independently confirm the track.

The search threshold was selected after inspecting the field. Chance alignments and blending remain possible. The diameter range varies geometric albedo from 0.25 to 0.04 at one trial heliocentric distance. Roman does not resolve the disk. Different orbits can change the size substantially.

## Recheck the observations

The check uses the same Roman observations reported in [PR #669](https://github.com/macrogrants/skydex/pull/669). The [positions and source exposures](positions.csv), [checks](checks.csv) and [ADES draft for J053258.5-054447](J053258.5-054447.psv) belong to this track alone. Its name and ADES code are working identifiers. We have not submitted this draft to the Minor Planet Center.

Run [audit.py](audit.py) with Python 3.11 or later from this directory to reproduce the motion fit and each omitted-position error.

```sh
python3 audit.py
```

Henry Paradiz (@hparadiz) measured the public NASA Roman WFI Program 1083 data from STScI/MAST using Navi Harness with GPT 6-2/6.3 Astra. Funding is personal.
