# J053429.2−042247

**Orion · 8 October 2026 · Candidate**  ·  Roman WFI 1083  ·  `HPF34292`

9 positions over 9.15 hours show 16.19″ of motion. Omitting each position in turn gives a 0.018″ radial RMS prediction error. 5 of 7 covered predictions matched (F062, F106, F158, F213). Median positional offset 0.015″.

![Full Roman detector with a position ring and individual views of J053429.2-042247](../../assets/j053429.2-042247/field.webp)

The ring on the left marks the measured location in `r0108303005001005004_0002_wfi07_f146` at 2026-10-08 17:47:52 UTC. Dark masked pixels have no usable measurement.

## Measured motion and brightness

![Apparent motion and measured flux by passband for J053429.2-042247](../../assets/j053429.2-042247/motion.webp)

Positions are relative to the first measurement. East is to the left. Bars show catalog flux uncertainties. Compare brightness within the same filter. Changes between filters can reflect color.

| Quantity | Result |
| --- | --- |
| Reference position (ICRS) | 83.6215722°, -4.3796879° at MJD 61321.62500 UTC |
| First and last midpoints (UTC) | 2026-10-08 08:38:38 to 2026-10-08 17:47:52 |
| Linear motion | -0.735″/h east, -1.608″/h north |
| Radial prediction RMS | 0.0178″ |
| Illustrative diameter | 54.0–135.1 km (1.64–4.09 mas) at 45.8 AU |

I omitted each exposure in turn, fit an unweighted straight line in east and north to the remaining positions, and predicted the omitted one. The largest miss was 0.033″ at 08:38:38 UTC. This measures internal consistency within a single night. It cannot establish an orbit, a fresh observing epoch or discovery priority.

## Signal at the predicted position

![Roman moving-frame cutout of J053429.2-042247](../../assets/j053429.2-042247/cutout.webp)

**5 accepted predictions · F062, F106, F158, F213** · 4.51″ wide · North up, east left. We aligned the 5 accepted held-out exposures on the predicted path. Each frame was sky-subtracted and divided by its robust local scatter before taking the pixel median. The 2 covered non-detections are in the checks table and excluded from this display. The stack illustrates the selected detections and cannot independently confirm the track.

The alternate search included the middle F146 exposure in the fit. Its detection count must be interpreted with that selection in mind. The diameter range varies geometric albedo from 0.25 to 0.04 at one trial heliocentric distance. Roman does not resolve the disk. Different orbits can change the size substantially.

## Recheck the observations

The check uses the same Roman observations reported in [PR #669](https://github.com/macrogrants/skydex/pull/669). The [positions and source exposures](positions.csv), [checks](checks.csv) and [ADES draft for J053429.2-042247](J053429.2-042247.psv) belong to this track alone. Its name and ADES code are working identifiers. We have not submitted this draft to the Minor Planet Center.

Run [audit.py](audit.py) with Python 3.11 or later from this directory to reproduce the motion fit and each omitted-position error.

```sh
python3 audit.py
```

Henry Paradiz (@hparadiz) measured the public NASA Roman WFI Program 1083 data from STScI/MAST using Navi Harness with GPT 6-2/6.3 Astra. Funding is personal.
