# J201408.0−194948

**Capricornus · 30 Sep – 1 Oct 2026 · Tentative**  ·  Roman WFI 1083  ·  `HPU14080`

9 positions over 12.82 hours show 11.96″ of motion. Omitting each position in turn gives a 0.058″ radial RMS prediction error. F106 and F158 scores were 5.16 and 2.78 times local scatter (24 reserved frames per filter).

![Full Roman detector with a position ring and individual views of J201408.0-194948](../../assets/j201408.0-194948/field.webp)

The ring on the left marks the predicted location in `r0108301001001001001_0001_wfi09_f146` at 2026-09-30 16:22:57 UTC. The small panels follow the predicted position in F106 and F158. The last panel reverses the order of the F106 positions while keeping the original image times.

## Measured motion and brightness

![Apparent motion and measured flux by passband for J201408.0-194948](../../assets/j201408.0-194948/motion.webp)

Positions are relative to the first measurement. East is to the left. Points are stack measurements. The catalog supplies no separate per-bin flux errors. Compare brightness within the same filter. Changes between filters can reflect color.

| Quantity | Result |
| --- | --- |
| Reference position (ICRS) | 303.5331368°, -19.8300985° at MJD 61313.96764 UTC |
| First and last midpoints (UTC) | 2026-09-30 16:41:01 to 2026-10-01 05:30:17 |
| Linear motion | -0.915″/h east, -0.181″/h north |
| Radial prediction RMS | 0.0584″ |
| Illustrative diameter | 7.5–18.8 km (0.28–0.71 mas) at 37.1 AU |

I omitted each stack in turn, fit an unweighted straight line in east and north to the remaining positions, and predicted the omitted one. The largest miss was 0.085″ at 18:03:37 UTC. This measures internal consistency within a single night. It cannot establish an orbit, a fresh observing epoch or discovery priority.

## Signal at the predicted position

![Roman moving-frame cutout of J201408.0-194948](../../assets/j201408.0-194948/cutout.webp)

**24 held-out F106 frames** · 4.51″ wide · Detector axes. The cutout follows the initial F106 prediction. After subtracting the per-pixel temporal mean, we aligned the frames by bilinear interpolation, averaged valid pixels and smoothed the display at 0.72 pixel sigma. Each panel uses its own local contrast. The scores come from the original flux fits, separately from this display. The astrometric bins use search and reserved exposures together.

The path passes within 0.67″ of a bright star. Dropping six F106 images near reference sources reduces its score to 3.7. Four of 290 offset paths matched or exceeded the F158 signal. Residual starlight is a serious alternative. The diameter range varies geometric albedo from 0.25 to 0.04 at one trial heliocentric distance. Roman does not resolve the disk. Different orbits can change the size substantially.

## Recheck the observations

The check uses the same Roman observations reported in [PR #669](https://github.com/macrogrants/skydex/pull/669). The [positions and source exposures](positions.csv), [checks](checks.csv) and [ADES draft for J201408.0-194948](J201408.0-194948.psv) belong to this track alone. Its name and ADES code are working identifiers. We have not submitted this draft to the Minor Planet Center.

Run [audit.py](audit.py) with Python 3.11 or later from this directory to reproduce the motion fit and each omitted-position error.

```sh
python3 audit.py
```

Henry Paradiz (@hparadiz) measured the public NASA Roman WFI Program 1083 data from STScI/MAST using Navi Harness with GPT 6-2/6.3 Astra. Funding is personal.
