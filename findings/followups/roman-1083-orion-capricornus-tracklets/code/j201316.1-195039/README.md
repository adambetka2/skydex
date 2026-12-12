# J201316.1−195039

**Capricornus · 30 Sep – 1 Oct 2026 · Candidate**  ·  Roman WFI 1083  ·  `HPU13161`

9 positions over 12.82 hours show 12.05″ of motion. Omitting each position in turn gives a 0.084″ radial RMS prediction error. F106 and F158 scores were 4.57 and 3.31 times local scatter (24 reserved frames per filter).

![Full Roman detector with a position ring and individual views of J201316.1-195039](../../assets/j201316.1-195039/field.webp)

The ring on the left marks the predicted location in `r0108301001001001001_0001_wfi05_f146` at 2026-09-30 16:22:57 UTC. The small panels follow the predicted position in F106 and F158. The last panel reverses the order of the F106 positions while keeping the original image times.

## Measured motion and brightness

![Apparent motion and measured flux by passband for J201316.1-195039](../../assets/j201316.1-195039/motion.webp)

Positions are relative to the first measurement. East is to the left. Points are stack measurements. The catalog supplies no separate per-bin flux errors. Compare brightness within the same filter. Changes between filters can reflect color.

| Quantity | Result |
| --- | --- |
| Reference position (ICRS) | 303.3171679°, -19.8442737° at MJD 61313.96764 UTC |
| First and last midpoints (UTC) | 2026-09-30 16:41:01 to 2026-10-01 05:30:17 |
| Linear motion | -0.846″/h east, -0.421″/h north |
| Radial prediction RMS | 0.0842″ |
| Illustrative diameter | 8.8–21.9 km (0.31–0.76 mas) at 39.9 AU |

I omitted each stack in turn, fit an unweighted straight line in east and north to the remaining positions, and predicted the omitted one. The largest miss was 0.145″ at 17:22:19 UTC. This measures internal consistency within a single night. It cannot establish an orbit, a fresh observing epoch or discovery priority.

## Signal at the predicted position

![Roman moving-frame cutout of J201316.1-195039](../../assets/j201316.1-195039/cutout.webp)

**24 held-out F106 frames** · 4.51″ wide · Detector axes. The cutout follows the initial F106 prediction. After subtracting the per-pixel temporal mean, we aligned the frames by bilinear interpolation, averaged valid pixels and smoothed the display at 0.72 pixel sigma. Each panel uses its own local contrast. The scores come from the original flux fits, separately from this display. The astrometric bins use search and reserved exposures together.

One of 290 offset paths exceeded the F158 score. None matched the initial joint score of 5.87. These controls share pixels. The diameter range varies geometric albedo from 0.25 to 0.04 at one trial heliocentric distance. Roman does not resolve the disk. Different orbits can change the size substantially.

## Recheck the observations

The check uses the same Roman observations reported in [PR #669](https://github.com/macrogrants/skydex/pull/669). The [positions and source exposures](positions.csv), [checks](checks.csv) and [ADES draft for J201316.1-195039](J201316.1-195039.psv) belong to this track alone. Its name and ADES code are working identifiers. We have not submitted this draft to the Minor Planet Center.

Run [audit.py](audit.py) with Python 3.11 or later from this directory to reproduce the motion fit and each omitted-position error.

```sh
python3 audit.py
```

Henry Paradiz (@hparadiz) measured the public NASA Roman WFI Program 1083 data from STScI/MAST using Navi Harness with GPT 6-2/6.3 Astra. Funding is personal.
