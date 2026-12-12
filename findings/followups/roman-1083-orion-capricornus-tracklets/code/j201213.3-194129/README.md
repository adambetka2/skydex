# J201213.3−194129

**Capricornus · 30 Sep – 1 Oct 2026 · Candidate**  ·  Roman WFI 1083  ·  `HPU12133`

20 positions over 12.30 hours show 73.67″ of motion. Omitting each position in turn gives a 0.261″ radial RMS prediction error. F106 and F158 scores were 6.70 and 4.00 times local scatter (8 reserved frames per filter).

![Full Roman detector with a position ring and individual views of J201213.3-194129](../../assets/j201213.3-194129/field.webp)

The ring on the left marks the predicted location in `r0108301001001001001_0001_wfi12_f146` at 2026-09-30 16:22:57 UTC. The small panels follow the predicted position in F106 and F158. The last panel reverses the order of the F106 positions while keeping the original image times.

## Measured motion and brightness

![Apparent motion and measured flux by passband for J201213.3-194129](../../assets/j201213.3-194129/motion.webp)

Positions are relative to the first measurement. East is to the left. Points are stack measurements. The catalog supplies no separate per-bin flux errors. Compare brightness within the same filter. Changes between filters can reflect color.

| Quantity | Result |
| --- | --- |
| Reference position (ICRS) | 303.0631322°, -19.6870650° at MJD 61313.94440 UTC |
| First and last midpoints (UTC) | 2026-09-30 16:30:54 to 2026-10-01 04:48:57 |
| Linear motion | +5.181″/h east, +2.980″/h north |
| Radial prediction RMS | 0.2609″ |
| Illustrative diameter | 0.12–0.30 km (0.05–0.13 mas) at 3.6 AU |

I omitted each stack in turn, fit an unweighted straight line in east and north to the remaining positions, and predicted the omitted one. The largest miss was 0.524″ at 04:48:57 UTC. This measures internal consistency within a single night. It cannot establish an orbit, a fresh observing epoch or discovery priority.

## Signal at the predicted position

![Roman moving-frame cutout of J201213.3-194129](../../assets/j201213.3-194129/cutout.webp)

**8 held-out F106 frames** · 4.51″ wide · Detector axes. The cutout follows the initial F106 prediction. After subtracting a median sky template masked around the predicted path, we aligned the frames by bilinear interpolation, averaged valid pixels and smoothed the display at 0.72 pixel sigma. Each panel uses its own local contrast. The scores come from the original flux fits, separately from this display. The astrometric bins use search and reserved exposures together.

The candidate lies at the center of the F106 crop. A second bright residual below and to the left illustrates the difficulty of identifying sources from the image alone. The two final F158 bins fell below the 3.5 threshold. Only 20 of 22 bins entered the motion fit. Its speed permits a much closer object. The diameter range varies geometric albedo from 0.25 to 0.04 at one trial heliocentric distance. Roman does not resolve the disk. Different orbits can change the size substantially.

## Recheck the observations

The check uses the same Roman observations reported in [PR #669](https://github.com/macrogrants/skydex/pull/669). The [positions and source exposures](positions.csv), [checks](checks.csv) and [ADES draft for J201213.3-194129](J201213.3-194129.psv) belong to this track alone. Its name and ADES code are working identifiers. We have not submitted this draft to the Minor Planet Center.

Run [audit.py](audit.py) with Python 3.11 or later from this directory to reproduce the motion fit and each omitted-position error.

```sh
python3 audit.py
```

Henry Paradiz (@hparadiz) measured the public NASA Roman WFI Program 1083 data from STScI/MAST using Navi Harness with GPT 6-2/6.3 Astra. Funding is personal.
