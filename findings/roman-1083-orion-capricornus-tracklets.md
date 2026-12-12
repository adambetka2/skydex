---
id: roman-1083-orion-capricornus-tracklets
name: 15 moving-object candidates in Roman images of Orion and Capricornus
short_description: Eleven tracks in Orion and four in Capricornus
claim: We measured 15 single-night paths in Roman WFI data, including three tentative signals and one faster mover. We found no counterpart
  in the listed checks. Orbits and discovery priority remain open.
batch_count: 15
claim_type: new discovery (candidates)
kind: Solar System moving-object candidates
moving: true
discoverer: Henry Paradiz (@hparadiz)
discovered_date: '2026-12-11'
viewer: solar-orbit
coords:
  ra_deg: 84.85742218504421
  dec_deg: -5.160905521490751
  epoch_mjd: 61321.625
identifiers:
- J053925.8-050939
- J053507.8-061244
- J053426.6-053959
- J053258.5-054447
- J053429.2-042247
- J053227.2-053505
- J053859.6-050548
- J053705.0-060827
- J053523.2-054906
- J053827.8-051741
- J053640.7-045213
- J201324.9-194643
- J201316.1-195039
- J201408.0-194948
- J201213.3-194129
- HPF39258
- HPF35078
- HPF34266
- HPF32585
- HPF34292
- HPF32272
- HPF38596
- HPF37050
- HPF35232
- HPF38278
- HPF36407
- HPU13249
- HPU13161
- HPU14080
- HPU12133
images:
  cutout: findings/assets/roman-1083-orion-capricornus-tracklets/cutout.webp
  cutout_label: J053925.8−050939 · Roman WFI · 8 Oct 2026 · five filters, eight reserved exposures
  crosshair:
  - 0.5
  - 0.5
  fov_arcsec: 4.51
  scale_label: 4.51″ wide · north up, east left
summary_rows:
- label: Orion
  value: 55 repeats in 90 covered predictions
  dim: 11 tracks · 8 October 2026
- label: Capricornus
  value: Three slow paths and one faster mover
  dim: 30 September to 1 October 2026
- label: Distance
  value: Illustrative prograde solutions only
  dim: Each dot represents one track, with no secure orbit
viewer_data:
  dots:
  - - 84.85742218504421
    - -5.160905521490751
    - 51.58887579200628
  - - 83.7825400934406
    - -6.212260227619915
    - 64.0028372773426
  - - 83.61069117072559
    - -5.666370248111207
    - 36.54894652860065
  - - 83.24370526531027
    - -5.746397384279321
    - 72.28577129253246
  - - 83.62157223509557
    - -4.379687934234998
    - 45.84153212569018
  - - 83.11316969794437
    - -5.584722033930493
    - 60.072131053232766
  - - 84.74842527073862
    - -5.096734618187094
    - 49.14046505574938
  - - 84.27082311827996
    - -6.14094121563196
    - 52.266018864028084
  - - 83.84686425605682
    - -5.818405991913786
    - 31.942435013817825
  - - 84.61587073746476
    - -5.294652269832271
    - 37.20383290326311
  - - 84.16950048465459
    - -4.8703593843054485
    - 36.24301702903904
  - - 303.353619973667
    - -19.778572869200516
    - 44.44710752665345
  - - 303.3171678529761
    - -19.84427369644219
    - 39.94432864433677
  - - 303.53313678338594
    - -19.83009854595423
    - 37.105234969517625
  - - 303.0631321587868
    - -19.6870649621808
    - 3.5999463130113583
reproduce:
  command: python3 findings/code/roman-1083-orion-capricornus-tracklets/summarize.py
  files:
  - path: findings/code/roman-1083-orion-capricornus-tracklets/catalog.csv
    label: All candidates, fitted sky motion and conditional sizes
  - path: findings/code/roman-1083-orion-capricornus-tracklets/measurements.csv
    label: Registered positions, flux densities, uncertainties and product names
  - path: findings/code/roman-1083-orion-capricornus-tracklets/orion_predictions.csv
    label: Orion predictions, missed exposures and forced pixel photometry
  - path: findings/code/roman-1083-orion-capricornus-tracklets/capricornus_controls.csv
    label: Initial and revised stacks, offset counts and reversed motion
  - path: findings/code/roman-1083-orion-capricornus-tracklets/summarize.py
    label: Offline reconstruction of sky rates, residuals and recovery counts
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J053925.8-050939.psv
    label: HPF39258 · J053925.8-050939 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J053507.8-061244.psv
    label: HPF35078 · J053507.8-061244 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J053426.6-053959.psv
    label: HPF34266 · J053426.6-053959 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J053258.5-054447.psv
    label: HPF32585 · J053258.5-054447 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J053429.2-042247.psv
    label: HPF34292 · J053429.2-042247 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J053227.2-053505.psv
    label: HPF32272 · J053227.2-053505 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J053859.6-050548.psv
    label: HPF38596 · J053859.6-050548 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J053705.0-060827.psv
    label: HPF37050 · J053705.0-060827 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J053523.2-054906.psv
    label: HPF35232 · J053523.2-054906 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J053827.8-051741.psv
    label: HPF38278 · J053827.8-051741 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J053640.7-045213.psv
    label: HPF36407 · J053640.7-045213 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J201324.9-194643.psv
    label: HPU13249 · J201324.9-194643 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J201316.1-195039.psv
    label: HPU13161 · J201316.1-195039 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J201408.0-194948.psv
    label: HPU14080 · J201408.0-194948 · unsubmitted Roman ADES 2022
  - path: findings/code/roman-1083-orion-capricornus-tracklets/J201213.3-194129.psv
    label: HPU12133 · J201213.3-194129 · unsubmitted Roman ADES 2022
  data_inputs: Public STScI Roman program 1083. Use the product names in measurements.csv with the L2 and L4 paths below.
credit:
  observed_by: NASA Nancy Grace Roman Space Telescope, Wide Field Instrument, program 1083. Data from STScI via MAST.
  measured_by: Henry Paradiz (@hparadiz), using Navi Harness with GPT 6-2/6.3 Astra. Funding personal.
  found_by: Henry Paradiz (@hparadiz), using Navi Harness with GPT 6-2/6.3 Astra.
data:
  survey: Roman WFI program 1083
  release: Public commissioning images (L2) and individual source catalogs (L4)
  usage_rules: Public archival products. The cutout combines calibrated images. The track names and submission codes are local labels.
known_check:
  date: '2026-12-12'
  sources:
  - MPCORB (11 Dec), CometEls and MPC isolated tracklets (12 Dec UTC)
  - JPL SB Identification API 1.1, numerical second pass using Roman states for both fields
  - Public Roman 1083 searches on SkyDex, Zenodo, GitHub and Hugging Face as listed below
  result: No positional and rate match in the checked lists. Reports can be missing from public data, and poorly constrained orbits
    can miss the field. No priority claim.
reported_to: not yet
---

## Evidence

**Orion, 8 October 2026.** We asked where each moving point should land in exposures left out of its initial fit. Across eleven paths, 55 of 90 covered predictions coincided with a source. The lead object, J053925.8−050939, repeated in eight of nine checks. The cutout shows those eight images in the moving frame. Each image has its local sky removed and is scaled by its background scatter before taking the median. The source peaks in the central pixel of a 41 × 41 pixel field. The display uses an asinh stretch.

Nine tracks repeated at least four times. Two weaker leads, J053827.8−051741 and J053640.7−045213, repeated in three of eight and two of six covered predictions respectively. The latter was selected during a separate inspection below the three-repeat cut.

The primary catalog search linked at least four detections in six search exposures. It used a broad southwest motion window, iteratively tightened sky matches, and required linear RMS at most 0.039″. Reserved matches required a separation below 0.095″, flux/error of at least four and ellipticity below 0.5. Eight of 18 sky paths repeated at least four times. We followed 14 time-swapped and eight reversed paths through the same checks. None passed. We chose the four-repeat threshold after seeing the sky counts. One path, J053859.6−050548, was first located in a single-detector pass.

A complementary search moved the middle F146 exposure into the fit. It recovered the eight paths and added J053429.2−042247 and J053827.8−051741. We count each path once. Ten of 4,227 sky paths passed this broader screen, along with zero of 4,381 time-swapped paths and one of 4,546 paths in the opposite direction. These controls share data. We also fit trailed stellar profiles directly to the calibrated pixels at the predicted positions. All 55 accepted reserve detections had positive forced flux more than five times the estimated error. The pixels and source tables come from the same exposures.

**Capricornus, 30 September to 1 October 2026.** For J201324.9−194643 and J201316.1−195039 we registered images to stars, removed stationary light and stacked along trial velocities using 72 search exposures. We then measured 24 reserved frames per filter in F106 and F158. Both tracks clear three times local scatter per filter and five times jointly on the initial prediction. None of 290 spatial offsets equaled the joint score for either. One offset did exceed the F158 score for J201316.1−195039. Recentered scores reuse those images. The nine astrometric bins per track combine search and reserve exposures. A separate paired-image subtraction checks the signal with different background treatment.

J201408.0−194948 passes within 0.67″ of a bright star. Its 24-frame checks gave 5.16 and 2.78 times the local scatter. Excluding six F106 images near reference sources lowers that filter to 3.7. We treat the result as tentative because residual starlight can mimic motion.

J201213.3−194129 travels northeast at about 5.98″/h. Its saved path gave 6.70 and 4.00 times the local scatter in eight additional exposures per band, against 216 offset paths. This candidate is much faster than the others. A circular example at 3.60 AU gives only 0.12–0.30 km for its diameter. We include it for completeness.

## Measured

The coordinates above refer to the lead track at MJD 61321.625 UTC. Its 13 positions span 9.34 hours. A straight-line fit gives east and north rates of −0.689 and −1.580 arcseconds per hour, with 0.017″ radial RMS. The catalog gives fitted reference coordinates and instantaneous rates. The independent straight-line reconstruction uses the individual positions.

| Working name | Field | Positions | Hours | Reserved detections or initial F106 / F158 signal |
| --- | --- | ---: | ---: | --- |
| J053925.8-050939 | Orion | 13 | 9.34 | 8 of 9 |
| J053507.8-061244 | Orion | 11 | 9.06 | 5 of 9 |
| J053426.6-053959 | Orion | 13 | 9.25 | 7 of 9 |
| J053258.5-054447 | Orion | 10 | 5.12 | 6 of 9 |
| J053429.2-042247 | Orion | 9 | 9.15 | 5 of 7 |
| J053227.2-053505 | Orion | 9 | 5.12 | 4 of 8 |
| J053859.6-050548 | Orion | 10 | 7.28 | 5 of 7 |
| J053705.0-060827 | Orion | 11 | 8.97 | 6 of 9 |
| J053523.2-054906 | Orion | 8 | 8.41 | 4 of 9 |
| J053827.8-051741 | Orion | 7 | 7.28 | 3 of 8 |
| J053640.7-045213 | Orion | 6 | 7.28 | 2 of 6 |
| J201324.9-194643 | Capricornus | 9 | 12.82 | 5.66 / 4.28 |
| J201316.1-195039 | Capricornus | 9 | 12.82 | 4.57 / 3.31 |
| J201408.0-194948 | Capricornus | 9 | 12.82 | 5.16 / 2.78 |
| J201213.3-194129 | Capricornus | 20 | 12.30 | 6.70 / 4.00 |

The 154 measurements use UTC exposure midpoints and ICRS sky coordinates from Roman. Times for stacks are means of the constituent midpoints, weighted by inverse variance for the faster mover. East includes cos(dec). The Orion entries are registered single-exposure positions with catalog PSF fluxes in nJy. The Capricornus positions are stack centroids in equal-count bins per filter. For the three slower tracks we estimated centroid errors with local implants. Orion position errors include adopted registration floors. Empty errors indicate that no separate uncertainty was supplied. We retained the original uncertainty fields in the ADES drafts. The control table gives scatter for the reserved stacks. Roman spacecraft positions in the ADES drafts are geocentric ICRF km from JPL Horizons for target −211.

## Inferred

The viewer places one dot per track at one possible heliocentric distance. We use the outer prograde model from a short-arc family and use reflected F146 light with geometric albedo 0.04–0.25 and unit phase factor. For the lead object, 51.6 AU would give 2.20–5.49 milliarcseconds or 82–204 km. Roman does not resolve its disk. Other distances, including much nearer solutions, change both estimates. The intervals show albedo sensitivity alone. Each position in the viewer uses a different fitted reference time, given in the catalog. The points do not form an orbit or a simultaneous snapshot.

## Confidence

We have most confidence in the nine Orion tracks with at least four reserved detections. The two fainter Orion leads and the path near the bright star need particular caution. These are candidates with one observing sequence each. Bright neighbors, imperfect sky subtraction, catalog blending and chance alignments remain possible. The control trials do not measure the false-positive probability of this selected batch. We have no second night, definitive dynamical classification or confirmed size.

## Prior reports

We compared time-dependent positions with public reports, using a median separation below 1″ and velocity difference below 0.5″/h as a same-field screen. We found prior reports for 35 of the original 50 tracks. In particular the WFI08 edge source is consistent with [PBR166](https://skydex.org/roman-1083-tnos-mpc-2026-12-10). Its median separation is 0.004″. This positive check shows why a missing designation alone cannot establish novelty.

The ecliptic comparisons include [Pinho](https://huggingface.co/datasets/rpinho1/roman-1083-ecl-moving-objects), [Waikar](https://doi.org/10.5281/zenodo.25039744), [Mathur](https://doi.org/10.5281/zenodo.25105944), [Jiménez Alba](https://skydex.org/roman-1083-13-ultrafaint-tnos), [Geonzon](https://skydex.org/roman-1083-deep-stack-tno-candidates), [the ecliptic catalog](https://skydex.org/roman-ecliptic-stare-asteroids) and [additional moving-object tables](https://github.com/mhorava/roman-1083-movers). These September fields do not cover Orion.

We propagated 1,599,031 [MPCORB](https://minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz) ellipses with a wide initial field cut and planetary refinement, using Roman’s position and light time at each measurement. The screen required ≤5″ RMS and ≤0.5″/h rate error. The nearest nominal orbit in this sample missed by over 90″ RMS. The [MPC isolated file](https://minorplanetcenter.net/iau/ITF/itf.txt.gz) had no station 289 records in 8,952,335 lines. We also screened 983 [comet elements](https://minorplanetcenter.net/iau/MPCORB/CometEls.txt) with a two-body model and queried [JPL](https://ssd-api.jpl.nasa.gov/doc/sb_ident.html) from Roman’s position at 23:16 UTC on September 30 and 15:00 UTC on October 8. The two fields returned 517 and 74 predictions. The closest to these 15 tracks was 84.7″ away. These screens cannot exclude large orbital uncertainties, objects absent from public catalogs or unpublished submissions. The closest nominal comet was 1.63° away. We lack an exhaustive MPChecker check. SkyBoT returned no usable table during local validation, so its result is unknown.

## Left out

We excluded all 35 paths with prior reports, including the WFI08 recovery. For J201213.3−194129 the final two F158 bins fell below the 3.5 signal threshold, leaving 20 of 22 bins. The Orion prediction table includes missed and uncovered epochs. Only accepted positions contribute to the ADES drafts.

## Open questions

Can another Roman visit recover the same source at a predicted position? A longer arc could separate nearby slow apparent motion from a genuinely distant object and test existing uncertain orbits.

## Reproduce

Run the listed Python 3.11+ command from the repository root. It verifies the draft hashes and position times against the measurement table, fits sky-plane lines and summarizes the repeat counts and controls. This replays the accepted measurements. It does not redo the blind search or infer a unique orbit. For each space-separated product stem in the table, the public calibrated image is at `https://stpubdata.s3.amazonaws.com/roman/public/1083/L2/STEM_cal.asdf` and the catalog at `https://stpubdata.s3.amazonaws.com/roman/public/1083/L4/STEM_cat.parquet`. Replace STEM with that product name. The report checks used [this SkyDex snapshot](https://github.com/macrogrants/skydex/tree/709f76dadf1d234dc0cd0ad2da43978bc1c76b26) and the public catalogs available on 12 December 2026 UTC.
