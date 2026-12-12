---
id: tess-decam-dtn0001
name: DTN0001
short_description: "Independent TESS detection of J. Gao's 400-700 km object beyond Neptune"
subtitle: "TNO found first by J. Gao (Gaia DR4) · independent detection · a = 42.46 AU · e = 0.028 · i = 41.55 deg · TESS 2019-2026 + DECam 2018-2019"
claim: "Independent detection of a large trans-Neptunian object that Jiapeng Gao found first in Gaia DR4 data and posted publicly on 2026-12-04. Without knowledge of his work, an AI-run shift-and-stack search of NASA TESS full-frame images found it on 2026-12-10 in images from 2019, 2023 and 2026, and recovered it in archival CTIO DECam (W84) images on three nights (2018-08-01, 2018-08-04, 2019-02-19). One two-body orbit fits all six DECam positions with residuals of 0.07\" or less: a = 42.46 AU, e = 0.028, i = 41.55 deg, H ~ 4.2 (about 400-700 km)."
claim_type: confirmation
status: reported
kind: trans-neptunian-object
moving: true
discoverer: "Danielius Stasiulis (@xndanius), with Claude (Anthropic)"
discovered_date: "2026-12-10"
viewer: solar-orbit
coords:
  ra_deg: 213.4817394
  dec_deg: -56.7255407
  epoch_mjd: 58331.97995
identifiers:
  - DTN0001
  - "MPC submission 2026-12-10T17:11:48.692_0000COZP"
images:
  crosshair: false
  cutouts:
    - src: findings/assets/tess-decam-dtn0001/d1_20180801_Y.webp
      label: "DECam Y · 2018-08-01 · object in the circle"
    - src: findings/assets/tess-decam-dtn0001/n1_20190131_Y.webp
      label: "DECam Y · 2019-01-31 · same sky, empty"
    - src: findings/assets/tess-decam-dtn0001/d2_20180804_r.webp
      label: "DECam r · 2018-08-04 · object in the circle"
    - src: findings/assets/tess-decam-dtn0001/n2_20180226_r.webp
      label: "DECam r · 2018-02-26 · same sky, empty"
    - src: findings/assets/tess-decam-dtn0001/d3_20190219_r.webp
      label: "DECam r · 2019-02-19 · object in the circle"
    - src: findings/assets/tess-decam-dtn0001/n3_20160314_r.webp
      label: "DECam r · 2016-03-14 · same sky, empty"
  cutout_label: "CTIO DECam (W84) archival images · 24\" stamps (N up, E left) · red circle marks the object"
  fov_arcsec: 24
summary_rows:
  - label: orbit
    value: "a 42.46 AU · e 0.028 · i 41.55 deg"
    dim: "q 41.3 AU · Q 43.6 AU · P ~ 277 yr"
  - label: data
    value: "TESS 2019, 2023, 2026 · DECam 2018-2019"
    dim: "6 DECam (W84) positions · residuals <= 0.07\""
  - label: brightness
    value: "r ~ 20.6 (DECam) · H ~ 4.2 +/- 0.3"
    dim: "about 680 km at albedo 0.08, 380 km at 0.25"
  - label: known check
    value: "no known object at the DECam positions"
    dim: "JPL Small-Body Identification, 2026-12-10"
  - label: found first
    value: "J. Gao, Gaia DR4, posted 2026-12-04"
    dim: "this entry: independent TESS detection, 2026-12-10"
  - label: reported
    value: "MPC, 2026-12-10, accepted for processing"
    dim: "submission 2026-12-10T17:11:48.692_0000COZP"
viewer_data:
  export_pill: "a = 42.46 AU · e = 0.028 · i = 41.55 deg · H ~ 4.2"
  el:
    a: 42.4643
    e: 0.0278
    i: 41.5537
    node: 343.1946
    peri: 49.555
    M0: 208.9091
    n: 0.0035617848
    epoch: 2458603.56223
  obs_jd:
    - 2458332.47995
    - 2458335.498688
    - 2458335.499749
    - 2458533.846908
    - 2458533.851282
    - 2458533.854332
  nights:
    - [2458332.47995, 0, W84]
    - [2458335.498688, 0, W84]
    - [2458335.499749, 0, W84]
    - [2458533.846908, 0, W84]
    - [2458533.851282, 0, W84]
    - [2458533.854332, 0, W84]
reproduce:
  command: null
  files:
    - path: findings/code/tess-decam-dtn0001/astrometry.psv
      label: "ADES PSV astrometry as reported to the MPC (6 DECam positions)"
  repo: null
  data_inputs: "NASA TESS full-frame images, sectors 11, 65, 100 and 101 (MAST); DECam InstCal images from the NOIRLab Astro Data Archive, programs 2018B-0271 and 2013A-9999"
credit:
  observed_by: "NASA TESS; CTIO 4-m Blanco DECam: C. Zucker (2018, program 2018B-0271, PI D. Finkbeiner) and A. Walker (2019, program 2013A-9999)"
  measured_by: "Danielius Stasiulis with Claude (Anthropic)"
  found_by: "Jiapeng Gao (first; Gaia DR4, public 2026-12-04); found independently in TESS by Danielius Stasiulis with Claude (Anthropic), 2026-12-10"
data:
  survey: "NASA TESS full-frame images; CTIO 4-m Blanco DECam (W84)"
  release: "TESS FFIs via MAST; DECam InstCal via the NOIRLab Astro Data Archive"
  usage_rules: "Public archival data"
known_check:
  date: "2026-12-10"
  sources:
    - "JPL Small-Body Identification (two-pass search, 0.05 deg field)"
    - "JPL Small-Body Database (orbit comparison)"
    - "Han et al. 2026 (TNOs found in TESS data)"
  result: "No known body at any of the three DECam epochs. No catalogued orbit matches: the closest, 2004 DF77, differs clearly and is 3.5 mag fainter. Not among the TESS TNOs reported in 2026."
reported_to: "IAU Minor Planet Center, 2026-12-10, submission 2026-12-10T17:11:48.692_0000COZP (accepted for processing); SARC (T. Linder) informed 2026-12-10"
---

## Evidence
- A shift-and-stack search of NASA TESS full-frame images, run by Claude, found a faint source moving along one path at four visits: sector 11 (April-May 2019), sector 65 (May 2023), sector 100 (February 2026) and sector 101 (March 2026). Each visit was split into two halves. The source shows up in both halves (S/N 3.4 to 8.7 per half) and not when the images are stacked along a wrong direction (S/N -1.9 to 1.4).
- The 2019, 2023 and February 2026 detections gave a first orbit. A blind search of the March 2026 images then found the object at the predicted place (S/N 5.6).
- The TESS orbit predicted where the object should be in older archival DECam images. It is there on three nights (2018-08-01, 2018-08-04 and 2019-02-19), and the same patches of sky are empty on other dates (2019-01-31, 2018-02-26 and 2016-03-14). The cutouts pair each detection with its empty sky.
- It moves like a distant body. Over 11 minutes on 2019-02-19 it moved 0.87"/h west and 1.94"/h south, against 0.59"/h and 2.26"/h predicted. A main-belt asteroid would move 10 to 20 times faster.
- It is a point source with the same width as the stars (FWHM 0.6 to 1.1"), and it is in both exposures of 2018-08-04, taken two minutes apart in different filters.
- One heliocentric two-body orbit fits all six DECam positions with residuals of 0.07" or less.
- Caveat: a TESS visit in May 2026 (sector 103) put the track on the detector edge and gave no clear detection.

## Measured
DECam (W84) positions, Gaussian PSF fits on the InstCal images with each image's own WCS. 2018: pipeline V5.5, calibrated on Gaia DR3. 2019: only the V4.1 processing exists, and its header names Gaia without the release (reported as DR2). Errors 0.05" to 0.09": the centroid error combined with 0.05" for the WCS.

| UTC (mid-exposure) | RA (deg) | Dec (deg) | mag | band |
|---|---|---|---|---|
| 2018-08-01 23:31:07.7 | 213.4817394 | -56.7255407 | 21.12 | Y |
| 2018-08-04 23:58:06.6 | 213.5073993 | -56.6873978 | 20.45 | g |
| 2018-08-04 23:59:38.3 | 213.5073849 | -56.6873862 | 20.69 | r |
| 2019-02-19 08:19:32.8 | 218.9951960 | -58.0730659 | 20.51 | r |
| 2019-02-19 08:25:50.8 | 218.9951928 | -58.0731547 | 20.69 | r |
| 2019-02-19 08:30:14.2 | 218.9951177 | -58.0731630 | 20.75 | r |

## Inferred
- Heliocentric two-body orbit (ecliptic J2000, epoch 2019 Apr 30.06 TDB): a = 42.46 +/- 0.09 AU, e = 0.028 +/- 0.004, i = 41.554 +/- 0.003 deg, node 343.19 deg, perihelion 41.3 AU, aphelion 43.6 AU, period about 277 years.
- The semi-major axis is close to Neptune's 5:3 resonance (about 42.3 AU). A longer arc will show whether the object is resonant or a high-inclination classical object.
- On 2026-12-10 it is about 43.4 AU from the Sun and 41.5 deg below the plane of the planets, near the lowest point of its orbit.
- r ~ 20.6 gives H ~ 4.2 +/- 0.3, so a diameter of about 400 to 700 km: about 680 km at a geometric albedo of 0.08, 510 km at 0.14 and 380 km at 0.25. Of the roughly 8,500 TNOs in the JPL database, 48 have H < 4.2.

## Confidence
Claude's estimate is about 99% that the object is real. This is a judgment, not a computed probability. It rests on two independent data sets, TESS and DECam, agreeing on one orbit. The orbit comes from a short arc and needs new observations.

Update 2026-12-12: Jiapeng Gao's independent Gaia DR4 detections (2014-2020) and archival photographic plates (back to 1954) confirm that the object is real. His much longer arc supersedes the orbit on this page.

## Left out
- The TESS positions were not reported to the MPC, because TESS pixels are 21" wide.
- Colours are not quoted yet. The g and Y zero points look wrong in this reddened field near the Galactic plane: field stars show the same blue offset.
- The TESS stacks and the search code are not public yet, because the search is still running. They will follow after review.

## Open questions
- MPC and SARC review of the archival DECam astrometry.
- The object is too close to the Sun to observe until about February 2027. It is then near RA 15h47m, Dec -62 deg, and circumpolar from Chile and Australia. New positions will secure the orbit.
- Colours and a thermal measurement, to pin down the size and the albedo.

## Reproduce
DECam: InstCal images from the NOIRLab Astro Data Archive (programs 2018B-0271 and 2013A-9999), PSF fits on their own WCS. The astrometry is attached as ADES PSV. TESS: full-frame images of sectors 11, 65, 100 and 101 from MAST; the search code will follow.

## Corrections
- 2026-12-10: first posting.
- 2026-12-12: credit corrected. After posting this page, I learned that Jiapeng Gao found this object first, in Gaia DR4 data, and posted it publicly on GitHub on 2026-12-04 (github.com/Gaojiapeng/gaia_dr4_tno_search), six days before this page. The discovery is his. My search found the object independently in TESS images, without knowing of his work, so this entry is now an independent confirmation: the claim, claim type, summary and credit are updated. His orbit, from Gaia (2014-2020), DECam (2013-2019) and photographic plates back to 1954, supersedes the short-arc orbit above. The TESS detections from 2023 and 2026 are, as far as I know, the only ones after 2020. My known-object check of 2026-12-10 searched catalogues only, not public code repositories, which is why it missed his report.
