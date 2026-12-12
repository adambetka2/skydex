---
parent: roman-1020-kbo-candidates
id: second-epoch-search
title: "SH-R1020-007: no second epoch in public Roman or ground archives; where it would be on 2021-02-17"
kind: follow-up
author: "@pmcao, Anna Cao, Alex Cao"
date: 2026-12-12
summary: "No second epoch for SH-R1020-007: no other public Roman exposure covers any orbit fitting its 2.6 h arc, and no accessible ground set holds over 0.0001 of the distant families. Six HSC frames of 2021-02-17 cover all low-e orbits but were unreadable here."
images:
  figure: findings/followups/roman-1020-kbo-candidates/assets/second-epoch-search/sh-r1020-007_where_to_look.webp
  figure_caption: "Orbit families of SH-R1020-007 on 2021-02-17 07:40 UT, seen from Mauna Kea, propagated with an N-body model. Grey: distant prograde orbits with e above 0.6 (family T); orange: T with e at most 0.6 (M); blue: e at most 0.3 (B). Open marks: positions that the CADC image search returned for test orbits falling on the three HSC fields observed that night (its footprints are bounding boxes). 3,000 samples per family."
evidence:
  - label: Whose object
    value: "SH-R1020-007 was found and reported by Aleks Keda (@rokkeds) in the parent entry. Its 27 positions are the parent entry's. This follow-up only looks for the object elsewhere."
  - label: Orbit family
    value: "27 positions over 2.62 h fix position and rate (+2.246 +- 0.005 E, -0.848 +- 0.006 N arcsec/h). Distance and line-of-sight velocity stay free. Bound orbits exist only below 46.5 au. The arc does not tell near orbits from distant ones (chi2 47.0 near, 50.4 distant, 50.0 for a straight line, 54 values)."
  - label: Families used
    value: "A, every bound orbit, flat prior (40% within 2 au, 86% retrograde); T, distance at least 25 au and prograde (3% of A, 34-45 au); M, T with e at most 0.6; B, e at most 0.3 (42.0-44.3 au, i 2.0-4.8 deg). Which family holds the object is a judgement about populations, not a result."
  - label: Roman
    value: "All 9,151 rows of the release-wide visit index were tested. Outside the discovery stare no public Roman exposure holds any sample of A, T or B; the nearest other visit is 9.5 deg away."
  - label: Ground, 2012-2026
    value: "NOIRLab DECam (5,834 exposures in the region), CADC MegaCam (2,818) and the CADC Solar System Object Image Search by orbital elements were checked. No DECam or MegaCam group of three or more deep frames of one field holds more than 0.0001 of T, M or B."
  - label: Where to look
    value: "Subaru HSC, 2021-02-17, six r-band exposures on three adjacent fields, two per field 97 min apart (HSCA25382200 with 25386400, 25382600 with 25386800, 25383000 with 25387200). By the search service's bounding boxes they hold all of B and M and 0.39 of T. They could not be read from this machine."
  - label: Latent-image test
    value: "PASS for the first epoch. In the one and two exposures before each of the 27 detections, no source brighter than AB 17.5 lies within 40 px of the object's pixel. The detections are not persistence images."
  - label: Not done
    value: "No pixel was searched anywhere. No second epoch and no orbit were found. Nothing was sent to the Minor Planet Center."
reproduce:
  command: null
  files:
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/coverage_note.txt
      label: Short summary of every coverage result, with numbers
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/rules_second_epoch.txt
      label: Rules written before any result, with dated amendments C-1 to C-6c and the results as recorded
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/attributable_and_families.txt
      label: Attributable, the families A, T and B, and the size of each family against time
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/positions_used.csv
      label: The 27 positions with mid-exposure times and Roman's heliocentric state from the exposure metadata
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/cloud_daily.csv
      label: Daily centre, ellipse and 95% area of each family, 2026-08-01 to 2026-12-08
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/cloud_10d_2015_2026_two_body.csv
      label: The same every 10 days from 2015, two-body (off by 2-10 arcmin along the track by 2015; sizes only)
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/roman_coverage.txt
      label: Roman coverage, both steps
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/roman_step1.csv
      label: Roman visit-index rows holding any weight
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/roman_step2.csv
      label: Roman footprint test of those visits
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/ground_coverage.txt
      label: Ground coverage from the NOIRLab and CADC frame lists, N-body propagation
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/ground_frames_covering.csv
      label: Ground frames holding any sample of T, M or B
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/ground_groups.csv
      label: Groups of three or more deep frames of one field
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/ground_stack_groups.csv
      label: Long sequences of short frames (stack groups)
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/ground_pairs.csv
      label: Deep frame pairs that do not meet the three-frame rule
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/ssois_coverage.txt
      label: Coverage by the CADC Solar System Object Image Search footprints (upper limits)
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/ssois_groups.csv
      label: Frame groups by that service
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/ssois_frames_large_cameras.csv
      label: DECam, MegaCam, HSC and Suprime-Cam frames returned by that service
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/ssois_orbits_sent.csv
      label: The 36 representative orbits sent to the service
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/ssois_mc_orbits_sent.csv
      label: The 180 random samples sent to the service
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/hsc_nights.txt
      label: The families on the deep HSC nights, centre, ellipse, rates (N-body, Mauna Kea)
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/hsc_nights.csv
      label: The same as a table
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/where_to_look_points.csv
      label: The points plotted in the figure
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/decam_2019-01-01_setup.txt
      label: Set-up of the DECam 2019-01-01 search that was stopped before it ran, and why
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/decam_2019-01-01_ccds.csv
      label: Share of each family on each CCD of that sequence
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/latent_check.txt
      label: Latent-image test of the 27 detections
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/latent_check.csv
      label: Latent-image test, one row per detection and preceding exposure
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/query_log.txt
      label: Every request made to an outside service, with time, status and rows returned
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/code/C1_ranging.py
      label: Attributable and orbit families
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/code/C2_roman_cover.py
      label: Roman coverage
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/code/C4_ground_cover.py
      label: Ground coverage from frame lists
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/code/C5_ssois_cover.py
      label: Coverage through the CADC image search
    - path: findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/code/C7_hsc_2021.py
      label: Families on the HSC nights
  data_inputs: "Parent entry's detections.csv (27 positions of SH-R1020-007); Roman WFI level-2 wcs metadata and level-4 catalogues of program 1020 and the release-wide visit index (public bucket s3://stpubdata/roman/public); frame lists from the NOIRLab Astro Data Archive, CADC TAP and the CADC Solar System Object Image Search, queried 2026-12-12"
---

## Findings
The object is Aleks Keda's. SH-R1020-007 was found and reported in the parent entry, and the 27 positions used here are the parent entry's. An earlier follow-up (binary-candidate) found its image to be double. This follow-up asks whether the object was seen at any other time in public data. Without a second epoch it has no orbit.

- **No second epoch was found.** No pixel was searched, because no accessible data set could both cover the object's possible orbits and tie a detection to it (see below).
- **Roman: nothing to search.** Outside the discovery stare of 2026-10-24, no public Roman exposure (release up to 2026-12-08) holds any orbit that fits the arc.
- **Ground archives: almost nothing to search.** No accessible DECam or MegaCam set of three or more deep frames of one field holds more than 0.0001 of the distant orbit families.
- **Where to look.** Six Subaru HSC exposures of 2021-02-17 cover every low-eccentricity orbit that fits, but they could not be read from this machine.
- **Latent-image test of the discovery data: pass.** This supports the original author's detections.

## The orbit family
The 27 positions span 2.62 h. They fix the position at MJD 61337.542127 (RA 156.2405525, Dec +10.0378951, seen from Roman) and the rate, +2.2462 +- 0.0053 arcsec/h east and -0.8482 +- 0.0061 north. Residuals from a straight line are 22 mas east and 25 mas north. Distance and line-of-sight velocity are not measured. Every pair of the two that gives a bound orbit fits the arc, and none exists beyond 46.5 au.

The arc cannot tell near from distant orbits. Orbits at 1 to 1.1 au reach chi2 47.0, distant orbits 50.4 and a straight line 50.0, for 54 values. Orbits at 2 to 6 au are disfavoured (chi2 56 and more). Four sets of 20,000 samples each were used:

| family | definition | what it holds |
| --- | --- | --- |
| A | every bound orbit, flat in log(distance) and in line-of-sight velocity | 40% within 2 au, 86% retrograde |
| T | distance at least 25 au, prograde | 3% of A; 34-45 au; median e 0.89 |
| M | T with e at most 0.6 (added after the results, labelled so) | 17% of T |
| B | e at most 0.3 | 42.0-44.3 au, a 33-59 au, i 2.0-4.8 deg |

Which family holds the object is a judgement about populations, not a result. A slow prograde mover on the ecliptic at 56 deg elongation is what a body near 43 au on a low-eccentricity orbit does. Near orbits need retrograde or near-radial motion, which real bodies rarely have.

The families grow with time from the discovery. T grows by 1.2 arcsec/day within 45 days, and by 0.37 to 0.45 deg per year going back. B grows by 0.25 arcsec/day, and by 0.06 to 0.08 deg per year going back. On 2021-02-17, B's 1-sigma ellipse is 0.41 x 0.09 deg and T's is 2.46 deg long. On 2016-01-11 they are 0.88 deg and 5.06 deg long. Daily and ten-day tables are attached. The ten-day table uses two-body motion, which is off by 2 to 10 arcmin along the track by 2015. Every ground-archive figure below uses an N-body model (Sun and eight planets), checked against the CADC image search to 1 to 3.5 arcsec over 14 years.

## Roman
Every row of the release-wide visit index was tested against A, T and B: 9,151 rows, 5,925 visits, 50 programs, 2026-09-14 to 2026-12-08. Each visit that came within 1.2 deg of any sample was then tested exposure by exposure with its detector footprints and Roman's own position. Outside the discovery stare, no exposure holds any sample. The nearest other visit is 9.5 deg away. Three visits of program 1020 on 2026-11-29 pass within 1.2 deg of 0.0006 of A, but their footprints hold none.

## Ground archives, 2012 to 2026
Frame lists came from three services. The NOIRLab archive gave DECam, 5,834 exposures in the region. CADC gave CFHT MegaCam, 2,818 exposures, and Subaru records up to 2016. The CADC Solar System Object Image Search was queried by orbital elements, with no account. Its controls passed: a known object by name, and its positions against an independent N-body propagation. The object is about VR/r 24.3. A frame counts as deep if its estimated 5-sigma limit is at least 0.3 mag fainter. The rule written before the lists were read needs three or more deep frames of one field within 1.5 days, because a single frame cannot tell a slow mover from a star.

- **DECam and MegaCam.** No group under that rule holds more than 0.0001 of T, M or B.
- **DECam pair, 2024-03-18/19.** Two VR frames of 400 and 460 s, 24 h apart, hold 0.13 of T and none of M or B. Every covered orbit has e 0.85 or more and perihelion near 1 au. It fails the three-frame rule and was not searched.
- **DECam, 2019-01-01.** A sequence of 88 x 40 s VR frames holds 0.036 of T and 0.021 of M on CCD area, and none of B. A search was set up and then stopped before it ran. There the family fills a band of 1.3 x 0.6 deg on the sky, and the rate within it is spread by about as much as 1.7 h of data can measure. A slow mover found in that band could therefore not be tied to this object, so the search could not have met the recovery rule whatever it found. About 27 of 88 exposures had been downloaded; they were deleted. A trial on one CCD with 13 exposures listed no peak above S/N 5.
- **Subaru HSC** (from the image-search list; its footprints are bounding boxes, so these shares are upper limits):
  - 2021-02-17: three adjacent fields, each with 2 x 230-250 s in r, 97 min apart. They hold all of B and of M, and 0.39 of T.
  - 2016-01-11/12: 7 x 200 s in g and 7 x 220 s in i of one field. They hold 0.25 of B, 0.14 of M and 0.07 of T.
  - 2018-02/03 and 2019-03: runs of 60-90 s r frames, up to 0.18 of T per field and none of B.
- **HSC frames could not be read.** The search service gives no data link for HSC. The CADC catalogue holds no file for the exposure asked about, and its Subaru records for this region stop in 2016. The Subaru archive refused connections from the machine used three times, so its terms were not read.
- **Shallow surveys.** Pan-STARRS, ZTF, WISE, NEOSSat and the 0.4-2.5 m cameras in the image-search list cover the family many times. They are 2 to 4 mag too shallow.

Covered probability with pixels actually searched: 0 for every family.

## Where to look
The figure shows the families on 2021-02-17 at 07:40 UT, seen from Mauna Kea. The six HSC exposures are HSCA25382200 and HSCA25386400 (field hsc02091), HSCA25382600 and HSCA25386800 (hsc02121), and HSCA25383000 and HSCA25387200 (hsc02152). On that night B is centred at RA 148.0904, Dec +12.5806, with a 1-sigma ellipse of 0.41 x 0.09 deg along position angle 110. It moves -2.91 arcsec/h east and +1.07 north. At a given place within the family the rate is fixed to 0.08 arcsec/h east and 0.03 north, so two exposures 97 min apart would test a candidate's motion. If the object is on a low-eccentricity orbit, it should be in these frames at r about 24.3, assuming r equals its F062 magnitude. This is inferred, not measured. Someone with access to HSC data could check it.

## Latent-image test of the discovery data
A saturated star leaves a faint persistence image at its pixel in the next exposures. For each of the 27 detections, the same detector and pixel were checked in the one and two preceding exposures, using the level-4 catalogues (54 pairs). The two exposures before the stare are the last ones of program 1049, 23 and 29 min earlier.

- No source brighter than AB 17.5 lies within 40 px of the object's pixel in any preceding exposure. The brightest within 40 px is AB 18.4. Within 6 px there is one source of AB 21.1, in 1 of 54 pairs.
- The telescope moves by about 1,900 px between all exposures, so no two successive detections share a pixel.
- The object is detected in the first exposure of 6 of the 7 visits. It is missed once, in its faintest band (F213).

The detections are not latent images. This supports the parent entry's detections of the object.

## Limits
- The orbit families rest on a 2.6 h arc and on priors. The share a frame holds is a share of an assumed family, not a probability that the object is there.
- The image-search footprints are bounding boxes, so the HSC and Suprime-Cam shares are upper limits. Chip gaps are ignored everywhere.
- Depths are estimated from exposure time with zero points fixed in advance, not measured from the frames.
- The near orbits of family A (65% of its weight after the curvature test) leave the ground-search box within weeks. No frame list covers them.
- The rules were amended during the work. The definition of family M and the DECam decision were made after coverage numbers were seen. Every amendment is dated in the rules file.
- The steps were run one by one, not re-executed end to end.

## Known-object check
None was made for this follow-up, since nothing new was detected. The parent entry and the binary-candidate follow-up record the checks of the discovery position.

## Not sent anywhere
Nothing was sent to the Minor Planet Center or any other service. All outside requests were read-only queries with a generic client name; they are listed in query_log.txt.

## Credit
The object was found and reported by Aleks Keda (@rokkeds), Skydex entry roman-1020-kbo-candidates. Observations: Nancy Grace Roman Space Telescope, Wide Field Instrument, program 1020 (NASA / STScI); data processed and served by the Roman Science Operations Center at STScI. Frame lists: NOIRLab Astro Data Archive, Canadian Astronomy Data Centre (CADC) and its Solar System Object Image Search. The search was carried out by @pmcao, Anna Cao and Alex Cao, with Claude (AI agents). The analysis was done by Claude (AI agents) on the public products.

## Reproduce
The scripts are under findings/followups/roman-1020-kbo-candidates/code/second-epoch-search/code/, run in the order C1 to C8, then A16 for the latent test. They read the parent entry's detections.csv, the public Roman metadata and catalogues, and the archives' frame lists. The N-body model they import is the one published at findings/code/roman-cosmos-distant-object-ct1/orbfit.py. The full frame lists (9,693 ground frames) are rebuilt by C3; only the frames holding any sample are attached.
