---
id: nearby-nova-xray-links
name: M81N 2020-03b
batch_count: 2
short_description: "Two possible novae line up with later soft X-ray sources"
claim: "M81N 2020-03b and M31N 2012-08a have candidate counterparts in existing XMM and Chandra observations, respectively."
claim_type: link
kind: candidate post-nova X-ray associations
moving: false
discoverer: "@Legionof7"
discovered_date: "2026-12-12"
viewer: data-plot
images:
  cutout: findings/assets/nearby-nova-xray-links/m81.webp
  cutout_label: "M81 · XMM EPIC, Oct–Nov 2020 · 0.2–0.5 keV, smoothed counts · north up, east left"
  fov_arcsec: 88
coords:
  ra_deg: 149.04366666666664
  dec_deg: 69.04091666666666
  epoch_mjd: 58930.95
identifiers: ["M81N 2020-03b", "PNV J09561048+6902273", "5XMM J095610.4+690227", "M31N 2012-08a", "PNV J00425909+4116118", "2CXO J004259.0+411611"]
viewer_data:
  plot:
    mode: scatter
    x_label: "Days after optical discovery in M81"
    y_label: "pn net counts/ks, 0.2–0.5 keV"
    series:
      - label: "M81 · Medium filter"
        points: [[236.45696759240673,3.793462275581655,0.808130791533348],[238.4450347220336,3.4896671608663956,0.5251979728355786],[1459.076331018332,0.6381678726235283,0.324724457295551]]
summary_rows:
  - {label: M81 optical to XMM, value: "0.44″"}
  - {label: M31 optical to Chandra, value: "0.16″"}
reproduce:
  command: "OPENBLAS_NUM_THREADS=1 python3 findings/code/nearby-nova-xray-links/survey.py"
  files:
    - findings/code/nearby-nova-xray-links/catalog.csv
    - findings/code/nearby-nova-xray-links/survey.py
    - findings/code/nearby-nova-xray-links/registration.py
    - findings/code/nearby-nova-xray-links/links.py
    - findings/code/nearby-nova-xray-links/plates.py
    - findings/code/nearby-nova-xray-links/inputs.sha256
    - findings/code/nearby-nova-xray-links/optical.csv
    - findings/code/nearby-nova-xray-links/controls.csv
    - findings/code/nearby-nova-xray-links/xmm.csv
    - findings/code/nearby-nova-xray-links/csc.csv
    - findings/code/nearby-nova-xray-links/visits.csv
    - findings/code/nearby-nova-xray-links/images.csv
    - findings/code/nearby-nova-xray-links/pn_events.csv
    - findings/code/nearby-nova-xray-links/acis.csv
    - findings/code/nearby-nova-xray-links/neighbors.csv
    - findings/code/nearby-nova-xray-links/positions.csv
    - findings/code/nearby-nova-xray-links/pn_anchors.csv
    - findings/code/nearby-nova-xray-links/aliases.txt
  data_inputs: "Pietsch MPE, Shafter SDSU nova lists; 5XMM-DR15, CSC 2.2, XMM PPS and ACIS level 2, Gaia DR3, 4XMM, NED and SIMBAD."
credit:
  observed_by: "Ondrejov 0.65 m telescope, XMM-Newton and Chandra observing teams"
  measured_by: "Hornoch et al.; Hornoch and Kusnirak; Pietsch and Shafter compilations; XMM SSC and Chandra Source Catalog; independent event and image photometry here"
  found_by: "Original discovery teams for the optical and X-ray detections; @Legionof7 (AI-assisted search for candidate associations)"
data:
  survey: "Optical nova catalogs, EPIC, Chandra ACIS"
  release: "5XMM-DR15, CSC 2.2, public archive products retrieved 2026-12-12"
  usage_rules: "Derived measurements and images. This research has made use of data obtained from the 5XMM serendipitous source catalogue compiled by the XMM-Newton Survey Science Centre, the XMM2ATHENA project and in collaboration with the XMM-Newton SOC."
known_check:
  date: "2026-12-12"
  sources: ["Skydex 31b5ec7", "ATel 13584 and 4301", "MPE", "SDSU", "Rochester extragalactic nova lists", "Henze et al. 2014 Table 9", "Vulic et al. 2016", "NED names and cone", "SIMBAD references", "Gaia DR3", "4XMM-DR13", "5XMM-DR15", "CSC 2.2", "OpenAlex and targeted literature searches"]
  result: "All four detections are known. No explicit prior association located in those sources. The page centers on M81. A separate Skydex cone check covered M31. The M31 TNS query returned HTTP 403; TNS and unpublished candidates are not cleared. No priority claim."
reported_to: "not yet"
---

## Evidence

I crossmatched 1,154 optical eruption records from 1995–2024, including suspects and repeat eruptions, with X-ray catalogs: 226 in [M81](https://www.mpe.mpg.de/~m31novae/opt/m81/M81_table.html), 49 in [M33](https://ashafter.sdsu.edu/m33_nova_table.html) and 879 in [M31](https://ashafter.sdsu.edu/m31_nova_table.html). I found 94 pairs within 6″ of 5XMM and 118 within 3″ of CSC. These are two different exploratory screens, not a single complete selection.

The XMM search required at least two soft visits (0.2–0.5 keV flux/error ≥3, HR1 <0) between days 90 and 3,652.5, the strongest with soft flux/error ≥5 and HR2 ≤−0.5, and no pre-discovery ratio ≥3 with a measured baseline. At 6″ this left two pairs against 19 total in 1,000 shifted searches and one reversed-time pair. Only M81 survived within 1″, against one shifted match.

The Chandra search used two hardness ratios below −0.9 and an offset within 1″. The M31 candidate was the only such M31 match. Of 1,000 shifted M31 catalogs, 58 had at least one such match within 1″ (67 pairs in total), and five had one within 0.25″. The shifts move each galaxy's optical positions together by 15–45″. Cuts followed inspection. These local controls do not give a calibrated false-positive rate.

Of 72 known [Henze et al. X-ray novae](https://doi.org/10.1051/0004-6361/201322426) in the optical sample, 56 had positional matches but none passed all XMM cuts. The search misses most known systems, especially when cadence is poor. It cannot bound incidence.

## Measured

**M81N 2020-03b.** [ATel 13584](https://www.astronomerstelegram.org/?read=13584) reports a probable nova, magnitude 19.9 ± 0.15 on 2020 March 22.952 UT, undetected to 21.9 the previous night. The catalog position lies 0.444″ from 5XMM J095610.4+690227 (error radius 0.967″, flag 1). At the optical position in 0.2–0.5 keV pipeline images, I used a 15″ aperture and a 25–40″ background annulus scaled by exposure maps.

| Visits | Source aperture | Expected background |
| --- | ---: | ---: |
| 15 before, through day −5 | 84 | 97.0 |
| 7 on days +209 to +246 | 178 | 37.5 |
| 1 on day +1,459, outside the discovery catalog | 21 | 15.6 |

The middle group includes pn 92/12.7, MOS1 63/12.1 and MOS2 23/12.7. An 8″ core gives 96/10.6. The graph isolates three Medium-filter pn exposures; it uses median aperture exposure and counting errors, without a PSF correction. The Nov 16 visit has partial coverage. The rate fell from 3.49 ± 0.53 counts/ks then to 0.64 ± 0.32 in March 2024. A nearby known soft control remained bright.

Unflagged pn singles split 29+22 and 35+29 across the two November observations, compared with 9.7 and 8.3 background in total per visit. No offset aperture had more than 18 counts. Cutting bins with ≥40 clean 10–12 keV singles per 100 s leaves 41/5.3 and 49/6.7; the 2024 data still give 19/7.2. At all six centroid settings in each November visit, a translation using 9 and 15 isolated Chandra anchors puts the centroid closer to the nova than to [PR95] 50392, a possible cluster 3″ north. At the widest kernel the first visit is nearly tied. Neither the pn PSF nor the field scatter resolves that neighbor. The 2024 position depends strongly on flare filtering.

Gaia DR3 1070469956570019584 lies 3.00″ from the optical position, near the possible cluster. The slim version of 4XMM-DR13 also lists J095610.7+690226 at 1.69″. The XMM catalogs share observations and do not count as independent detections.

**M31N 2012-08a.** [ATel 4301](https://www.astronomerstelegram.org/?read=4301) reports an apparent nova at 00h42m59.09s +41°16′11.8″, August 9.088 UT. Using the rounded SDSU position, 2CXO J004259.0+411611 is 0.160″ away (catalog semimajor error 0.318″). The long portion of [Chandra 14196](https://cxc.cfa.harvard.edu/cdaftp/byobsid/6/14196/primary/) at about day +81 has 90 events at 0.3–1 keV in 2″ against 1.5 expected from 3–7″, split 53 and 37. Only 3/1.9 at 1–7 keV. A blind detector search recovered a peak within 0.26″. One offset includes a bright source 10.6″ away. Earlier ACIS observations at days −39, +6 and +8 have 1, 2 and 7 soft counts. Detector and grating changes preclude claiming a later turnoff. NED lists five X-ray aliases including [Vulic et al. 2016](https://doi.org/10.1093/mnras/stw1523) source 564, whose Match column is blank. No nova name appeared among those aliases.

Repeating the count at the sexagesimal ATel position gives a 0.143″ offset and the same 90 source-aperture counts. One additional event falls inside the background annulus, raising the estimated background to 1.6. The [2012 nova archive](https://rochesterastronomy.org/sn2012/novae.html#NM311208a) also identifies ATel 4301, whereas the SDSU row cites 4266, a different eruption.

## Inferred

Soft emission after optical brightening is consistent with a hot white dwarf after a nova. Neither eruption is spectroscopically established here. The data show fading in M81, not disappearance. Neither timing nor positions exclude another variable system along the line of sight.

## Confidence

The X-ray excesses are credible. The physical associations and priority remain unconfirmed. M81 has repeated detections. M31 has the sharper position but relies heavily on one observation.

## Left out

M33N 2019-01a passes the broad XMM screen but is 3.73″ away in a crowded field, with no measured fade. A soft source near M81N 2001-01g was [already present](https://arxiv.org/abs/astro-ph/0203487) before discovery. M31N 2012-08a falls outside the XMM time cut. The checker cannot clear both hosts from one coordinate. The dated telegrams take precedence over rounded catalog dates and miscited links.

## Open questions

Check the cross-identifications in original papers and transient registries. Independently reduce the frames, separate nearby sources with the instrumental point-spread function, and derive response-matched limits and injection recovery.

## Reproduce

Use Python 3.13 with NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2, Astropy 8.0.3, requests 2.34.2, matplotlib 3.11.2 and Pillow 13.0.0. From an empty working directory named `galaxies`, execute `survey.py`, `registration.py` and `links.py` by path. From its parent run `plates.py --m81-only` by path. The M81 stamp uses a Gaussian σ of 3.2″ and includes all exposed cameras for the active visits. Compare the downloaded input manifest with the frozen copy; live rosters may change. This work uses the Chandra Data Archive, XMM-Newton observations, HEASARC, VizieR, SIMBAD and NED.

## Corrections

None.
