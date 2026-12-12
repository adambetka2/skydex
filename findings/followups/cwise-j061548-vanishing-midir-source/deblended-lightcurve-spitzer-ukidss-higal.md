---
parent: cwise-j061548-vanishing-midir-source
id: deblended-lightcurve-spitzer-ukidss-higal
title: "Still detected: deblended W2 fades from 12.51 (2010) to 16.28 +/- 0.19 (2022-24); archives favour an embedded YSO ending an outburst"
kind: follow-up
author: Varun Mathur (@twobitapps)
date: 2026-12-12
summary: "Follow-up to Marce Coll's discovery. Forced deblended WISE photometry: W2 12.51 (2010-03), 13.11 (2010-09), stepped fade to 15.3-15.5 in 2019-20 and 16.28 +/- 0.19 in 2022-24 (5.7 sigma, statistical). UKIDSS K detected; cold Hi-GAL clump at 7 arcsec. Most likely an embedded YSO."
# reproduce block disabled until the files are staged under findings/followups/<parent>/code/<slug>/ (see referee notes)
# reproduce:
#   command: bash findings/followups/cwise-j061548-vanishing-midir-source/code/deblended-lightcurve-spitzer-ukidss-higal/run_all.sh
#   files:
#     - path: findings/followups/cwise-j061548-vanishing-midir-source/code/deblended-lightcurve-spitzer-ukidss-higal/forced_phot.py
#       label: Forced multi-source PSF photometry on WISE/NEOWISE L1b cutouts (GLIMPSE360 positions, unWISE PSF, per-frame catalogue calibration, control-position null and injections)
#     - path: findings/followups/cwise-j061548-vanishing-midir-source/code/deblended-lightcurve-spitzer-ukidss-higal/lightcurve_visits.csv
#       label: Per-visit W1/W2 (2010-2024) for the target, the 8.5 arcsec N star (control) and the 8.7 arcsec E red source
#     - path: findings/followups/cwise-j061548-vanishing-midir-source/code/deblended-lightcurve-spitzer-ukidss-higal/summary.json
#       label: All key numbers (late stack, null and injection tests, Spitzer, UKIDSS, Hi-GAL, energetics)
#   data_inputs: "IRSA IBE WISE/NEOWISE L1b cutouts; IRSA TAP GLIMPSE360, Hi-GAL 360 clumps, PACS ESL, WISE single-exposure source tables; IRSA SIA spitzer_sha; WSA UKIDSSDR11PLUS SQL; unTimely W2 (NERSC); VizieR/SIMBAD CfA mirrors; Gaia DR3 GSP-Phot"
plot:
  mode: timeseries
  x_label: Year
  y_label: Vega magnitude (forced, deblended)
  invert_y: true
  series:
    - label: "W2 4.6um forced deblended (this work)"
      color: "#257de0"
      style: line+points
      points:
        - [2010.210, 12.510, 0.022]
        - [2010.734, 13.111, 0.025]
        - [2014.220, 13.935, 0.049]
        - [2014.745, 14.001, 0.083]
        - [2015.203, 13.876, 0.085]
        - [2015.735, 14.614, 0.199]
        - [2016.186, 14.678, 0.122]
        - [2016.740, 15.143, 0.171]
        - [2017.187, 15.064, 0.133]
        - [2017.737, 15.115, 0.158]
        - [2018.169, 15.427, 0.193]
        - [2018.735, 15.393, 0.341]
        - [2019.166, 15.462, 0.239]
        - [2019.740, 15.467, 0.250]
        - [2020.163, 15.275, 0.210]
        - [2020.736, 15.329, 0.194]
        - [2021.168, 15.936, 0.284]
        - [2022.165, 16.195, 0.349]
        - [2023.736, 15.999, 0.348]
    - label: "W1 3.4um forced deblended (this work)"
      color: "#f47230"
      style: line+points
      points:
        - [2010.210, 14.871, 0.072]
        - [2010.735, 15.484, 0.090]
        - [2014.220, 16.775, 0.264]
        - [2015.203, 16.390, 0.221]
    - label: "Spitzer [4.5] / [3.6] GLIMPSE360 2010-05-03"
      color: "#6a4ce2"
      style: points
      points:
        - [2010.336, 13.269, 0.037]
        - [2010.336, 14.645, 0.054]
    - label: "UKIDSS GPS K"
      color: "#00b894"
      style: points
      points:
        - [2010.003, 18.272, 0.173]
        - [2012.250, 17.372, 0.096]
images:
  figure: findings/followups/cwise-j061548-vanishing-midir-source/assets/deblended-lightcurve-spitzer-ukidss-higal/lightcurve.webp
  figure_caption: "Forced deblended W1/W2 per visit (filled; open = 3-sigma limits), Spitzer [3.6]/[4.5] 2010-05-03, UKIDSS K 2010-01-02 and 2012-04-02, Coll's unWISE W2 (x), and the steady N star (grey line)."
coords:
  ra_deg: 93.953470
  dec_deg: 16.586985
evidence:
  - label: Deblended W2 light curve
    value: "12.51 +/- 0.02 (2010-03-19) -> 13.11 +/- 0.03 (2010-09-27) -> ~13.9-14.0 (2014-15) -> ~14.6 (2015.7-16.2) -> ~15.1-15.5 (2016.7-2020.7, every visit detected) -> W2 = 16.28 +/- 0.19 (2022-24 stack)"
  - label: Late-epoch detection and tests
    value: "2022-24 stack: 23.2 +/- 4.1 DN = 5.7 sigma (T/N = 0.065 +/- 0.012); control position 8.36 arcsec from N: +1.0 +/- 3.9 DN in the same 2022-24 frames (-2.1 +/- 2.0 DN over all NEOWISE epochs; chi2/frame 0.84); injections recovered 97 +/- 3% (W2 = 15.0) and 91 +/- 9% (W2 = 16.25). Statistical only: the late flux is 6-7% of the N star and the control lies at a different position angle"
  - label: Spitzer GLIMPSE360
    value: "Epoch 2010-05-03/04, six weeks after the first WISE visit. Point source (sigma 0.96-1.02 arcsec = stars), no EGO emission. [4.5] = 13.27, ~0.56 mag below the March W2 after an estimated colour term of ~-0.2 mag"
  - label: UKIDSS GPS (DR11PLUS)
    value: "Detected: K = 18.27 +/- 0.17 (2010-01-02), 17.37 +/- 0.10 (2012-04-02); J, H undetected 2010. K was 0.9 mag brighter in 2012 than in 2010-01 (the two K epochs do not coincide with WISE visits)"
  - label: Herschel Hi-GAL
    value: "Clump HIGALBM194.1644-0.1095 at 7.2 arcsec: T = 8.3 K, F250 1.83 Jy, 70um < 0.082 Jy (5 sigma, 2009-10-12); chance of a random position this close 4.8e-4 (37.9 clumps per deg2)"
  - label: Independent check
    value: "unTimely per-epoch W2 catalogue lists the source at all 16 epochs 2010.2-2020.7: 12.53, 13.10, 13.9-14.0, 14.6-14.7, 15.0-15.4, then 15.5-16.0 in 2019-20 (0.2-0.5 mag fainter than the forced fits)"
  - label: Classification (judgement, not computed)
    value: "Most likely an embedded YSO: ~88% (outburst decline ~65%, extinction ~8%, other ~15%); dusty transient ~8%; background AGN/TDE echo ~3%; AGB ~1%"
---

## Findings
- Credit and priority: Marce Coll (@MarceColl) discovered this source and its fade with a pixel-difference search (Skydex, 2026-12-11), noticed that it may already have been fading between March and October 2010, and asked for the Spitzer, Herschel and deep K checks reported here. This follow-up adds archives and deblended photometry; it does not re-claim the object. Our preferred reading is the first of the two Coll proposed.
- Deblended photometry. Every WISE/NEOWISE single exposure (445 W1/W2 (plus 24 W3/W4) frames after cuts, 2010-2024) was fitted with all GLIMPSE360 sources within 100 arcsec forced at their 2 arcsec Spitzer positions (unWISE PSF; per-frame calibration against the same frame's single-exposure catalogue). The N star (8.5 arcsec away at the GLIMPSE360 positions; 8.36 arcsec in the parent) reads W2 = 13.20-13.36 in every visit (Spitzer [4.5] = 13.22).
- The fade has a fast start and steps: W2 = 12.51 +/- 0.02 on 2010-03-19, 13.11 +/- 0.03 on 2010-09-27 (0.60 mag fainter in the same band, confirming the early fade Coll suspected), a plateau at ~13.9-14.0 in 2014-15, a step to ~14.6 in 2015.7-16.2, ~15.1-15.5 in 2016.7-2020.7, ~15.9 in 2021.2. Annual coadds, as used in the parent, average over these features. There are no WISE data between 2010.7 and 2014.2.
- Still detected. Coll's W2 > 16.23 limits for 2019-24 are measured against a 2021-24 template, so they cannot register flux that is still present in the template. In 2019-20 the forced fits detect the source at every visit at W2 = 15.28-15.47, and the independent unTimely (crowdsource) catalogue lists it at every epoch through 2020.7, at W2 = 15.5-16.0 in 2019-20. The two reductions differ by 0.2-0.5 mag there, so the 2019-20 brightness is 15.3-16.0 depending on the reduction. The 2022-24 forced stack gives W2 = 16.28 +/- 0.19 (5.7 sigma, statistical), while the same fit at an empty control position 8.36 arcsec from the N star gives +1.0 +/- 3.9 DN in the same frames (-2.1 +/- 2.0 DN over all NEOWISE epochs; chi2/frame 0.84). The 2022-24 detection is probable rather than confirmed: its flux is 6-7% of the N star's, only two of the five 2022-24 visits reach 3 sigma on their own, and the control position is west of N while the target is south of it, so asymmetric PSF wings are not fully tested. Taking the stack at face value, the total fade from March 2010 is about 3.77 mag (about 32 times), compared with the parent's lower limit of > 3.44 mag.
- Spitzer GLIMPSE360 was observed on 2010-05-03/04 (IRSA SHA, PID 61071), six weeks after the first (brightest) WISE visit. The source is point-like in IRAC; [3.6] = 14.65, [4.5] = 13.27, about 0.56 mag below the March W2 after an estimated colour term, so most of the 2010 drop had happened by May. A second very red source sits 8.7 arcsec E ([3.6]-[4.5] = 1.54; W2 varies between 13.67 and 14.95 in the same fits, and it is modelled in every fit).
- UKIDSS GPS DR11PLUS detects the source (the DR6 copy checked in the parent does not list it): K = 18.27 +/- 0.17 on 2010-01-02 and 17.37 +/- 0.10 on 2012-04-02. K was 0.9 mag brighter in 2012 than in January 2010, while W2 fell from 12.51 (2010-03) to 13.9 (2014). This argues against a pure extinction increase as the cause of the fade, but it does not rule one out: the K epochs do not coincide with WISE visits, and the January 2010 epoch may predate the outburst.
- Herschel: a cold (8.3 K), 70 um-dark Hi-GAL 360 clump lies 7.2 arcsec away (PACS map 2009-10-12). The chance of a random position falling this close to a clump at this longitude is 4.8e-4. The 70 um limit (< 0.082 Jy) is 1.6-2.6x below what a rising (Class I) SED with the March 2010 22 um flux would give (73 mJy, under the limit, for a flat SED), which suggests that the outburst began after October 2009. That argument is weaker than it looks: the limit is quoted at the clump position, 7 arcsec from the source, and it assumes the SED keeps rising beyond 22 um.
- Energetics: the source is projected on cloud [MML2017] 3738 (kinematic distance 0.75 kpc); Gaia extinctions rise between 0.6 and 2 kpc. The distance is assumed, not measured, and luminosity scales as its square. At 1 kpc the March 2010 3.4-22 um luminosity is 0.08 L_sun (0.04-0.31 for 0.75-2 kpc), as expected for a low-luminosity protostar. A V1309-Sco-like merger two years after eruption (350 L_sun in AllWISE) would need d ~ 67 kpc; a dusty AGB star (M_W2 <= -6) would need ~50 kpc. A low-energy merger remnant like V4332 Sgr (matching flux at ~5 kpc) is not excluded by energy alone.
- Literature: we found nothing earlier on this source in SIMBAD (36 arcsec), ADS full text (8 name variants; control query 17 hits), Zenodo or OpenAlex, checked 2026-12-11/12. SPICY does not cover l = 194, so the SPICY non-detection carries no information.
- Classification: most likely an embedded YSO (~88%), and within that most likely the end of an accretion outburst that began between 2009-10 and 2010-03 (~65%); dusty transient ~8%, background obscured AGN or TDE echo ~3%, AGB ~1%. These odds are judgement, not a computation, and both of Coll's interpretations remain open until a spectrum is taken. Decisive next step: a near/mid-IR spectrum (CO, H2O ice, H2) or a deep K epoch now.
- Caveats: the PSF model is the unWISE one, symmetrised and held constant over the focal plane; the W1 control position shows a -11.5 +/- 2.3 DN bias over all NEOWISE epochs (W1 points fainter than ~16.5 carry ~0.3 mag systematics; W2 shows none); ~11% of NEOWISE frames were not fetched because of IRSA 503 errors (visits keep 6-14 usable frames); the 2010 W3/W4 calibration is assumed (+/- 0.10 mag), and our W4 (6.39) is 0.5 mag brighter than the parent's (6.93); the W2 vs [4.5] comparison uses an estimated colour term of ~-0.2 mag, which strong 4.6 um CO emission would change; the Herschel maps and UKIDSS images themselves were not inspected (catalogue values only).
- AI disclosure: analysis code, archive queries and this text were produced with an AI agent (Claude, Anthropic) under the author's direction.
