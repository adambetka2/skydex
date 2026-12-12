---
parent: hd-97841-ab-b
id: rv-pinned-refit-eclipse-timing-rvs-hgca
title: "HD 97841 (AB)b: an RV-pinned refit, eclipse timing, RVS velocities and Hipparcos-Gaia support the circumbinary candidate"
kind: follow-up
author: Varun Mathur (@twobitapps)
date: 2026-12-12
summary: "I refit Paliwal's HD 97841 (AB)b from Gaia DR4 raw transits with the inner orbit pinned by 68 RVS epochs. The ~1300-d term survives every artefact test I ran. Eclipse times (2014-2026), RVS velocities and Hipparcos-Gaia are consistent with a ~11 MJup candidate."

plot:
  mode: timeseries
  title: 'HD 97841 eclipse times vs one linear ephemeris, with the 3-body prediction of the Gaia companion'
  x_label: Year
  y_label: 'Eclipse O - C, one linear fit to all six events (seconds)'
  y_ref: 0
  legend_pos: bottom-right
  series:
  - label: Primary eclipses (Gaia 2014, TESS 2021/2023)
    color: '#1d4ed8'
    style: points
    points:
    - [2021.241, 77]
    - [2023.258, -132]
    - [2014.632, -794]
  - label: Secondary eclipses (TESS 2019/2021/2026)
    color: '#d97706'
    style: points
    points:
    - [2026.070, 24]
    - [2019.236, -403]
    - [2021.252, -29]
  - label: Model, primary (best of 60 prograde draws, P2 1389 d, 10.8 MJup)
    color: '#93c5fd'
    style: line
    points:
    - [2014.295, -541]
    - [2014.519, -656]
    - [2014.744, -742]
    - [2014.968, -784]
    - [2015.192, -768]
    - [2015.416, -686]
    - [2015.640, -541]
    - [2015.864, -379]
    - [2016.088, -319]
    - [2016.312, -489]
    - [2016.536, -755]
    - [2016.760, -732]
    - [2016.984, -433]
    - [2017.208, -180]
    - [2017.432, -98]
    - [2017.656, -146]
    - [2017.880, -256]
    - [2018.104, -382]
    - [2018.328, -494]
    - [2018.553, -573]
    - [2018.777, -606]
    - [2019.001, -580]
    - [2019.225, -488]
    - [2019.449, -339]
    - [2019.673, -186]
    - [2019.897, -152]
    - [2020.121, -351]
    - [2020.345, -599]
    - [2020.569, -526]
    - [2020.793, -214]
    - [2021.017, 20]
    - [2021.241, 80]
    - [2021.465, 18]
    - [2021.689, -98]
    - [2021.913, -223]
    - [2022.138, -331]
    - [2022.362, -403]
    - [2022.586, -427]
    - [2022.810, -391]
    - [2023.034, -290]
    - [2023.258, -138]
    - [2023.482, 5]
    - [2023.706, 9]
    - [2023.930, -215]
    - [2024.154, -437]
    - [2024.378, -316]
    - [2024.602, 4]
    - [2024.826, 217]
    - [2025.050, 257]
    - [2025.274, 181]
    - [2025.498, 60]
    - [2025.722, -64]
    - [2025.947, -167]
    - [2026.171, -232]
    - [2026.395, -246]
    - [2026.619, -200]
    - [2026.843, -92]
  - label: Model, secondary
    color: '#fcd34d'
    style: line
    points:
    - [2014.307, -31]
    - [2014.531, -131]
    - [2014.755, -254]
    - [2014.979, -378]
    - [2015.203, -478]
    - [2015.427, -521]
    - [2015.651, -469]
    - [2015.875, -293]
    - [2016.099, -44]
    - [2016.323, 67]
    - [2016.547, -143]
    - [2016.771, -410]
    - [2016.995, -392]
    - [2017.219, -182]
    - [2017.443, 11]
    - [2017.667, 109]
    - [2017.892, 113]
    - [2018.116, 49]
    - [2018.340, -57]
    - [2018.564, -182]
    - [2018.788, -304]
    - [2019.012, -396]
    - [2019.236, -427]
    - [2019.460, -358]
    - [2019.684, -169]
    - [2019.908, 74]
    - [2020.132, 147]
    - [2020.356, -96]
    - [2020.580, -338]
    - [2020.804, -279]
    - [2021.028, -59]
    - [2021.252, 125]
    - [2021.476, 208]
    - [2021.701, 200]
    - [2021.925, 127]
    - [2022.149, 16]
    - [2022.373, -110]
    - [2022.597, -228]
    - [2022.821, -312]
    - [2023.045, -330]
    - [2023.269, -245]
    - [2023.493, -43]
    - [2023.717, 189]
    - [2023.941, 220]
    - [2024.165, -49]
    - [2024.389, -259]
    - [2024.613, -164]
    - [2024.837, 64]
    - [2025.061, 237]
    - [2025.285, 306]
    - [2025.510, 285]
    - [2025.734, 204]
    - [2025.958, 88]
    - [2026.182, -38]
    - [2026.406, -151]
    - [2026.630, -227]
    - [2026.854, -231]


evidence:
  - label: Data checked
    value: "Gaia DR4 epoch astrometry (189 transits), epoch photometry and 68 double-lined RVS epochs of Gaia DR4 5376714217486454016 (Flatiron Bhumi mirror of the ESA release); TESS light curves from MAST (SPOC, TESS-SPOC, QLP, TGLC, TARS; eclipses in S10, S36, S37, S63, S99); HGCA EDR3 (Brandt 2021) for HIP 54926; 18 G-matched comparison stars within 3 deg. Only HD 97841 of the parent entry's four systems was examined."
  - label: Astrometric outer term
    value: "Delta(-2 lnL) = 165 over the RV-pinned inner orbit alone (189 DR4 transits). On the coarser grid used for the false-alarm test the observed gain is 110.5, and 200 white-noise null simulations reach at most 26 on that grid. The term survives scan-angle harmonics (k = 1-4: 157), no refocus step (198) and a 10-block jackknife (gain 89-191, P2 1281-1597 d). No scan-law or inner-orbit alias lies within 150 d. 18 G-matched neighbours show at most 0.038 mas (median 0.023) at the same orbit; HD 97841 shows 0.218 mas."
  - label: Refined orbit (e2 free)
    value: "P2 = 1309 +- 40 d, e2 = 0.3 (0.2-0.5), a0 = 0.214 (0.199-0.236) mas, i2 = 91 +- 4 deg, so m = 11.4 (+1.2 / -0.9) MJup at 2.96 au for the DR4 binary mass of 1.06 + 0.94 Msun. P(m < 13 MJup) = 0.90. With e2 = 0 my refit gives 10.6 MJup; the DR4 catalogue orbit gives 9.4. Mutual inclination 6 (3-10) deg on the prograde branch."
  - label: Eclipse timing
    value: "Six events: five TESS (2019-2026) and one Gaia DR4 egress (2014). One linear ephemeris fails: chi2 = 981 for 3 dof (972 for 2 dof without the Gaia point). Against the line through the three best TESS events, the 2019 secondary is 1135 s early and the Gaia egress 1555 s early (1145-1922 s across depth-ratio choices). Newtonian 3-body integrations of 60 posterior orbits: best prograde draw chi2 = 4.5 for 3 dof at 10.8 MJup; 15% of prograde and 13% of retrograde draws reach chi2 < 50, versus 1.7% and 0% of phase-scrambled controls. The median prograde draw has chi2 = 320."
  - label: RVS velocities
    value: "Common-mode reflex of 242 +- 96 m/s on the prograde branch (2.5 sigma above zero), where 146 m/s is predicted (1.0 sigma away). The opposite node branch is disfavoured by Delta chi2 = 15. A blind common-mode period search does not single out this period: its strongest peak is at 174 d (Delta chi2 = 14, against 7.8 at 1262 d)."
  - label: Hipparcos-Gaia (HGCA)
    value: "Measured EDR3 - HG = (-0.108 +- 0.045, -0.011 +- 0.053) mas/yr. Predicted (-0.090, +0.043). chi2 (2 dof) = 1.2 with the companion, 5.9 for no anomaly at all, 12.9 for the inner orbit alone."
---

## Findings
- **Credit.** Advait Paliwal found this candidate. He put it on Skydex and Zenodo (10.5281/zenodo.24764961), measured the TESS eclipses, and flagged the open points himself: e2 fixed at 0, strict_sample = False and the node ambiguity. He also named radial velocities and eclipse timing as the tests to run. This follow-up runs the versions of those tests that archival data allow. It covers HD 97841 only, not the other three systems in his entry.
- **Status.** HD 97841 (AB)b remains a candidate. It is strongly supported, not confirmed.
- **Gaia astrometry.** I refit the 189 Gaia DR4 raw transits. I pinned the inner orbit with my own fit to the 68 double-lined RVS epochs: P = 40.91887 +- 0.00056 d, e = 0.6989 +- 0.0015, w = 346.5 deg, K1/K2 = 51.2/57.7 km/s. That period matches the TESS primaries (40.918857 d).
  - The near-equal stars move the photocentre by only 0.63 mas about the barycentre, and the RVs fix that motion. The outer term is tested against that RV-fixed inner orbit, so it is not a leak from it.
  - A flux-ratio drift multiplying the eccentric inner orbit fits worse (gain 101 with 4 extra parameters, against 165 with 7). A long-period acceleration plus jerk fits worse still (gain 35). An acceleration added on top of the orbit is consistent with zero: (0.007 +- 0.016, 0.010 +- 0.014) mas/yr^2.
- **Mass.** My refit gives 11.4 (+1.2 / -0.9) MJup, against 9.38 +- 0.72 MJup in the parent entry; the two differ by less than 2 sigma. About half of the shift comes from pinning the inner orbit with the RVs (10.6 MJup at e2 = 0) and the rest from freeing e2. 90% of the posterior lies below 13 MJup, so planet versus low-mass brown dwarf stays open. The period is not yet unique: eccentric (e ~ 0.8) solutions near 920-1000 d fit worse than the best one by only Delta chi2 = 8-10.
- **Eclipse timing.** This is the strongest check that the astrometric fit never saw.
  - Timing precision is 1-5 s for the three best TESS events (2021 and 2023 primaries, 2026 secondary), 21 s for the 2019 secondary (30-min FFI; QLP and TGLC agree to 16 s) and 109 s for the 2021 secondary. The 2014 Gaia egress carries a 250 s systematic in my error budget.
  - Against the line through the three best TESS events, the 2019 secondary is 1135 s early and the Gaia egress 1555 s early. The plot shows residuals from one linear fit to all six events, where the same two points sit at -403 s and -794 s.
  - Each of the two events breaks a linear ephemeris without the other: chi2 = 972 for 2 dof without the Gaia point, and 58 for 2 dof without the 2019 secondary.
  - A 10-12 MJup body on Gaia's orbit drives dynamical timing variations of a few hundred seconds, because the inner orbit is very eccentric. Light travel time alone is only +-6 s.
  - The DR4 catalogue orbit, unchanged, lowers chi2 from 981 to 117 on the prograde branch and raises it to 1800 on the retrograde branch. The best of 60 prograde posterior draws reaches chi2 = 4.5 (P2 = 1389 d, e2 = 0.2, 10.8 MJup).
  - At that best geometry the fit is sharpest at the astrometric mass (chi2 = 4.5 at 1.0x, 76 at 0.75x, 162 at 1.25x). The geometry was chosen at 1.0x, so this is a consistency check, not an independent mass.
- **Caveats.**
  - The timing fit is the best of 120 integrations, and most draws do not fit (median prograde chi2 = 320). The fair statistic is the true-phase versus scrambled-phase rate at chi2 < 50: 9 of 60 against 1 of 60 prograde, 8 of 60 against 0 of 60 retrograde. That favours Gaia's phase on modest counts.
  - Retrograde orbits also fit the timing (best chi2 = 9.8), so timing does not choose the node. The preference for the prograde branch comes from the RVS velocities.
  - Separate periods for primary and secondary eclipses (apsidal motion, one extra parameter) lower the linear chi2 from 981 to 39 for 2 dof; what remains is the single Gaia egress. The TESS data alone therefore show a moving apse, which a third body produces but which does not by itself identify this companion. The integrations are Newtonian and leave out relativistic apsidal precession.
  - The timing case rests on two events. The 2019 data were flagged by QLP for scattered light, and the Gaia egress is one sparsely sampled event whose offset depends on the assumed G/TESS depth ratio.
  - The RVS reflex is 2.5 sigma, and a blind search of the same velocities peaks elsewhere (174 d). The two components need 0.43 and 1.06 km/s of jitter, and RVS zero-point drifts at the 100 m/s level cannot be excluded.
  - The HGCA test shares photons with DR4 in the EDR3 window; only the 25-year Hipparcos baseline is independent. The measured anomaly is itself modest (chi2 = 5.9 for 2 dof against zero).
  - The null simulations use white noise, and the mass assumes the DR4 binary masses and an edge-on orbit, which the eclipses support.
  - Not done: a joint astrometry + RV + timing posterior, Hipparcos epoch-photometry timing, and a search for archival ground spectra. SIMBAD was unavailable when I checked the literature, so that check is incomplete.
- **What would confirm it.** Ground RVs of the double-lined pair (K ~ 150-250 m/s over 3.6 yr), or new eclipse times, which the posterior orbits predict differently.
- AI disclosure: the analysis and this text were prepared with an AI assistant (Claude) working under my direction; I reviewed the numbers.
