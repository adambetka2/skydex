---
id: wdj1203-0351-dark-compact-companion-candidate
name: "WDJ120327.24−035150.56 B (dark compact companion candidate, ≥ 0.7 M☉)"
batch_count: null
short_description: "Candidate dark compact companion of at least 0.7 solar masses on a 9+ yr orbit around a cool white dwarf ~93 pc away"
claim: "The cool DA white dwarf WDJ120327.24−035150.56 (Gaia DR3/DR4 3600784101453881088, 90–98 pc) is a candidate astrometric binary. Its Gaia DR4 epoch astrometry shows non-linear motion, and Pan-STARRS1 positions from 2010–2014 confirm independently that it does not move on the DR4 straight line. A dark or faint companion of at least ~0.7 M☉ (3σ; 0.7–1.1 M☉ depending on the Pan-STARRS1 frame and the primary mass) is needed, so the companion is a compact object: a white dwarf, neutron star or black hole. The data set no upper limit on its mass. The best-fitting period is ~10–15 yr, at least ~9 yr at 3σ, and longer periods with heavier companions are not excluded."
claim_type: new discovery
status: candidate
kind: white-dwarf-companion-candidate
moving: false
discoverer: "Sam Shapley (@samshapley)"
discovered_date: "2026-12-12"
viewer: data-plot
images:
  cutout: null
  fov_arcsec: 36
  survey: legacy
  blink_surveys: ["ps1", "legacy", "unwise"]
  scale_label: '10" (~930 AU at 93 pc); nearest neighbour a faint red source 3.5" away'
  figure: null
coords:
  ra_deg: 180.863068
  dec_deg: -3.864037
  epoch_mjd: 57936.0
identifiers:
  - Gaia DR3 3600784101453881088
  - Gaia DR4 3600784101453881088
  - WDJ120327.24-035150.56
  - PSO 103361808632693650
  - CatWISE J120327.11-035150.9
summary_rows:
  - label: primary
    value: "DA white dwarf, 6100 K, log g 8.40"
    dim: "M1 = 0.85 (0.81–0.89) M☉ at ϖ 11.0 mas; 0.82 (0.77–0.85) M☉ at ϖ 10.5 mas (Montreal DA models; Gaia, PS1, deblended W1)"
  - label: distance
    value: "90–98 pc"
    dim: "orbit-corrected ϖ depends on M2 and the PS1 reading: 11.0–11.2 mas (PS1 offset free), 10.2–10.9 (frame fixed); independent review 10.4–10.6"
  - label: non-linear motion, Gaia DR4 alone
    value: "χ²/dof 62.4 → 2.1 (Δχ² ≈ 2,790)"
    dim: "5-parameter vs Keplerian fit of 51 transits; formal per-transit errors with a 0.05 mas floor, no jitter"
  - label: independent check, PS1 2010–2014
    value: "μδ −26.5 ± 3.1 vs DR4 −1.1 mas/yr"
    dim: "2012.3 RA position −113 mas from the DR4 line; 17 field stars through the same calibration scatter by 5 mas/yr and 8 mas"
  - label: period
    value: "best ≈ 10–15 yr; ≥ 9 yr (3σ)"
    dim: "≥ 8.7 yr with the PS1 offset free (no upper limit); 6.5–22 yr with the PS1 frame fixed"
  - label: companion mass, lower limit
    value: "≥ 0.7 M☉ (3σ)"
    dim: "≥ 0.83 M☉ (PS1 offset free) or ≥ 1.1 M☉ (frame fixed) here; 0.68–1.0 M☉ in the independent review"
  - label: companion mass, upper limit
    value: "none at 3σ"
    dim: "D(3 M☉) = 2.1–6.0 and D(10 M☉) = 4.5–7.5 across both analyses, i.e. at most ~2.7σ worse."
  - label: coeval white dwarf (one scenario)
    value: "1.2–1.3 M☉"
    dim: "needs a pure-He atmosphere (1.25 M☉ at the nominal age; 1.20 M☉ only at the old end of the age prior) or a 1.3 M☉ pure-H at the old end; a ~6 au orbit implies past interaction, which undermines the prior"
  - label: GALEX NUV
    value: "22.69 ± 0.07 (GII, 20 ks; artefact flag 256)"
    dim: "1.4 mag above the DA model, but the model is 0.5 mag fainter than the median of 42 colour-matched nearby WDs; target 0.8 mag bluer than that median"
  - label: search and false alarms
    value: "1 of 5 high-RUWE faint WDs fitted"
    dim: "11,780 WDs searched; controls reach χ²/dof ≤ 3 after an orbit fit in 1 of 71 (0 of 41 with ≥ 40 transits): ~0.07 expected"
viewer_data:
  plot:
    mode: scatter
    x_label: "log10 companion mass M2 (M☉)"
    y_label: "D = Δχ²/s against the best fit (astrometry + SED, ϖ prior 11.0 mas; capped at 60; M2 ≤ 10, P ≤ 100 yr)"
    series: [{"label": "PS1 offset free, any cooling age", "points": [[-0.097, 10.5], [-0.071, 8.3], [-0.046, 6.0], [-0.022, 4.0], [0.0, 2.8], [0.021, 2.6], [0.041, 1.9], [0.061, 0.8], [0.079, 0.1], [0.097, 0.0], [0.114, 0.1], [0.146, 1.7], [0.301, 2.8], [0.477, 4.0], [0.699, 5.1], [1.0, 7.5]]}, {"label": "PS1 frame fixed, any cooling age", "points": [[-0.097, 60], [-0.071, 50.1], [-0.046, 35.9], [-0.022, 27.6], [0.0, 21.0], [0.021, 14.9], [0.041, 9.3], [0.061, 5.5], [0.079, 3.8], [0.097, 2.5], [0.114, 1.4], [0.146, 0.0], [0.301, 4.7], [0.477, 6.0], [0.699, 6.5], [1.0, 5.7]]}, {"label": "PS1 offset free, coeval-WD scenario", "points": [[-0.097, 60], [-0.071, 60], [-0.046, 60], [-0.022, 60], [0.0, 60], [0.021, 60], [0.041, 60], [0.061, 25.7], [0.079, 1.5], [0.097, 1.2], [0.114, 0.0], [0.146, 1.6], [0.301, 2.8], [0.477, 3.9], [0.699, 5.0], [1.0, 7.4]]}, {"label": "PS1 frame fixed, coeval-WD scenario", "points": [[-0.097, 60], [-0.071, 60], [-0.046, 60], [-0.022, 60], [0.0, 60], [0.021, 60], [0.041, 60], [0.061, 50.4], [0.079, 8.5], [0.097, 3.6], [0.114, 1.4], [0.146, 0.0], [0.301, 4.7], [0.477, 6.0], [0.699, 6.5], [1.0, 5.7]]}, {"label": "D = 9 (3 sigma)", "points": [[-0.1, 9], [1.0, 9]]}]
reproduce:
  command: sh findings/code/wdj1203-0351-dark-compact-companion-candidate/run.sh
  files:
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/run.sh
      label: Fetches the public inputs and reruns every step in order (about 2 hours on one core; the control test is most of it)
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/nbh/ps1sys.py
      label: Pan-STARRS1 per-image frame offsets and DCR term from 27 Gaia DR4 field stars
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/nbh/jointps1.py
      label: Joint Gaia DR4 epoch astrometry + PS1 fit at fixed companion mass (mass profile)
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/nbh/ztfastro.py
      label: ZTF per-exposure calibration on 113 Gaia field stars; out-of-sample test of every PS1+Gaia solution
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/nbh/jointztf.py
      label: Joint Gaia + PS1 + ZTF mass profiles (PS1 offset free and PS1 frame fixed)
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/nbh/dr3check.py
      label: Prediction of the Gaia DR3 5-parameter astrometry from the orbit (not fitted)
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/nbh/wdsed.py
      label: Photometric M1 and the flux-ratio (beta) term tied to Montreal cooling tracks, with the composite SED
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/nbh/wdcontrols.py
      label: Selection of the control stars
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/nbh/wdfalse.py
      label: "False-alarm test, the same Gaia-only pipeline on 71 controls fitted at the target's parallax"
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/nbh/pprofile.py
      label: Period profile (each period fitted with mass, eccentricity and orientation free)
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/nbh/ps1only.py
      label: Independent PS1-only proper motion and 2012 position, with 17 Gaia field stars through the same calibration
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/nbh/plxtable.py
      label: Orbit-corrected parallax at each companion mass; ZTF χ² of the no-companion fit
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/nbh/galexcmp.py
      label: GALEX NUV of 78 colour-matched white dwarfs within 50 pc
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/data/jointztf_3600784101453881088_off.json
      label: Mass profile, PS1 offset free
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/data/jointztf_3600784101453881088_nooff.json
      label: Mass profile, PS1 frame fixed
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/data/wdsed_3600784101453881088.json
      label: "Superseded: profiles with the blended CatWISE W1 (kept for comparison)"
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/data/wdsed_3600784101453881088_w1ls.json
      label: Profiles with M1 and the companion's light, any cooling age (deblended W1; _p105 variant at ϖ 10.5 alongside)
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/data/wdsed_3600784101453881088_coeval_w1ls.json
      label: Same, coeval white-dwarf scenario
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/data/wdsed_3600784101453881088_nuv0.3.json
      label: Profiles with the GALEX NUV point included (0.3 mag model error; _nuv0.1 and _coeval variants alongside)
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/data/ztf_oos_3600784101453881088.json
      label: ZTF χ² of every PS1+Gaia solution predicted into the ZTF epochs
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/data/ps1only_3600784101453881088.json
      label: PS1-only test result
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/data/pprofile_3600784101453881088_off.json
      label: Period profile, PS1 offset free (_nooff alongside)
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/data/galex_cmp.csv
      label: GALEX comparison sample
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/data/wd_false_generic.jsonl
      label: False-alarm controls (71 stars)
    - path: findings/code/wdj1203-0351-dark-compact-companion-candidate/data/wd_false_wd.jsonl
      label: White-dwarf controls (4 stars)
  data_inputs: "Gaia DR4 epoch astrometry (ESA DataLink, bundled); Gaia DR3/DR4 gaia_source (ESA TAP); Pan-STARRS1 DR2 detections (MAST API); ZTF lightcurves (IRSA, public DR); CatWISE2020 and AllWISE (IRSA); Legacy Surveys DR10 catalogue (forced WISE photometry) and cutout; GALEX GR6/7 MCAT (MAST); SkyMapper DR4; Montreal white dwarf cooling tables (Bédard et al. 2020)"
credit:
  observed_by: "ESA Gaia (DR3, DR4); Pan-STARRS1; Zwicky Transient Facility; WISE/NEOWISE; DESI Legacy Imaging Surveys; GALEX; SkyMapper"
  measured_by: "Gaia DPAC (epoch astrometry and photometry); PS1 DR2 (Chambers et al. 2016, Flewelling et al. 2020); ZTF public data release via IRSA (Masci et al. 2019); CatWISE2020 (Marocco et al. 2021); Legacy Surveys DR10 (Dey et al. 2019); GALEX (Martin et al. 2005; Bianchi et al. 2017); Montreal cooling and atmosphere models (Bédard et al. 2020, Blouin et al. 2018); white dwarf catalogues of Gentile Fusillo et al. 2021 and Vincent et al. 2024"
  found_by: "Sam Shapley (@samshapley), with Claude"
data:
  survey: "Gaia, Pan-STARRS1, ZTF, CatWISE2020, Legacy Surveys DR10, GALEX, SkyMapper"
  release: "Gaia DR3 and DR4; PS1 DR2; ZTF public DR (2018–2025 epochs); CatWISE2020; LS DR10; SkyMapper DR4"
  usage_rules: "Public archive data; please cite the releases above"
known_check:
  date: "2026-12-12"
  sources:
    - SIMBAD — WD*, spectral type DA from Gaia XP (Vincent et al. 2024); 6 references, all catalogue papers; no binarity
    - Gentile Fusillo et al. 2021 — P_WD 0.998, Teff 6400 ± 390 K, log g 8.38 ± 0.19, M 0.84 ± 0.12 M☉; no companion
    - Vincent et al. 2024 — DA (P 0.95), Teff 6032 ± 203 K, M 0.745 ± 0.067 M☉ at the DR3 parallax; no companion
    - Gaia DR3 — RUWE 1.03, no non-single-star solution
    - Gaia DR4 — RUWE 2.44; not in nss_two_body_orbit, nss_acceleration_astro, nss_multiple_orbits, nss_masses, bh_two_body_orbit, vari_compact_companion or nss_multiplicity
    - Shahaf et al. 2024 astrometric triage — built on DR3 orbits; this star has none
    - Skydex findings (12 Dec 2026) — not in any finding or its tables, including the DR4 accelerating-WD census (@hybridnoise) and the DR4 white-dwarf black-hole sweep (@twobitapps), whose 26 orbits with M2 ≥ 1 M☉ are all DR4 orbital solutions
    - Web search for the Gaia ID and WDJ name — catalogue entries only
    - Upstream Skydex repository (12 Dec 2026) — the Gaia ID appears in no file
    - Not checked - Montreal White Dwarf Database page (did not respond), VizieR all-catalogue cone (CDS and CfA mirror returned errors), WDS/MSC, full-text ADS (no ADS token used) and an exhaustive arXiv scan of DR4 white-dwarf companion papers
    - NED — one match, GALEXASC J120327.11-035150.4 at 1.2″: the GALEX detection of this white dwarf (NED lists GALEX sources under extragalactic catalogues)
  result: "Known as a single DA white dwarf; no companion reported"
reported_to: "not yet"
---

## Evidence

**The motion is non-linear (secure).**

- **Error model.** Each Gaia DR4 transit is the error-weighted mean of its CCD abscissae, with the formal transit
  error (median 0.85 mas) and a 0.05 mas floor added in quadrature, no jitter. All Gaia χ² figures below use this.
- **Gaia DR4 alone.** A 5-parameter fit of the 51 transits gives χ² = 2,872 for 46 dof (62.4; the catalogue RUWE
  is 2.44). A Keplerian orbit on a coarse grid brings this to 84.6 for 40 dof (2.1), Δχ² ≈ 2,790. A full optimiser
  in the independent review reaches 56.6 / 39 (1.45, Δχ² ≈ 2,880). Orbits with P < 3 yr are excluded.
- **Not a scan artefact.** In the independent review, 30 Gaia DR4 field stars within 4.6′ (G 18.2–20.3) observed
  in the same scans have 5-parameter χ²/dof 0.7–1.7, and none gains more than Δχ² 12 from acceleration terms. The
  common-mode per-transit residual is 0.17–0.21 mas rms and correlates with the target's residuals at |r| < 0.31.
- **Independent confirmation from Pan-STARRS1 (2010–2014).** 71 PS1 DR2 epochs are recalibrated image by image on
  Gaia DR4 field stars, with a DCR term. Fitting PS1 alone (parallax fixed at 11 mas):
  - proper motion (−90.7 ± 3.9, −26.5 ± 3.1) mas/yr, against DR4's linear (−105.4, −1.1);
  - 2012.3 position (−113 ± 5, +41 ± 4) mas from the DR4 line extrapolated back.
  - 17 Gaia field stars (G 18.4–20.4) put through the same calibration and fit differ from Gaia DR4 by 4.8 / 5.2
    mas/yr rms in proper motion and 8 / 6 mas rms in position. So the target is off by ~4σ in μδ and ~10σ in RA
    position. The reviewer's reduction agrees: −25.4 ± 3.1 mas/yr and −111 mas against a 9 mas field scatter.
- **Gaia DR3 vs DR4 is a consistency check, not an independent test.** DR3 (RUWE 1.03, μ (−92.0, +2.3) mas/yr,
  ϖ 9.93 mas) used the same 2014.9–2017.4 transits that DR4 contains. A 5-parameter fit to the DR4 epochs in that
  window returns DR3's numbers, and the orbit reproduces them: μ (−92.5, +2.2), ϖ 9.98. It shows DR3 looked clean
  because its window covered a nearly straight stretch of the orbit.
- **ZTF (2018–2025, 95 epochs, 190 coordinates): a weak test.** Each exposure is calibrated on up to 113 Gaia field
  stars; per-filter empirical scatter × 1.6 is used as the error. Each Gaia+PS1 solution is predicted into the
  ZTF epochs without fitting them:
  - no companion (Gaia+PS1 linear fit): χ² 488.5 (PS1 offset free) and 490.5 (frame fixed);
  - orbits, PS1 offset free: 475–486, i.e. Δχ² ≈ 3–13 better than no companion;
  - orbits, PS1 frame fixed, M2 ≤ 1 M☉: 488–497, no better than no companion;
  - the fixed-frame branch with M2 ≥ 2 M☉ (P ≈ 7 yr, e 0.6–0.95; the period profile below finds it at P = 7 yr,
    M2 3.3, e 0.78): 541–562, rejected.
  - The independent review's cruder calibration (12–13 reference stars per exposure) gets 340 for no companion and
    324–337 for every orbit, and separates the PS1 readings by only Δχ² ≈ 5–10. ZTF mildly prefers the
    free-offset reading; it does not decide it.

**Not a blend.**

- Gaia's blend indicators are clean: ipd_frac_multi_peak 0, harmonic amplitude 0.07, no other Gaia DR4 source
  within 34″.
- The nearest Legacy Surveys DR10 source (objid 3140) is 3.5″ away: a faint point source detected in g, r, i, z
  (24.2, 24.3, 23.7, 23.5) and weakly in W1 (21.8 AB, S/N 3.8), red in z − W1. It is 4.5 mag fainter than the
  white dwarf in g and cannot affect Gaia or PS1 positions.

**No luminous companion.**

- CatWISE2020 W1 = 17.94 ± 0.13 blends the white dwarf with that neighbour. Legacy Surveys DR10 forced photometry
  separates them: the white dwarf alone has W1 = 18.48 ± 0.17 (Vega), 0.4 mag *fainter* than the single-DA model
  (18.1); the two fluxes add up to the CatWISE value. There is no infrared excess.
- A main-sequence star of ≥ 0.7 M☉ at ~95 pc would have G ≈ 11–12. The companion is therefore a compact object.

**Search size and false alarms.**

- This star came from a sweep of the 11,780 white-dwarf-locus sources within 130 pc with G > 19 (|b| > 15°, clean
  IPD). Five have RUWE > 1.4 (87 more are spurious: M_G > 17 or Magellanic Cloud directions). All five were fitted;
  four show only scan-angle noise; this is the one with an orbit signal.
- **Controls.** 71 Gaia DR4 sources with G 19.1–19.7, RUWE 2.2–2.7, 5-parameter solutions, ipd_frac_multi_peak
  ≤ 2, harmonic amplitude < 0.15 and |b| > 20° were run through the same Gaia-only pipeline at this star's
  parallax. 12 of 71 "find" a ≥ 0.5 M☉ companion, so RUWE alone is weak evidence. Only 1 of 71 reaches χ²/dof ≤ 3
  after its orbit fit, and that one has 14 transits (dof 2); none of the 41 with ≥ 40 transits gets below 3.9
  (median 10.6). Of 4 white-dwarf controls, the two that "find" a companion stay at 8.4–9.9. The review's high-RUWE controls (7 analysable) reach
  7.7–18.4.
- Expected control-like false alarms among the 5 fitted white dwarfs: ~0.07. The detection does not rest on this
  number, because PS1 confirms the motion independently.

**Gates of Mathur (2026).** No DR4 epoch RVs at G 19.4; not a DR4 compact-companion catalogue entry (the companion's
light is modelled directly, see Inferred); not among DR4 BH candidates or community claims.

## Measured

| quantity | value |
|---|---|
| Gaia DR4 (5-p) | G 19.360, BP−RP 0.737, ϖ 12.01 ± 0.62 mas, μ (−105.36, −1.11) mas/yr, RUWE 2.44, AEN 5.9 mas, 51 transits |
| Gaia DR3 (5-p) | G 19.348, ϖ 9.93 ± 0.35 mas, μ (−92.00 ± 0.42, +2.34 ± 0.23) mas/yr, RUWE 1.03 |
| PS1 DR2 mean | g 19.685, r 19.366, i 19.225, z 19.247, y 19.258 |
| PS1 alone (2010–14) | μ (−90.7 ± 3.9, −26.5 ± 3.1) mas/yr; 2012.3 offset from DR4 line (−113, +41) mas |
| W1 | 18.48 ± 0.17 (LS DR10 forced, deblended); CatWISE2020 17.94 ± 0.13 is a blend; W2 not detected |
| ZTF | 95 clean epochs 2018–2025 (g 18, r 30, i 47) |
| GALEX (GII, MAST) | NUV 22.69 ± 0.07 (AB, 20.2 ks), 0.5″ from the predicted GALEX-era position, nuv_artifact = fuv_artifact = 256; FUV not detected (16.7 ks) |

Every profile below is a profile likelihood: at each fixed M2 (or P) every other orbital parameter and the linear
terms are re-optimised; with PS1 "offset free" a PS1 frame offset is also fitted. Joint-fit errors: Gaia as above,
scaled by √2.16; PS1 quoted errors × 1.25 with an 8 mas floor; ZTF as above. D = Δχ²/s with
s = max(1, χ²min/dof); D = 9 is 3σ for one parameter.

| reading | best M2 (M1 = 0.6) | χ²min / N | P (best) | no companion | D at M2 = 0.6 | D at M2 = 3 |
|---|---|---|---|---|---|---|
| PS1 offset free | 1.0 M☉ | 521.0 / 383 | 13.8 yr | 1926 | 8.0 | 2.9 |
| PS1 frame fixed | 1.2 M☉ | 574.8 / 383 | 10.2 yr | 3002 | ≥ 25 | 6.3 |

Period profile (M2 free): PS1 offset free, best P ≈ 12–14 yr, D = 7.0 at 9 yr and 15.5 at 8 yr, so P ≥ 8.7 yr
(3σ) with no upper limit (D = 4.1 at 200 yr). Frame fixed, best 10 yr, 3σ range ≈ 6.5–22 yr. The review finds best
11–15 yr and ≥ 9–10 yr.

Parallax: the orbit-corrected parallax moves with M2. It is 11.0–11.2 mas for every mass with the PS1 offset free,
and 10.9 (M2 ≈ 1) falling to 10.2 (M2 ≥ 5) with the frame fixed; formal error 0.4 mas. The review gets 10.4–10.6
at its best masses. Distance 90–98 pc.

## Inferred

- **Primary.** Fitting Gaia G/BP/RP, PS1 grizy and the deblended W1 with Montreal DA models: Teff 6100 K,
  log g 8.40, M1 = 0.85 (0.81–0.89) M☉, cooling age 4.8 Gyr (χ² 7.3 / 6) with a parallax prior of 11.0 ± 0.4 mas;
  M1 = 0.82 (0.77–0.85) M☉ and 4.6 Gyr at 10.5 ± 0.4 mas. The review's fit gives 0.84 at 11.0 and 0.80 at 10.5.
  Published values at the orbit-biased DR3 parallax are 0.75–0.84 M☉. DR4 serves this star's XP only as
  uncalibrated per-epoch spectra, so the integrated BP/RP are used.
- **Companion light.** The photocentre orbit is a_rel(B − β), where B = M2/(M1 + M2) and β is the companion's
  G-band flux fraction from Montreal cooling tracks (0.80–1.30 M☉, pure-H and pure-He). β is fitted jointly with the
  composite SED and the astrometry; the astrometric profiles are re-mapped exactly through
  A = (ϖ/11)(M1 + M2)^{1/3}(B − β).
- **Companion mass, any cooling age.** M2 ≥ 0.83 M☉ (3σ) with the PS1 offset free and ≥ 1.1 M☉ with the frame
  fixed (0.84 and 1.15 at ϖ 10.5). The review, with a dark companion at fixed M1, gets ≥ 0.73 (offset free),
  ≥ 0.78 (10 mas prior on the offset), ≥ 1.0 (frame fixed) and ≥ 0.68 for M1 = 0.75. Quoted: **≥ 0.7 M☉**.
- **No upper limit.** D(3 M☉) = 3.9–6.0, D(5) = 5.0–6.5, D(10) = 5.1–7.5 (review: 2.1–3.2, 3.1–4.6, 4.5–6.6).
  A neutron star or black hole is allowed. Masses above 10 M☉ need P > 100 yr, beyond the grid.
- **One scenario: a coeval white dwarf.** If the companion's cooling age equals the primary's + 0.15 ± 0.5 Gyr, a
  ≤ 1.15 M☉ companion would be 5800–6500 K and too bright (D ≥ 25), and 1.2–1.3 M☉ fits (D 0–8). That fit needs a
  pure-He atmosphere or the old end of the prior. Only a 1.25 M☉ pure-He companion is cool enough at the nominal
  age (4250 K, 4.9 Gyr). A 1.20 M☉ pure-He one reaches 4000 K only at 5.9 Gyr, and a 1.3 M☉ pure-H one at 5.4 Gyr:
  both at the old end of the prior. A
  pure-H 1.2 M☉ companion of the primary's age would be 6000–6500 K and excluded. **The prior is doubtful for this
  orbit.** Progenitors of ~3.5–4 and ~6–7.5 M☉ (~10–11 M☉ in all) shrink to ~2.1 M☉, so adiabatic mass loss
  widens the orbit by ~5×: today's ~6 au started at ~1.2–1.5 au. Both AGB stars would then have overflowed
  their Roche lobes, so the system has probably interacted and the two cooling ages need not match (compare the
  post-common-envelope ultramassive white dwarfs at au separations of Yamaguchi et al. 2024). This scenario is
  therefore not the headline.
- **GALEX NUV.** The GII detection (NUV 22.69 ± 0.07, NUV − G = 3.33) is 1.4 mag brighter than the 6050 K DA
  model (NUV − G = 4.72). The flag nuv_artifact = 256 is the detector hot-spot mask (GALEX artefact flag
  definitions), so the flux may be affected. Compared with the 42 GALEX-detected white dwarfs within 50 pc of the
  same colour and absolute magnitude (BP−RP 0.67–0.81, M_G 14.25–14.9; 78 in the sample):
  - their NUV − G median is 4.17 (16–84 %: 3.71–4.76), so the model is ~0.5 mag too faint for this class;
  - the target is 0.8 mag bluer than that median, and 0.4 mag bluer than the bluest of the 11 deep (≥ 1,400 s)
    comparisons (3.77–5.39); 4 shallow AIS detections are as blue or bluer (2.3–3.35), and AIS detections are
    biased towards UV-bright stars;
  - the sample mixes DA and non-DA white dwarfs.
  So about a third of the "excess" is a model offset; the remaining ~0.8 mag is unusual but of modest
  significance given the hot-spot flag. Fitting NUV in the SED barely moves the masses (coeval 1.2–1.3, ≥ 3 M☉ at
  D 3.9–5.8). The 3.5″ neighbour (g 24.2, red) would need NUV − g ≈ −1.5 to supply it, which is implausible.

## Confidence

The non-linear motion is secure: Gaia DR4 at Δχ² ≈ 2,800 with no common-mode signal in the field, confirmed
independently by PS1. A compact companion of at least ~0.7 M☉ follows. The following are **not** secure:

- **The period.** Best 10–15 yr; at least ~9 yr; longer periods with heavier companions fit.
- **Any mass above ~1 M☉, and the nature of the companion.** The lower limit depends on the PS1 frame (0.7–1.1 M☉)
  and on M1. There is no upper limit: white dwarf, neutron star or black hole are all allowed. An ultramassive
  white dwarf is possible but not favoured by the data on their own; the coeval-age argument that pointed to it is
  doubtful for an orbit this tight.
- **The PS1 frame.** The free-offset fits want (−37 to −45, −17) mas; the 17 calibrated field stars sit at
  (−3, −3) mas with 8 / 6 mas scatter (review: (−3.5 ± 9, −10 ± 11)), so the RA offset is ~4σ from the field. ZTF mildly prefers the free offset.
- **The GALEX NUV point.** Flagged, and partly a model offset; see Inferred.

## Left out

- PS1 detections with psfQfPerfect ≤ 0.9; ZTF detections with catflags ≠ 0, or in exposures with fewer than 8
  calibration stars.
- Gaia DR4 epoch RVs: none at G 19.4.
- SDSS: the field was never imaged.
- NOIRLab Data Lab (DECam/NSC epochs): the service refused connections on 12 Dec 2026. Those epochs fall in
  2013–2019, where the models agree to within 6 mas.
- SkyMapper (12 epochs, ~100 mas precision): photometry only.
- The composite-SED β profiles were not rerun in the independent review.

## Open questions

- **Gaia DR5** epoch astrometry (to 2025.0) covers most of an orbit and should measure P and M2 directly.
- **One position good to 20 mas** in 2026–27 (HST, or adaptive-optics imaging with a Gaia reference). The two PS1
  readings diverge by 90–290 mas after 2022.
- **A spectrum** would confirm the DA type and give log g, and so M1. A narrow-line or helium contribution would
  reveal a luminous companion.
- **Ultraviolet.** A clean NUV measurement (HST, UVEX) away from the GALEX hot spot would settle the NUV point.
- **Deep infrared (JWST or ground K band)** would test the coolest white-dwarf companion models; a 2000–3000 K
  ultramassive white dwarf shows collision-induced absorption.

## Reproduce

`sh findings/code/wdj1203-0351-dark-compact-companion-candidate/run.sh` fetches the public inputs (PS1, ZTF, Gaia
TAP, Montreal tables) and reruns every step. The target's Gaia DR4 epoch astrometry, the corrected PS1 and ZTF
positions, the Legacy Surveys catalogue cut, the GALEX comparison sample and all result tables are bundled under
`data/`.

## Corrections

- 12 Dec 2026, before submission (independent review, FAIL). Changes in response:
  - headline mass range 1.2–1.35 M☉ and "most likely an ultramassive white dwarf" removed; the coeval case is now
    one scenario;
  - "≥ 3 M☉ disfavoured" replaced by "no upper limit";
  - period restated;
  - DR3 reframed as a consistency check, and the PS1-only test added;
  - W1 deblended and the SED rerun; the neighbour redescribed;
  - GALEX flag and empirical comparison added;
  - parallax–M2 correlation carried through;
  - ZTF no-companion χ² added and the ZTF claim softened;
  - error model stated;
  - search size stated.
