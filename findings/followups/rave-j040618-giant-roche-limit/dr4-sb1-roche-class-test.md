---
parent: rave-j040618-giant-roche-limit
id: dr4-sb1-roche-class-test
title: "Radius test reproduced; 9.1% of Gaia DR4 SB1 orbits under 20 d fail a stricter version of it"
kind: follow-up
author: Varun Mathur (@twobitapps)
date: 2026-12-12
summary: "Entry reproduced: R = 6.37 Rsun against a largest lobe of 5.04 Rsun. The 1.944 d signal is marginal (permutation FAP 0.0075). In DR4, 14,054 of 154,532 SB1 orbits under 20 d (9.1%) fail a stricter any-companion test; they are most likely spurious."
# reproduce: no code is attached yet. Restore this block only once the files exist under
# findings/followups/rave-j040618-giant-roche-limit/code/dr4-sb1-roche-class-test/
#   command: python3 findings/followups/rave-j040618-giant-roche-limit/code/dr4-sb1-roche-class-test/analyze.py
#   files:
#     - path: findings/followups/rave-j040618-giant-roche-limit/code/dr4-sb1-roche-class-test/analyze.py
#       label: Catalogue-wide Roche test
#   data_inputs: "Gaia DR4 ESA TAP (nss_two_body_orbit, gaia_source, ap_xp, ap_rvs, all_source_astrometry, all_source_rvs; gaiadr3.nss_two_body_orbit) and Gaia DR4 epoch RVS and G photometry"
coords:
  ra_deg: 61.57619516237553
  dec_deg: -3.0902745695312404
evidence:
  - label: Entry's radius test, reproduced
    value: "R 6.37 Rsun, M 0.832 Msun (SALT + 2MASS Ks + DR4 parallax); largest lobe 5.04 Rsun (any companion), 4.33 Rsun at M2,min 0.0133 Msun"
  - label: Seed epochs
    value: "33 valid RVS epochs; constant chi2 36.6 for 32 dof; 1.944 d peak permutation FAP 0.0075 (400 permutations); vbroad 11.5 +- 2.4 km/s vs about 166 km/s if tidally locked"
  - label: Catalogue test (DR4, P < 20 d)
    value: "14,054 / 154,532 SB1-family orbits (9.1%) have R(2sigma low) > 0.8167 a(M at 2sigma high). The seed itself passes this stricter test with FLAME-XP (0.96) and fails with FLAME-RVS (1.09)"
  - label: Other solution types, same test
    value: "AstroSpectroSB1 0/6,334; Orbital 1/10,609; EclipsingSpectroSB1 3/5,686. These contain almost no giants under 5 d, so they test the radii of ordinary hosts only"
  - label: Prior art
    value: "DR3 version: Arenou et al. 2023 (A&A 674 A34, Table 4: 6.8% of giant SB1 unphysical); DR4 SB1 paper (arXiv 2612.07386) notes spurious short-P, low-K solutions"
---

## Findings
- **Credit.** The radius test and the seed case are the anonymous author's. This follow-up reproduces their numbers, adds an epoch-level check, and asks how common such orbits are in DR4. Their conclusion holds.
- **The entry's radius test reproduces.** SALT Teff 5260 K and log g 2.75, 2MASS Ks 9.819 and the DR4 parallax 0.8189 mas give R = 6.37 R☉ and M = 0.832 M☉. The largest lobe any companion allows at P = 1.944415 d is 5.04 R☉, as the entry states. The DR4 mass function (3.30e-6 M☉) puts the companion at ≥ 0.0133 M☉, which lowers the lobe to 4.33 R☉.
  - DR4 FLAME agrees at nominal values. The XP-based radius and mass, R 6.58 and M 0.956, give R/lobe 1.25. The RVS-based values, R 6.10 and M 0.829, give 1.21.
  - At the entry's 1σ endpoints the ratios are 1.10 (XP) and 1.15 (RVS), matching the entry's table.
  - At the stricter 2σ endpoints I use for the catalogue count below, the seed passes with the XP-based values (0.96) and fails with the RVS-based ones (1.09). The seed is therefore not one of the 14,054 orbits counted below.
- **The seed's epochs do not require an orbit, and do not exclude a weak periodic signal.** I used 33 valid DR4 RVS epochs; the entry used 32 non-blended ones and found a similar constant-fit χ² (35.6).
  - A constant velocity is formally acceptable: χ² = 36.6 for 32 dof. The quoted errors look too large, however: the orbit fit has reduced χ² 0.33, and 5 pairs of transits taken 106 minutes apart scatter at 0.16 of their quoted errors. So this χ² is weak evidence for constancy.
  - The 1.944-d peak is the highest of about 86,000 trial frequencies. Its false-alarm probability under 400 random permutations of the RVs is 0.0075 (0.010 with a two-harmonic model, 200 permutations). That is a marginal signal: it is just under the 0.01 threshold I use in the sample test below, and the resolution of the test is 1/401.
  - The G epoch photometry shows no signal at P or P/2, with amplitudes 0.16 and 0.33 ppt. The entry reports the same for TESS.
  - vbroad is 11.5 ± 2.4 km/s. A giant tidally locked to this orbit would rotate at about 166 km/s, so a locked star would have to be seen within about 4° of pole-on.
- **A stricter version of the test, across DR4.** I applied the any-companion ceiling to every DR4 `nss_two_body_orbit` solution with P < 20 d (198,078 solutions), using FLAME-XP radius and mass.
  - 14,054 of the 154,532 SB1-family orbits with a FLAME radius (9.1%) put the star outside the largest lobe any companion could give, with the radius at its 2σ-low end and the mass at its 2σ-high end.
  - Among cool evolved hosts (R ≥ 4 R☉, Teff < 6000 K) of spectroscopic orbits the share is 57.5% (12,712 / 22,103); for those with P < 5 d it is 83%.
  - Other solution types almost never fail: AstroSpectroSB1 0/6,334, Orbital 1/10,609, EclipsingSpectroSB1 3/5,686. This is a weak control. AstroSpectroSB1 and Orbital have no giant hosts under 5 d; EclipsingSpectroSB1 has 21, and 2 of them fail. It shows only that the radii do not inflate ordinary hosts.
  - Two checks on the radii: a route that uses GSP-Spec log g and no radius flags 90% of the same orbits, and the RVS-based FLAME radius agrees for 94%. GSP-Spec log g can itself be affected by orbital smearing.
- **Most likely cause: noise or non-orbital variability fitted as an orbit.** These are population contrasts, not per-object proofs.
  - **Faint, with few epochs.** The failure rate is 2–3% at G < 13, 15% at G 13–14 and 65% at G 14–15. Failing orbits use a median of 16 RV epochs, against 31 for the rest.
  - **Low signal.** Their median K is 2.3 times the mean epoch RV error, against 5.6. For 25% of them DR4's own constancy test cannot reject a constant star (`rv_chisq_pvalue` > 0.01), against 5.6% of the rest.
  - **Eccentric.** 94% have e > 0.1, against 2% of EclipsingSpectroSB1. Real orbits this short are expected to be tidally circular.
  - **Not rotating.** Of the 4,179 failing hosts with a vbroad (the brighter ones), 88% rotate below 10% of the tidally locked speed; random orientations would give 0.5%. If each star is shrunk to the largest radius its orbit allows, the share is still 64%.
  - **Not repeated in DR3.** At G_RVS < 12, where DR3 has orbits, 0.2–0.7% have the same SB1 period in DR3, against 27–34% of DR4 SB1 orbits that pass the test. Matched in K as well, the contrast is 0.19% (5 / 2,636) against 14% (113 / 807) at K 5–10 km/s, and 0.64% (4 / 625) against 33% (543 / 1,624) at K 10–20 km/s.
  - **Above the DR4 filter's cut.** DR4 filter 23 removes SB1 solutions with a cool, low-gravity RV template only up to K = 5 km/s. Half of the failures have K between 5 and 10 km/s.
- **Epoch-level sample.** I refitted 60 SB1 sources from their DR4 epochs with the same permutation test.
  - Of the 36 impossible orbits, none has a catalogue period with permutation FAP < 0.01, and the catalogue period is the highest peak for only 5. The 95% upper limit on the share with a significant period is about 8%.
  - The same test recovers 8 of 10 possible dwarf orbits and 7 of 14 possible giant orbits.
  - My valid-epoch set differs from the one the DR4 pipeline fitted, so this is not a reproduction of the pipeline's fit.
- **Prior art.** Arenou et al. (2023, A&A 674 A34, Sect. 6.2.1) found the same effect in DR3: 6.8% of giant SB1 orbits were unphysical, and 0.3% above significance 40. The DR4 SB1 paper (arXiv 2612.07386) says spurious short-period, small-amplitude solutions remain. This follow-up is a measurement of that known failure mode in DR4, per source.
  - Under Arenou's own criterion, 12.8% of DR4 SB1-family giants at all periods (16,800 / 131,076) are unphysical, against DR3's 6.8%. My giant selection differs from theirs, so the comparison is approximate.
  - Of DR4 spectroscopic orbits under 20 d with significance > 40, 0.14% (35 / 25,544) still fail.
- **Limits.** FLAME radii include any companion light, and the 2σ endpoints pair marginal radius and mass percentiles. The lobe is the circular one. The count covers P < 20 d only.
- **Verdict.** The anonymous author's conclusion holds: the star is too large for a detached 1.944-day orbit. The catalogue statistics make a spurious solution the most likely explanation. The seed's own epochs are compatible with that, but its periodic signal is marginal rather than absent, so the entry's open question about the mechanism is narrowed, not closed.
- The analysis was AI-assisted (Claude), under my direction.
