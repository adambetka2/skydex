---
parent: elg-23-j164930
id: dr4-epoch-refit-mass-floor
title: "ELG-23 epoch refit: dark-companion orbit reproduced; 3-sigma floor 1.10 Msun, one periastron sampled, thick-disc kinematics favoured"
kind: correction
author: Varun Mathur (@twobitapps)
date: 2026-12-12
summary: "Raw DR4 epoch refit reproduces @pharaouk's P = 1155 d, e = 0.82 dark-companion orbit. With the parallax zero point and M1 = 0.63 Msun the 3-sigma floor is M2 >= 1.10 Msun: Gaia alone cannot tell a neutron star from a massive WD. Kinematics favour the thick disc over the halo."

plot:
  mode: scatter
  x_label: Trial period (d)
  y_label: Delta chi^2 (scaled; capped at 60)
  series:
    - label: Raw-epoch period profile (e, Tp free at each P)
      color: "#1d4ed8"
      style: line
      points:
        - [1024.2, 60.0]
        - [1061.7, 60.0]
        - [1100.7, 60.0]
        - [1107.3, 51.52]
        - [1114.0, 37.49]
        - [1120.7, 25.85]
        - [1127.4, 16.46]
        - [1134.2, 9.23]
        - [1141.0, 4.09]
        - [1147.9, 1.02]
        - [1154.8, 0.0]
        - [1161.7, 1.01]
        - [1168.7, 4.04]
        - [1175.8, 9.05]
        - [1182.8, 15.99]
        - [1190.0, 24.84]
        - [1197.1, 35.52]
        - [1204.3, 47.96]
        - [1211.6, 60.0]
        - [1256.0, 60.0]
        - [1302.0, 60.0]

coords:
  ra_deg: 252.37502
  dec_deg: 24.67728

evidence:
  - label: Data checked
    value: "Gaia DR4 epoch astrometry (135 transits, 2015.01-2020.05), DR4 RVS epochs (79, none valid), DESI DR1, Pristine CaHK, SDSS, 2MASS, AllWISE, GALEX AIS"
  - label: Raw refit
    value: "P = 1154.8 d (3-sigma 1136-1173), e = 0.823, a0 = 2.328 mas, chi2/dof 1.09; Kepler beats every polynomial (to 13p) by dBIC >= 2919"
  - label: Host mass
    value: "M1 = 0.626 +- 0.033 Msun (PARSEC, four metallicity routes [Fe/H] -1.1 to -1.4, two extinction routes; agrees with the entry's 0.632)"
  - label: Mass floor (3 sigma)
    value: "M2 >= 1.10 Msun (zero point applied, M1 - 2 sigma); 1.15 at median M1; 1.18 without the zero point; best fit 1.30"
  - label: Stress test
    value: "One periastron sampled (2017.93). Dropping the 19 transits of 2017.67-2017.92 gives e = 0.72 and a 3-sigma floor of 0.80 Msun"
  - label: Kinematics
    value: "Toomre 175 km/s (2-sigma 158-195), z_max 2.0 kpc, Lz 915 kpc km/s; Bensby+2014 odds P(thick disc) = 0.95, P(halo) = 0.05; rests on one DESI velocity"
---

## Findings
- **Credit and scope.** @pharaouk found this system and singled it out. This is an independent check of that entry from the raw Gaia DR4 epoch astrometry and public archives. The main results of the entry hold: the orbit is reproduced and the companion is dark. The entry already rates the companion as candidate-level between a low-mass neutron star, an ultramassive white dwarf and a dark WD+WD pair, and my mass floor agrees with that. Four details change: the number of periastra sampled, the Galactic population, a GALEX detection and two earlier table listings.
- **The orbit is reproduced.** I refit the raw Gaia DR4 epoch astrometry (135 transit-averaged epochs, 5p + 2018-12-03 refocus step + Kepler; no transit above 5 sigma). Result: P = 1154.8 d (1-sigma 1150-1159, 3-sigma 1136-1173), e = 0.823, a0 = 2.328 mas, i = 145.0 deg, chi2/dof = 1.09. This matches the DR4 solution (P 1149.5, e 0.823, a0 2.319). Polynomial alternatives (5p-13p) lose by dBIC >= 2919. A period profile from 250 to 60,000 d shows no second minimum: dchi2 exceeds 430 beyond +-15% of the best period, and an independent alias search puts the next local minimum at dchi2 = 4664 (P = 50.6 d). Scan-angle harmonics (a k = 2/4 prior, or free k = 2-6 terms) move f(M) by +4 to +5%.
- **One periastron is sampled, not two.** The fitted periastra fall at 2014.77 (before this star's first usable transit, 2015.01), 2017.93 (17 transits within +-5% of P) and 2021.09 (after the window). The usable data span 5.04 yr, or 1.6 orbits. The eccentricity therefore rests on the 2017.67-2017.92 visibility group. Those 19 transits are not anomalous (chi2 = 20 at the best fit), and I keep them. If they are dropped, the best fit moves to e = 0.72 and the 3-sigma floor falls to M2 >= 0.80 Msun. A half-year jackknife gives f(M) = 0.46-0.60 Msun and e = 0.72-0.83, with the low end coming from that same block.
- **Host mass.** The CMD position at the zero-point-corrected parallax (1.317 mas), with old PARSEC isochrones at the measured metallicity, gives M1 = 0.626 +- 0.033 Msun (including a 0.03 Msun isochrone systematic). This agrees with the entry's 0.632 Msun. The metallicity routes are GSP-Phot [M/H] -1.22, Pristine CaHK [Fe/H] -1.33, Huson+2025 [Fe/H] -1.10 and SHBoost -1.39; the extinction routes are GSP-Phot A_G = 0.04 and SF11 A_G = 0.19.
- **Mass floor.** I take the 3-sigma profile-likelihood minimum of f(M) over all P and e, with the DR4 tentative_parallax_bias (-0.055 mas) applied. At M1 - 2 sigma this gives **M2 >= 1.10 Msun**. Variants: 1.15 at the median M1, 1.18 without the zero-point correction, 1.06 with errors x1.3. The best fit is M2 = 1.30 Msun (1.40 uncorrected). Other published host masses (FLAME 0.65, SHBoost 0.71, a solar-metallicity photometric 0.78 Msun) give floors of 1.16-1.26 with the zero point and at most 1.35 without it. A 3-sigma floor of 1.38 Msun would need M1 >= 0.96 Msun. So the astrometry alone does not separate a neutron star from an ultramassive white dwarf; the status stays candidate.
- **Dark.** No luminous configuration reproduces the photocentre: neither one MS star below the old-population turnoff (0.77-0.84 Msun) nor an MS twin pair, with the host re-fitted to the total light. The largest luminous photocentre is 1.0-1.3 mas against 2.33 mas observed, a factor of about 2 short. This supports the entry's exclusion of luminous companions. My single-star SED fits are poor (reduced chi2 2-13; the observed infrared is fainter than the models), so the verdict rests on the photocentre deficit, not on SED detail; there is no infrared excess. A dark inner WD+WD pair is not excluded.
- **GALEX.** The entry lists no GALEX detection. GALEX AIS has a source 2.2 arcsec from the Gaia position at NUV = 19.86 +- 0.11 (no FUV). The model photospheres predict NUV = 18.6-19.5, so there is no ultraviolet excess. Under those models a 1.25 Msun ONe white dwarf companion must be cooler than about 29-33 kK.
- **Velocities.** DR4 has no usable RV: the combined RV is invalid, and all 79 epochs are flagged (expected S/N 0.34 per transit). DESI DR1 gives one epoch, -102.6 km/s on 2022-06-14. I found no LAMOST, APOGEE or GALAH velocity. With no systemic velocity, the predicted K1 = 17.2 km/s (34 km/s peak to peak) is untested. My refit puts the next periastron at 2027-06-01 +- ~15 d, two weeks after the entry's 2027-05-18; spectra across May-June 2027, as the entry proposes, remain the decisive test.
- **Kinematics favour the thick disc.** With the DESI velocity (+-20 km/s allowed for the unknown orbital phase), the LSR velocity is (U, V, W) = (-116, -108, +70) km/s. That gives a Toomre speed of 175 km/s (2-sigma 158-195), Lz = +915 kpc km/s, z_max = 2.0 kpc and Galactic eccentricity 0.59. Bensby+2014 odds give P(thick disc) = 0.95 and P(halo) = 0.05. No draw exceeds 220 km/s; 30% exceed 180 km/s, a halo cut some authors use. The star is metal-poor, as the entry says, but its orbit is most likely that of the metal-weak thick disc. This rests on a single velocity, so a systemic velocity could refine it.
- **Earlier table listings.** The entry reports no prior Zenodo hits. The star is a row in two data tables that predate it: the gold-294 candidate table of Stahl (Zenodo 24883529, 2026-12-06) and the 40,748-row sample table of Kumar (Zenodo 24969918, 2026-12-08). Neither text discusses this star, so singling it out is @pharaouk's contribution. I did not run an ADS full-text search.
- Disclosure: analysis run with AI assistance (Claude) and checked by me; public data only.
