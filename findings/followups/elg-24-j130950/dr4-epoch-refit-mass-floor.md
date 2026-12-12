---
parent: elg-24-j130950
id: dr4-epoch-refit-mass-floor
title: "ELG-24 epoch refit: a real 7-year orbit around a dark companion on a halo orbit; the 3-sigma floor is 1.13 Msun"
kind: follow-up
author: Varun Mathur (@twobitapps)
date: 2026-12-12
summary: "Raw DR4 refit supports @pharaouk's orbit despite P > baseline (P 2300-3006 d at 3 sigma; polynomial trends rejected). The companion is dark and the Galactic orbit is halo (Toomre 342 km/s, LAMOST [Fe/H] -1.80). 3-sigma floor M2 >= 1.13 Msun: NS or massive WD both allowed."

plot:
  mode: scatter
  x_label: log10 trial period (d)
  y_label: Delta chi^2 (scaled; capped at 150)
  series:
    - label: Raw-epoch period profile, continuation (e, Tp free); DR4 baseline = 3.27
      color: "#1d4ed8"
      style: line
      points:
        - [3.1761, 150.0]
        - [3.2457, 150.0]
        - [3.2690, 112.32]
        - [3.2922, 65.40]
        - [3.3154, 36.21]
        - [3.3386, 18.21]
        - [3.3618, 7.58]
        - [3.3851, 2.02]
        - [3.4083, 0.05]
        - [3.4315, 0.70]
        - [3.4547, 3.29]
        - [3.4779, 7.33]
        - [3.5011, 12.46]
        - [3.5476, 24.92]
        - [3.5940, 39.07]
        - [3.6405, 53.89]
        - [3.6869, 68.77]
        - [3.7333, 83.31]
        - [3.7798, 97.28]
        - [3.8262, 110.56]
        - [3.8726, 123.09]
        - [3.9191, 134.83]
        - [3.9655, 145.80]
        - [4.0119, 150.0]
        - [4.2906, 150.0]

coords:
  ra_deg: 197.45721
  dec_deg: 39.22168

evidence:
  - label: Data checked
    value: "Gaia DR4 epoch astrometry (93 transits, 92 fitted, 2014.85-2019.98), DR4 RVS (55 transits), LAMOST DR7/DR11 LRS, SDSS, 2MASS, AllWISE"
  - label: Raw refit
    value: "P = 2589 d (3-sigma 2300-3006), e = 0.851 (e <= 0.8 costs dchi2 9.6), a0 = 5.68 mas (jackknife 5.40-5.80); Kepler beats every polynomial (to 13p) by dBIC >= 2683"
  - label: Orbit versus trend
    value: "dchi2 = 106 at P = baseline, 42 at 4000 d, 325 at 60,000 d; periastron 2016.29 covered by 10 transits"
  - label: Mass floor (3 sigma)
    value: "M2 >= 1.13 Msun (zero point applied, M1 = 0.588 - 2 sigma); 1.18 at median M1; 1.20 without the zero point; best fit 1.35"
  - label: Kinematics
    value: "Toomre 342 km/s, Lz ~ 160 kpc km/s, Galactic e 0.90, z_max 16 kpc: halo (radial, Gaia-Enceladus-like)"
---

## Findings
- **Credit and scope.** @pharaouk found and posted this system. The entry itself notes that P exceeds the DR4 baseline (0.76 orbits covered), so I tested the orbit against the raw epoch astrometry. It holds, the companion is dark, and the star is on a halo orbit. My mass range agrees with the entry's reading that the companion sits at the white dwarf / neutron star boundary.
- **The orbit is not a trend.** I refit the raw Gaia DR4 epoch astrometry (93 transit-averaged epochs; one 8-sigma transit at 2017.12 clipped, 92 fitted; 5p + refocus step + Kepler). I then profiled P from 250 to 60,000 d, with e and Tp free at every period and continuation in both directions. Best fit: P = 2589 d, e = 0.851, a0 = 5.68 mas, i = 143.2 deg, matching the DR4 solution (P 2629 +- 107, e 0.858, a0 5.78 +- 0.27). The 3-sigma range is P = 2300-3006 d. Longer periods cost dchi2 = 42 at 4000 d and 325 at 60,000 d, and P equal to the baseline costs 106. Polynomial models (up to 13p) lose by dBIC >= 2683. One periastron (2016.29) is inside the window, with 10 transits within +-5% of P. That periastron is what pins e: e <= 0.8 is disfavoured at about 3 sigma (dchi2 = 9.6).
- **Robustness.** Half-year jackknife: f(M) = 0.63-0.68 Msun, e = 0.84-0.86, P = 2440-2633 d, a0 = 5.40-5.80 mas. Scan-angle harmonics (a k = 2/4 prior, or free k = 2-6 terms) raise f(M) by 11-14%, so the plain fit is the conservative one. In a 40-draw parametric bootstrap no realisation falls below the floor; with 40 draws that is a weak coverage test.
- **Host mass.** The metallicity routes are LAMOST LASP [Fe/H] = -1.80 +- 0.13 (2017-04-14), GSP-Phot DR3 -1.42, DR4 -0.91 and SHBoost -0.97; the CMD alone prefers about -2.0. The star is more metal-poor than the entry's GSP-Phot value suggests. With old PARSEC isochrones at the zero-point-corrected parallax (1.788 mas), M1 = 0.588 +- 0.031 Msun (including a 0.03 Msun isochrone systematic), in agreement with the entry's 0.576 Msun.
- **Mass floor.** I take the 3-sigma profile-likelihood minimum of f(M) over all P and e, with the DR4 tentative_parallax_bias (-0.060 mas) applied. At M1 - 2 sigma this gives **M2 >= 1.13 Msun**. Variants: 1.18 at the median M1, 1.20 without the zero point, 1.09 with errors x1.3. The best fit is M2 = 1.35 Msun (1.44 uncorrected), close to the entry's 1.34. Other published host masses (FLAME 0.68, a solar-metallicity photometric 0.73, SHBoost 0.76 Msun) give floors of 1.25-1.31 with the zero point; without it the floor reaches 1.39 only at the SHBoost mass. A 3-sigma floor of 1.38 Msun with the zero point needs M1 >= 0.86 Msun. So the astrometry alone does not separate a neutron star from an ultramassive white dwarf; the status stays candidate, as in the entry.
- **Dark.** Luminous options fail, as the entry found. No single MS star at or below the turnoff (0.77-0.84 Msun) and no MS twin pair, with the host re-fitted to the total light, gives more than 2.1-2.7 mas of photocentre, against 5.68 mas observed. My single-star SED fits are poor (reduced chi2 7-23; the observed infrared is fainter than the models), so the verdict rests on the photocentre deficit; there is no infrared excess. I have no GALEX measurement for this star (my archive queries failed), so I set no ultraviolet limit. A dark inner WD+WD pair or an ultramassive WD remains allowed.
- **Velocities.** The DR4 combined RV is -156.5 +- 11.5 km/s (55 transits, 2014.6-2019.8); no epoch RV is valid. LAMOST LRS gives -155.9 +- 8.8 km/s on 2017-04-14. After a +5 km/s LAMOST zero point, the difference is +5.6 +- 14.6 km/s. The orbit predicts +7.0 or -7.0 km/s for the two omega branches (z = -0.09 / 0.86), so the data are consistent but cannot test K1 = 15.4 km/s. LAMOST observed the star again on 2023-02-14, 94 d before the fitted 2023-05-19 periastron, when v - gamma = -10.5 or +10.5 km/s. That visit is listed in the DR11 input catalogue, but I could not find a released spectrum. My refit puts the next periastron at 2030-06-20 +- ~4 months, consistent with the entry's 2030-09-10.
- **Halo kinematics confirmed.** UVW_LSR = (-241, -210, -121) km/s gives a Toomre speed of 342 km/s (2-sigma 331-354). Lz is about 160 kpc km/s, and the Galactic orbit has r_peri 0.9 kpc, r_apo 18 kpc, e = 0.90 and z_max 16 kpc. That is a radial halo orbit of the Gaia-Enceladus type. ELG-24 is a halo binary with a dark companion of at least 1.13 Msun (3 sigma).
- **Context.** ELG-24 has company. A catalogue-level pass over DR4 (nss_masses M2 > 1.2 Msun, v_tan or Toomre speed > 220 km/s, dwarfs, Halbwachs cut) returns other halo-kinematic dwarfs whose catalogue orbits imply dark companions of 1.25-1.37 Msun at significance > 50: J0152-2049 (Gaia 5136025521527939072; El-Badry+2024 neutron-star candidate sample; Toomre speed about 290 km/s by my calculation), Gaia DR4 3557553645007308800 (Badul, Zenodo 24825014), 5110226962947876096 and 3200647944384063616. I have not vetted these; the masses are from catalogue values with the zero point applied.
- Disclosure: analysis run with AI assistance (Claude) and checked by me; public data only.
