---
parent: desi-2305843022006328308
id: gaia-rvs-and-tess
title: Two earlier Gaia spectra leave the binary explanation open
kind: follow-up
author: Rhys Sullivan (@RhysSullivan)
date: '2026-12-12'
summary: "Gaia observed the star in 2015 and 2017, but neither spectrum yields a reliable velocity. A seven-day eccentric binary can still explain the DESI measurement in the heavier halo. Crowded TESS photometry does not settle the question."
evidence:
  - label: DESI DR1
    value: "One 511.6 s exposure on 2022-05-12 at +503.5 ± 4.2 km/s"
  - label: Gaia DR4 RVS
    value: "Both transit velocities flagged invalid. The two spectra together separate the example models by only 0.13 nominal noise units."
  - label: Gaia G
    value: "86 transits. Observed scatter 8.49 mmag, predicted scatter 1.18 mmag for the example binary."
  - label: TESS
    value: "53,628 usable cadences across 12 sectors. The fitted signal changes sign with detrending."
plot:
  mode: scatter
  x_label: Hours from the DESI exposure midpoint
  y_label: Radial velocity (km/s)
  x_min: -1
  x_max: 25
  y_min: 360
  y_max: 525
  series:
    - label: Constant velocity model
      style: line
      color: "#64748b"
      points: [[0, 503.49], [24, 503.49]]
    - label: Hypothetical seven-day binary
      style: line
      color: "#2563eb"
      points: [[0, 503.49], [1, 502.72], [2, 500.45], [3, 496.81], [4, 492.0], [5, 486.26], [6, 479.83], [7, 472.93], [8, 465.79], [9, 458.56], [10, 451.39], [11, 444.36], [12, 437.56], [13, 431.02], [14, 424.78], [15, 418.86], [16, 413.24], [17, 407.94], [18, 402.93], [19, 398.22], [20, 393.78], [21, 389.6], [22, 385.66], [23, 381.95], [24, 378.46]]
    - label: DESI measurement
      style: points
      color: "#dc2626"
      points: [[0, 503.49]]
reproduce:
  command: python3 findings/followups/desi-2305843022006328308/code/gaia-rvs-and-tess/check.py
  data_inputs: "ESA Gaia DR4 DataLink, DESI DR1 Iron and NASA TESS via MAST. Offline check requires NumPy, SciPy and Astropy."
  files:
    - path: findings/followups/desi-2305843022006328308/code/gaia-rvs-and-tess/check.py
      label: Orbit, spectra, Gaia photometry and TESS summary checks
    - path: findings/followups/desi-2305843022006328308/code/gaia-rvs-and-tess/rvs.csv
      label: Gaia transit spectra and flux uncertainties
    - path: findings/followups/desi-2305843022006328308/code/gaia-rvs-and-tess/desi.csv
      label: DESI Z-arm template region
    - path: findings/followups/desi-2305843022006328308/code/gaia-rvs-and-tess/gaia_g.csv
      label: Gaia G transit times, magnitudes and flux signal-to-noise ratios
    - path: findings/followups/desi-2305843022006328308/code/gaia-rvs-and-tess/tess.csv
      label: TESS per-sector fit statistics
---

## Findings

**The star remains a hypervelocity candidate.** DESI measured the visible star moving away at +503.5 ± 4.2 km/s. We still need to know how much of that speed could come from motion around a companion. Only the point at hour zero in the plot is an observation.

**Why the halo matters.** Joshua Wolk’s independent audit tested eccentricity 0.5 at the fiducial escape boundary and at zero systemic velocity. Its heavier halo permits a bound system moving away at up to +380.2 km/s at 6.34 kpc. That leaves only +123.3 km/s for orbital motion to explain, compared with +210.4 km/s in the fiducial halo.

**One example that survives.** Take the audit’s 1.25 solar mass, 1.51 solar radius star with a dark 1.4 solar mass companion, a seven-day period, eccentricity 0.5 and inclination 80°. Place maximum recession at closest approach, at the DESI midpoint. Orbital motion then contributes +138.8 km/s, giving a systemic velocity of +364.7 km/s. This system would be bound in the heavier halo and unbound in the fiducial one. It spends 5.6% of its orbit above the required +123.3 km/s offset. **That percentage describes orbital timing only.** The geometry was chosen to test feasibility. There is no detection of a companion or a seven-day period.

**Two earlier spectra.** I retrieved the [Gaia DR4 transit spectra](https://gea.esac.esa.int/data-server/data?ID=1717410430709663616&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_SPECTRUM_RVS&FORMAT=CSV&DATA_STRUCTURE=DATAMODEL_GAIA) from April 2015 and February 2017. Gaia flags [both transit velocities](https://gea.esac.esa.int/data-server/data?ID=1717410430709663616&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_PARAMETERS_RVS_SINGLE&FORMAT=CSV&DATA_STRUCTURE=DATAMODEL_GAIA) as invalid. The example predicts +417 and +351 km/s at those visits. Shifting the DESI spectrum to those speeds versus a steady +503.5 km/s gives a combined difference of just 0.13 in units of the reported noise. This is a sensitivity estimate using a smoothed DESI template and independent pixel errors. Both Gaia spectra have degraded normalization.

**Brightness checks.** At the 86 Gaia G observing times, a simple equilibrium tide and Doppler beaming model predicts 1.18 millimagnitudes of scatter versus 8.49 observed. Adding it to a constant brightness fit increases χ² by only 1.75. Rapid rotation and dynamical tides could change the prediction. In 12 crowded TESS sectors, the model amplitude changes sign as different shared image variations are removed. I draw no detection or exclusion from TESS.

**What would resolve it?** Repeat stellar spectra on separated nights, ideally with one pair several hours apart, could distinguish fast orbital motion from a consistently high velocity. A second reliable velocity remains the priority.

## Reproduce

The offline script compares the two Gaia spectra with the [DESI DR1 coadd](https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/main/backup/122/12202/coadd-main-backup-12202.fits) for target 2305843022006328308, exposure 134274. It uses the [Gaia barycentric wavelength grid](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_spectrum.html) and converts Gaia TCB times to TDB. The heavy-halo threshold is an input from the preceding audit’s potential. The G model fits a magnitude offset with formal errors and adopts tidal coefficient 1.30 and beaming factor 4.

For TESS the script recombines the supplied sector statistics. The pixel extraction used 9 × 9 [TESSCut](https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=180.196169&dec=78.794714) images and quality-zero cadences with finite flux and positive finite uncertainties. I fit the target, neighbors and background with TESS pixel response models. After projecting out a constant, a time trend and 0, 4 or 10 principal components of the residual images, the fitted template scales were +3.22, −0.82 and −2.08. For each reduction the scale equals the summed weighted template–data products divided by the summed weighted template powers. The offline check starts at those products and powers, without downloading full images.
