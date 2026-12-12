---
id: roman-j034248-473222-dwarf-candidate
name: Roman J034248.2-473222
short_description: Faint fuzzy galaxy 21 arcmin from NGC 1433 in seven Roman filters; uncatalogued, possible dwarf satellite
claim: 'Candidate low-surface-brightness dwarf galaxy, possible satellite of NGC 1433: a round diffuse object with effective radius 4.3 arcsec, mean surface brightness 25.1 AB mag/arcsec2 and total magnitude
  20.1 AB in F158, detected in all seven Roman WFI filters at two epochs and at three detector positions, and in the Legacy Surveys DR10 g, r and z images; 20.6 arcmin from NGC 1433; not in NED, SIMBAD
  or the low-surface-brightness catalogues checked; no distance, so a background galaxy is not excluded.'
claim_type: new discovery
status: candidate
kind: dwarf-galaxy-candidate
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao, Ayan Mitra'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutout: findings/assets/roman-j034248-473222-dwarf-candidate/roman_f158.webp
  cutouts:
  - src: findings/assets/roman-j034248-473222-dwarf-candidate/roman_f158.webp
    label: Roman F158, mean of the 2026-11-05 and 2026-11-16 coadds (N up, E left)
  - src: findings/assets/roman-j034248-473222-dwarf-candidate/roman_f106.webp
    label: Roman F106, mean of two epochs
  - src: findings/assets/roman-j034248-473222-dwarf-candidate/roman_f087.webp
    label: Roman F087, mean of two epochs
  - src: findings/assets/roman-j034248-473222-dwarf-candidate/roman_f062.webp
    label: Roman F062, mean of two epochs
  - src: findings/assets/roman-j034248-473222-dwarf-candidate/roman_f184.webp
    label: Roman F184, mean of two epochs
  - src: findings/assets/roman-j034248-473222-dwarf-candidate/roman_f158_masked_smoothed.webp
    label: 'Detection image: F158, compact sources masked, Gaussian sigma 1.5 arcsec'
  - src: findings/assets/roman-j034248-473222-dwarf-candidate/legacy_dr10_grz.webp
    label: Legacy Surveys DR10 g, r, z (independent ground-based image)
  cutout_label: 51 arcsec on a side · Roman panels at 0.11 arcsec per pixel, asinh stretch · the fainter diffuse patch about 24 arcsec to the west is a separate detection below the classification cuts
  fov_arcsec: 51.2
  scale_label: 10" (0.90 kpc at 18.6 Mpc, 0.44 kpc at 9.0 Mpc)
coords:
  ra_deg: 55.70085
  dec_deg: -47.53943
  epoch_mjd: 61349.63
identifiers:
- Roman program 1089 diffuse detection N1433_r_0392
- ICRS 55.70085 -47.53943
summary_rows:
- label: size
  value: Re = 4.3 arcsec (semi-major)
  dim: Sersic n = 1.0, b/a = 0.87; injected models of this size and brightness come back at 0.87 to 1.50 times the true Re
- label: surface brightness
  value: <mu>e = 25.1 AB mag/arcsec2 (F158)
  dim: +0.32 / -0.11 from injected models; about 25.6 in r
- label: brightness
  value: F158 = 20.12 AB (Sersic total)
  dim: '+0.17 / -0.42 from injected models; within 2 Re: F062 20.74 ± 0.24, F087 20.51 ± 0.19, F106 20.37 ± 0.11, F129 20.46 ± 0.05, F158 20.32 ± 0.05, F184 20.43 ± 0.05'
- label: optical
  value: g = 21.30 ± 0.11, r = 20.79 ± 0.04, z = 20.43 ± 0.10
  dim: Legacy Surveys DR10 images, same ellipse of 2 Re; signal-to-noise 10, 27, 11
- label: detections
  value: 7 filters, 2 epochs, 3 detector positions
  dim: search signal-to-noise 14.0 (F158, first epoch), 15.1 (F129), 13.0 (F158, second epoch); 42 exposures of 60 s
- label: location
  value: 20.6 arcmin from NGC 1433
  dim: 112 kpc projected at 18.6 Mpc, 54 kpc at 9.0 Mpc
- label: if at NGC 1433
  value: Re 386 pc, M(F158) -11.2 at 18.6 Mpc
  dim: Re 187 pc, M(F158) -9.7 at 9.0 Mpc (inferred; no distance measured)
viewer_data:
  export_pill: Diffuse galaxy in seven Roman filters and in Legacy Surveys DR10
  plot:
    mode: spectrum
    x_label: Pivot wavelength (micron)
    y_label: Flux within 2 Re (microjansky)
    y_ref: 0
    legend_pos: top-right
    series:
    - label: Roman WFI, 2026-11-05
      color: '#2563eb'
      style: points
      points:
      - - 1.577
        - 26.18
        - 2.85
      - - 1.842
        - 24.35
        - 4.41
      - - 0.869
        - 22.78
        - 4.93
      - - 2.125
        - 8.54
        - 4.1
      - - 0.62
        - 11.41
        - 6.15
      - - 1.06
        - 25.81
        - 0.52
      - - 1.293
        - 25.31
        - 3.01
    - label: Roman WFI, 2026-11-16/17
      color: '#dc2626'
      style: points
      points:
      - - 1.577
        - 27.18
        - 1.44
      - - 1.842
        - 24.54
        - 0.82
      - - 0.869
        - 22.37
        - 6.41
      - - 2.125
        - 12.72
        - 14.39
      - - 0.62
        - 19.42
        - 2.32
      - - 1.06
        - 30.98
        - 4.47
      - - 1.293
        - 23.49
        - 1.25
    - label: Legacy Surveys DR10 (g, r, z)
      color: '#16a34a'
      style: points
      points:
      - - 0.48
        - 11.0
        - 1.07
      - - 0.64
        - 17.48
        - 0.64
      - - 0.92
        - 24.5
        - 2.24
reproduce:
  command: sh findings/code/roman-j034248-473222-dwarf-candidate/run_all.sh
  files:
  - path: findings/code/roman-j034248-473222-dwarf-candidate/run_all.sh
    label: Commands in the order they were run
  - path: findings/code/roman-j034248-473222-dwarf-candidate/RULES_2026-12-11.md
    label: Selection rules written before the search, with every dated amendment
  - path: findings/code/roman-j034248-473222-dwarf-candidate/SUMMARY.txt
    label: 'Numbers of the whole search: fields, depth, completeness, known-object recovery, channel B'
  - path: findings/code/roman-j034248-473222-dwarf-candidate/photometry.csv
    label: Combined photometry per filter (the plotted points) and Legacy Surveys g, r, z
  - path: findings/code/roman-j034248-473222-dwarf-candidate/plot_series.json
    label: Plot series of the viewer
  - path: findings/code/roman-j034248-473222-dwarf-candidate/candidate_phot_per_visit.csv
    label: Aperture photometry in each of the 14 visit coadds
  - path: findings/code/roman-j034248-473222-dwarf-candidate/candidate_exposures.csv
    label: Single exposures covering the position, with detector and start time
  - path: findings/code/roman-j034248-473222-dwarf-candidate/candidate_checks.txt
    label: Detector pixel positions, catalogue sources inside 2 Re, source-catalogue queries
  - path: findings/code/roman-j034248-473222-dwarf-candidate/candidate_f213_check.txt
    label: F213/F184 flux ratios of compact sources in the same cutouts against the candidate
  - path: findings/code/roman-j034248-473222-dwarf-candidate/candidate_legacy_phot.csv
    label: Aperture photometry on the Legacy Surveys DR10 g, r, z images
  - path: findings/code/roman-j034248-473222-dwarf-candidate/novelty.csv
    label: Cone-search results per source for four detections of this field
  - path: findings/code/roman-j034248-473222-dwarf-candidate/novelty_status.txt
    label: Which services answered, with the control result of each
  - path: findings/code/roman-j034248-473222-dwarf-candidate/tables_N1433.txt
    label: 'Field tables in one file: cut flow, injection completeness, fit errors from injections, classification list with classes, known-object recovery, diffuse-light survival'
  - path: findings/code/roman-j034248-473222-dwarf-candidate/tables_other_fields.txt
    label: The same tables for Fornax A, the cluster field and COSMOS, and the channel-B thresholds, overdensity lists and completeness
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a01_hosts.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a02_process_cells.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a03_known.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a04_mosaic_detect.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a05_candidates.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a06_measure.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a07_known_recovery.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a08_novelty.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a09_diffuse_survival.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a10_pages.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a11_vet_xmatch.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a12_exposure_check.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a13_summary.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a14_candidate.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a15_inj_errors.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a16_assets.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a17_make_entry.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a18_f213_check.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/a19_coadd_vs_exposure.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/b01_fetch_cats.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/b02_merge.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/b03_density.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/b04_inspect.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/b05_lum_scale.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/calio.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/dwlib.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/l3io.py
    label: Script
  - path: findings/code/roman-j034248-473222-dwarf-candidate/runq.py
    label: Script
  repo: null
  data_inputs: Roman public commissioning release, program 1089, L2/L3/L4 products under stpubdata/roman/public/1089 (visits 03032001001001 to 03032001007001 and 05033001001001 to 05033001007001); Legacy
    Surveys DR10 cutout service
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning program 1089 ''CAR-922: Gap Filling Opportunities 1'' (PI Christina Hedges, as listed by MAST); data processed and
    served by the Roman Science Operations Center at STScI (MAST). Independent images: DESI Legacy Imaging Surveys DR10 (DECam).'
  measured_by: '@pmcao, Anna Cao, Alex Cao and Ayan Mitra, with the analysis carried out by Claude (AI agents) on the public products'
  found_by: '@pmcao, Anna Cao, Alex Cao and Ayan Mitra, with Claude (AI agents)'
data:
  survey: Roman Space Telescope WFI commissioning data, program 1089 (field containing NGC 1433)
  release: First public commissioning release; bucket listing of 2026-12-11
  usage_rules: Public, non-proprietary data served from the STScI public bucket. Roman cutouts are derived from the public L3 coadds; the Legacy Surveys cutout comes from the public DR10 viewer.
known_check:
  date: '2026-12-12'
  sources:
  - 'NED (TAP cone, all object types, 10 arcsec; control cone on NGC 1433 returned 5 objects): none'
  - 'SIMBAD (TAP cone at the Harvard mirror, all object types, 10 arcsec; control cone on NGC 1433 returned 3 objects; the Strasbourg mirror did not answer): none'
  - 'VizieR (CfA mirror) cone of 10 arcsec in 16 catalogues (control: NGC 1433 returned from the 50 Mpc Galaxy Catalog; when the field lists of the same catalogues were fetched, each was tested by re-finding
    one of its own rows): 50 Mpc Galaxy Catalog, Updated Nearby Galaxy Catalog, Catalog of Neighboring Galaxies, DES Y3 low-surface-brightness galaxies (Tanoglidis+ 2021), SMUDGes III, IV and V, ELVES,
    MATLAS dwarfs, and seven Fornax catalogues (not relevant here): none. The catalogued DES object 15208, 13.3 arcmin away, is recovered by the same search'
  - 'Skydex position index (rebuilt 2026-12-12, 75803 positions; control returned its own entry): no entry within 30 arcsec'
  - 'NOT CHECKED: HyperLEDA (both mirrors refuse scripted requests, HTTP 403)'
  - 'NOT CHECKED: DES DR2 source catalogue (the control cone returned no table from the CfA VizieR mirror) and the Legacy Surveys DR10 Tractor catalogue (the viewer endpoint returned no JSON); the object
    is visible in the DR10 images, so a row for it may exist in either source catalogue'
  - 'NOT CHECKED: the SAGA satellite lists (not queried), and the literature beyond these catalogues'
  result: No catalogue entry found at the position in any source that answered; the object is visible in public Legacy Surveys DR10 images, so this is a first identification as a dwarf-galaxy candidate,
    not a first detection of the light.
reported_to: not yet
---

## Evidence
- **Blind search with fixed rules.** The F158 coadds of the NGC 1433 field (first epoch, 2026-11-05) were masked for compact sources, binned to 0.88 arcsec, background-subtracted on a 92 arcsec scale and smoothed with Gaussians of 1.5, 3 and 6 arcsec. Of 2012 peaks above signal-to-noise 5, 811 pass the confirmation, coverage, bright-star and bright-galaxy rules, 287 have a Sersic fit off the bounds with Re >= 2 arcsec and mean surface brightness fainter than 23, and 45 pass the cuts set for visual classification (signal-to-noise >= 7, Re >= 3 arcsec, fainter than 24, n <= 2.5). 2 of the 45 were classed as diffuse dwarf-like: the catalogued DES low-surface-brightness galaxy 15208 and this object. The rules, and every later change with its time and whether it came after seeing results, are in RULES_2026-12-11.md.
- **Seen repeatedly.** Search signal-to-noise 14.0, 15.1 and 13.0 in F158 (first epoch), F129 and F158 (second epoch, 2026-11-16). Forced photometry in a fixed ellipse detects it in every one of the fourteen visit coadds (seven filters, two epochs), weakly in F213, where the background is 8.0 times that of F158.
- **Not a detector artefact.** In single exposures the object falls at pixels (1160, 2073) and (2081, 1127) of detector WFI13 on 2026-11-05 and at (3911, 3502) on 2026-11-16. In the same search a persistence image in the Fornax A field passed every automatic rule and was rejected only by this test and by its absence from ground-based images.
- **Independent image.** Aperture photometry on the Legacy Surveys DR10 g, r and z images in the same ellipse gives signal-to-noise 10, 27 and 11. Legacy z (20.43) and Roman F087 (20.51), which cover nearly the same wavelengths, agree.
- **Controls.** Injected Sersic models (n = 1, b/a = 0.7) with Re = 4 arcsec pass every automatic rule at 50% down to a mean F158 surface brightness of 25.7 AB mag/arcsec2 in this field (tables_N1433.txt). The sign-inverted map gives 47 peaks against 2012. The same search in the Fornax A field recovers 23 of the 210 catalogued dwarf and low-surface-brightness galaxies through every rule (most of the rest have bright centres or lie inside the outline of a bright galaxy and are excluded by the rules), and 7 of the 7 objects it classed as diffuse dwarfs there are already catalogued. The visit coadds keep diffuse light: for six catalogued Fornax dwarfs the flux in the coadd is 1.044 +- 0.010 times the flux in the single exposures, relative to compact sources (coadd_vs_exposure section of tables_other_fields.txt).

## Measured
- Position (ICRS, Sersic centre in F158): 55.70085, -47.53943.
- F158 Sersic fit on the masked 0.88 arcsec image: Re = 4.27 arcsec (semi-major), n = 0.97, b/a = 0.87, mean surface brightness within Re 25.13 AB mag/arcsec2, total 20.12 AB. Injected models with Re = 4 arcsec and surface brightness 25 in this field come back with total magnitude off by -0.01 (16-84%: -0.42 to +0.17), Re ratio 1.03 (0.87 to 1.50), surface brightness off by -0.02 (-0.11 to +0.32); these ranges are the errors to use.
- Flux in an ellipse of 2 Re (about 85% of the light of an exponential profile), local sky from 3-5 Re, compact sources masked, mean of two epochs (AB): F062 20.74 ± 0.24, F087 20.51 ± 0.19, F106 20.37 ± 0.11, F129 20.46 ± 0.05, F158 20.32 ± 0.05, F184 20.43 ± 0.05, F213 21.53 ± 0.48. The error is the largest of the formal error, half the difference between epochs and 5%. Per-epoch values are in photometry.csv and candidate_phot_per_visit.csv.
- Legacy Surveys DR10 images, same ellipse: g = 21.30 ± 0.11, r = 20.79 ± 0.04, z = 20.43 ± 0.10; g - r = 0.50, r - F158 = 0.47.
- Resolved into stars: not shown. The pipeline catalogues list 13 (first epoch) and 11 (second epoch) sources with F158 between 25 and 27.5 inside 2 Re where 4.2 and 5.3 are expected from the surroundings (candidate_checks.txt); nearly all are flagged extended: pieces of the diffuse light, not demonstrably stars.
- F213 is low: 1.1 mag fainter than F184 (3.8 sigma on these errors). It is not a zero-point problem: 12 ordinary compact sources in the same cutouts have a median F213/F184 flux ratio of 1.09 and 0.95 in the two epochs, against 0.35 and 0.52 for this object (candidate_f213_check.txt). The F213 background is 8 times that of F158, and diffuse light is the most exposed to background structure; the deficit is unexplained and is left as an open question. In F158/F184 the object is bluer (1.08, 1.11) than the compact sources around it (0.86, 0.89).
- Angular separation from the centre of NGC 1433: 20.6 arcmin.

## Inferred
- If it lies at the distance of NGC 1433: projected separation 112 kpc, Re = 386 pc, M(F158) = -11.2, M(r) about -10.7 for 18.63 Mpc (PHANGS, Leroy et al. 2021); 54 kpc, 187 pc, -9.7 and -9.2 for 9.04 Mpc (50 Mpc Galaxy Catalog, Ohlson et al. 2024). The two published distances differ by a factor of two. Either set is in the range of known dwarf spheroidal and dwarf irregular satellites; that is a consistency statement, not evidence of association.
- Mean r-band surface brightness within Re about 25.6 mag/arcsec2 (from the r magnitude and the F158 shape).
- No distance has been measured. The colours do not separate a nearby dwarf from a more distant low-surface-brightness galaxy.

## Confidence
- That the object is real and extended: high; it is in 14 Roman coadds at three detector positions and in an independent survey.
- That it is uncatalogued as a galaxy: moderate; NED, SIMBAD and the low-surface-brightness catalogues listed under known_check return nothing, but HyperLEDA and two source catalogues could not be queried.
- That it is a dwarf galaxy rather than a background low-surface-brightness galaxy, and that it belongs to NGC 1433: not established. The classification as "diffuse dwarf-like" is a judgment made by eye on the cutouts. In this field the search found 2 such objects in 0.40 deg2 (2 of 45 classified), one of them already catalogued without a distance. The program-1061 field (0.45 deg2, 0.8 mag deeper, with a galaxy cluster in it and no nearby host) gave 5 among 90 classified, 3 of them in no dwarf or low-surface-brightness catalogue. The COSMOS field (0.45 deg2, no nearby host, 1.0 mag shallower) gave none among 5 classified. The counts therefore give no evidence that this field holds more such objects than the control fields, and a chance background object is a live alternative.

## Left out
- 43 other detections on the classification list in this field were classed as ordinary background galaxies, clumps of compact sources or artefacts (tables_N1433.txt). One elongated blue low-surface-brightness galaxy at 55.33665, -47.71350 was classed "unclear" and is not claimed.
- A fainter diffuse patch 24 arcsec west of this object (55.69112, -47.53942, search signal-to-noise 6.8) is below the classification cuts and was not assessed.
- The 242 detections in this field that pass the fit rule but not the classification cuts (signal-to-noise below 7, Re below 3 arcsec, brighter than 24 mag/arcsec2 or n above 2.5) were measured but not classified.
- The resolved-star search around NGC 300 and the diffuse searches in the Fornax A, COSMOS and one cluster field gave no new candidate; they are summarised in SUMMARY.txt.

## Open questions
- A redshift (optical spectroscopy or an HI detection) would settle membership.
- Deeper Roman imaging, or a surface-brightness-fluctuation measurement on stacked exposures of this field, could give a distance: scaling the red-giant-branch tip measured in this release for NGC 300 (F158 = 22.21 AB at 1.94 Mpc), the brightest red giants would have F158 = 25.6 at 9.04 Mpc and 27.1 at 18.63 Mpc; the single-visit catalogues here reach about 26.4.
- Is the fainter patch 24 arcsec away a companion?
- Why is the F213 flux a third to a half of the F184 flux when compact sources in the same images show no such drop?

## Reproduce
The scripts under findings/code/roman-j034248-473222-dwarf-candidate/ are the ones that were run; run_all.sh lists the commands in order. They read the public Roman products by HTTP range requests and need numpy, scipy, pandas, astropy, matplotlib, pillow and requests. a14_candidate.py, a12_exposure_check.py, a16_assets.py and a17_make_entry.py produce the numbers, cutouts and this page for the candidate; a02 to a11 are the search.

## Corrections
- 2026-12-12: Ayan Mitra added to the credit lines. No change to the measurements or the claim.
