---
id: roman-j033138-522330-lsb-galaxy-candidate
name: Roman J033137.9-522330
short_description: 'Uncatalogued diffuse galaxy in the Abell 3128 field in five Roman filters; no distance: cluster member or foreground'
claim: 'Candidate low-surface-brightness galaxy in the field of the galaxy cluster Abell 3128 (z = 0.060): a diffuse object with effective radius 3.1 arcsec, mean surface brightness 25.3 AB mag/arcsec2
  and total magnitude 21.3 AB in F158, detected in five Roman WFI filters on two detectors and in the Legacy Surveys DR10 g and r images; 19 arcmin from the cluster centre; not in NED, SIMBAD or the low-surface-brightness
  catalogues checked. No distance is measured: at the cluster it would be an ultra-diffuse galaxy of Re about 3.6 kpc; a foreground dwarf is not excluded.'
claim_type: new discovery
status: candidate
kind: low-surface-brightness-galaxy-candidate
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutout: findings/assets/roman-j033138-522330-lsb-galaxy-candidate/roman_f158.webp
  cutouts:
  - src: findings/assets/roman-j033138-522330-lsb-galaxy-candidate/roman_f158.webp
    label: Roman F158 visit coadd, 2026-10-27 (N up, E left)
  - src: findings/assets/roman-j033138-522330-lsb-galaxy-candidate/roman_f106.webp
    label: Roman F106
  - src: findings/assets/roman-j033138-522330-lsb-galaxy-candidate/roman_f062.webp
    label: Roman F062
  - src: findings/assets/roman-j033138-522330-lsb-galaxy-candidate/roman_f146.webp
    label: Roman F146 (wide filter)
  - src: findings/assets/roman-j033138-522330-lsb-galaxy-candidate/roman_f213.webp
    label: Roman F213
  - src: findings/assets/roman-j033138-522330-lsb-galaxy-candidate/roman_f158_masked_smoothed.webp
    label: 'Detection image: F158, compact sources masked, Gaussian sigma 1.5 arcsec'
  - src: findings/assets/roman-j033138-522330-lsb-galaxy-candidate/legacy_dr10_grz.webp
    label: Legacy Surveys DR10 g, r, z (independent ground-based image)
  cutout_label: 50 arcsec on a side · Roman panels at 0.11 arcsec per pixel, asinh stretch
  fov_arcsec: 50.0
  scale_label: 10" (12 kpc at z = 0.060)
coords:
  ra_deg: 52.90786
  dec_deg: -52.39159
  epoch_mjd: 61340.08
identifiers:
- Roman program 1061 diffuse detection C1061_r_0861
- ICRS 52.90786 -52.39159
summary_rows:
- label: size
  value: Re = 3.1 arcsec (semi-major)
  dim: Sersic n = 0.6, b/a = 0.68, F158 fit on the masked 0.88 arcsec image
- label: surface brightness
  value: <mu>e = 25.3 AB mag/arcsec2 (F158)
  dim: about 25.7 in r (from the r magnitude and the F158 shape)
- label: brightness
  value: F158 = 21.25 AB (Sersic total)
  dim: 'within 2 Re: F062 22.00 ± 0.25, F106 21.47 ± 0.15, F146 21.46 ± 0.13, F158 21.26 ± 0.13, F213 21.61 ± 0.24'
- label: optical
  value: g = 22.34 ± 0.13, r = 21.85 ± 0.12
  dim: Legacy Surveys DR10 images, same ellipse of 2 Re; signal-to-noise 8.5, 9.4; z not detected (2.4)
- label: detections
  value: 5 Roman filters, 2 detectors, 1 date
  dim: search signal-to-noise 13.5 in F158 and 11.4 in F146; 10 exposures of 152 to 225 s on detectors WFI04 and WFI08
- label: location
  value: 19 arcmin from the centre of Abell 3128
  dim: 1.33 Mpc projected at z = 0.060 (NED; H0 = 70, flat, Omega_m = 0.3)
- label: if in the cluster
  value: Re 3.6 kpc, M(F158) -15.9
  dim: luminosity distance 269 Mpc (inferred from the cluster redshift; no distance measured for the object)
viewer_data:
  export_pill: Diffuse galaxy in five Roman filters and in Legacy Surveys DR10
  plot:
    mode: spectrum
    x_label: Pivot wavelength (micron)
    y_label: Flux within 2 Re (microjansky)
    y_ref: 0
    legend_pos: top-right
    series:
    - label: Roman WFI, 2026-10-26/27
      color: '#2563eb'
      style: points
      points:
      - - 0.62
        - 5.74
        - 1.31
      - - 1.06
        - 9.37
        - 1.27
      - - 1.464
        - 9.49
        - 1.14
      - - 1.577
        - 11.33
        - 1.35
      - - 2.125
        - 8.21
        - 1.8
    - label: Legacy Surveys DR10 (g, r, z)
      color: '#16a34a'
      style: points
      points:
      - - 0.48
        - 4.19
        - 0.49
      - - 0.64
        - 6.62
        - 0.7
      - - 0.92
        - 8.1
        - 3.31
reproduce:
  command: sh findings/code/roman-j033138-522330-lsb-galaxy-candidate/run_all.sh
  files:
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/run_all.sh
    label: Commands in the order they were run
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/RULES_2026-12-11.md
    label: Selection rules of the search, written before it was run, with every dated amendment
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/RULES_followup_2026-12-12.md
    label: Rules for this follow-up work, including rule O for further objects
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/photometry.csv
    label: Photometry per filter (the plotted points) and Legacy Surveys g, r, z
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/plot_series.json
    label: Plot series of the viewer
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/candidate_exposures.csv
    label: Single exposures covering the position, with detector and start time
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/novelty.csv
    label: Cone-search results per source for three detections of this field
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/novelty_status.txt
    label: Which services answered, with the control result of each
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/cluster_ned.txt
    label: NED clusters and groups within 0.6 degrees, NED objects within 20 arcsec of the three detections, redshift count
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/other_objects.txt
    label: Photometry of the two diffuse detections not claimed (C1061_r_1484, C1061_r_0830)
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/tables_C1061.txt
    label: 'Field tables in one file: cut flow, injection completeness, classification list with classes and cross-matches, known-object recovery'
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/a02_process_cells.py
    label: Script
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/a03_known.py
    label: Script
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/a04_mosaic_detect.py
    label: Script
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/a05_candidates.py
    label: Script
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/a06_measure.py
    label: Script
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/a08_novelty.py
    label: Script
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/a10_pages.py
    label: Script
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/a11_vet_xmatch.py
    label: Script
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/a14_candidate.py
    label: Script
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/a16_assets.py
    label: Script
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/a21_make_entry_c1061.py
    label: Script
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/dwlib.py
    label: Script
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/l3io.py
    label: Script
  - path: findings/code/roman-j033138-522330-lsb-galaxy-candidate/a01_hosts.py
    label: Script
  repo: null
  data_inputs: Roman public commissioning release, program 1061, L2/L3 products under stpubdata/roman/public/1061 (visits 01001001003001 to 01001001007001); Legacy Surveys DR10 cutout service; NED TAP
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning program 1061 ''CAR 169.3: Mosaics and Dithers - BOXGAP9 and SUB4/2, Imaging and Spectroscopy'' (investigator Joshua
    Schlieder, as given in the product headers); data processed and served by the Roman Science Operations Center at STScI (MAST). Independent images: DESI Legacy Imaging Surveys DR10 (DECam). Cluster name
    and redshifts: NASA/IPAC Extragalactic Database.'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)'
data:
  survey: Roman Space Telescope WFI commissioning data, program 1061 (field containing the galaxy cluster Abell 3128)
  release: First public commissioning release; bucket listing of 2026-12-11
  usage_rules: Public, non-proprietary data served from the STScI public bucket. Roman cutouts are derived from the public L3 coadds; the Legacy Surveys cutout comes from the public DR10 viewer.
known_check:
  date: '2026-12-12'
  sources:
  - 'NED (TAP cone, all object types, 10 arcsec; control cone on NGC 1433 returned 5 objects): none. Within 20 arcsec NED lists: WISEA J033139.30-522331.8 (G) at 12.6 arcsec; WISEA J033139.14-522321.0 (no
    type) at 14.4 arcsec; WINGS J033138.01-522345.8 (no type) at 16.1 arcsec; GALEXMSC J033139.26-522343.4 (G) at 19.2 arcsec; WINGS J033135.91-522338.2 (G) at 20.0 arcsec; all are separate compact sources
    or galaxies visible in the cutouts, none at the position of the diffuse object'
  - 'SIMBAD (TAP cone at the Harvard mirror, all object types, 10 arcsec; control cone on NGC 1433 returned 3 objects): none'
  - 'VizieR (CfA mirror) cone of 10 arcsec in 16 catalogues (control: NGC 1433 returned from the 50 Mpc Galaxy Catalog; each field list was tested by re-finding one of its own rows): 50 Mpc Galaxy Catalog,
    Updated Nearby Galaxy Catalog, Catalog of Neighboring Galaxies, DES Y3 low-surface-brightness galaxies (Tanoglidis+ 2021), SMUDGes III, IV and V, ELVES, MATLAS dwarfs, and seven Fornax catalogues (not
    relevant here): none. Two other diffuse galaxies of this field are in the DES catalogue (14601, 14599) and are recovered by the same search'
  - 'Skydex position index (rebuilt 2026-12-12, 81727 positions; control returned its own entry): no entry within 30 arcsec'
  - 'NOT CHECKED: HyperLEDA (refuses scripted requests, HTTP 403)'
  - 'NOT CHECKED: the WINGS / OmegaWINGS photometric catalogues of this cluster beyond what NED holds (NED lists WINGS sources in this field, none at this position), the DES DR2 and Legacy Surveys DR10
    source catalogues (the object is visible in the DR10 images, so a row for it may exist), and the literature on ultra-diffuse galaxies in Abell 3128'
  result: No catalogue entry found at the position in any source that answered. The object is visible in public Legacy Surveys DR10 images, so this is a first identification as a low-surface-brightness
    galaxy candidate, not a first detection of the light.
reported_to: not yet
---

## Evidence
- **Blind search with fixed rules.** The F158 coadd of the program 1061 field (one visit, 2026-10-27) was masked for compact sources, binned to 0.88 arcsec, background-subtracted on a 92 arcsec scale and smoothed with Gaussians of 1.5, 3 and 6 arcsec; this is the search that produced the entry roman-j034248-473222-dwarf-candidate, run here as a control field. Of 2825 peaks above signal-to-noise 5, 1042 pass the confirmation, coverage, bright-star and bright-galaxy rules, 537 have a Sersic fit off the bounds with Re >= 2 arcsec and mean surface brightness fainter than 23, and 90 pass the cuts set for visual classification (signal-to-noise >= 7, Re >= 3 arcsec, fainter than 24, n <= 2.5). 5 of the 90 were classed by eye as diffuse dwarf-like. Two are in the DES Y3 low-surface-brightness catalogue, one is a WINGS source in NED, one (C1061_r_1484) fails the rule below on the ground-based image, and this is the fifth.
- **Rule for an entry, fixed before measuring** (RULES_followup_2026-12-12.md, rule O): detected in the Roman filters, at two or more detector positions, signal-to-noise >= 5 in at least one Legacy Surveys band, Sersic fit off the bounds, nothing in NED, SIMBAD or the dwarf catalogues within 10 arcsec.
- **Five filters, two detectors.** Signal-to-noise 13.5 in the F158 search image and 11.4 in F146. Aperture photometry in a fixed ellipse of 2 Re gives signal-to-noise 4.4 (F062), 7.4 (F106), 8.3 (F146), 8.4 (F158) and 4.6 (F213). In each filter the position was observed on two detectors, WFI04 and WFI08, in exposures one to two and a half hours apart (10 exposures of 152 to 225 s); the coadds are the product measured, the single exposures were not measured separately.
- **Independent image; not a latent image.** Aperture photometry on the Legacy Surveys DR10 g, r and z images in the same ellipse gives signal-to-noise 8.5, 9.4 and 2.4. A ground-based detection from other years rules out a persistence image or other detector artefact; the Roman data are from one date (2026-10-26 to 2026-10-27), and the preceding-exposure persistence test was not run because of this.
- **Controls of the search.** Injected Sersic models (n = 1, b/a = 0.7) with Re = 4 arcsec pass every automatic rule at 50% down to a mean F158 surface brightness of 26.1 AB mag/arcsec2 in this field (tables_C1061.txt); 1 sigma per 0.88 arcsec block is 27.53 AB mag/arcsec2 over 0.45 deg2. The sign-inverted map gives 69 peaks against 2825.

## Measured
- Position (ICRS, Sersic centre in F158): 52.90786, -52.39159.
- F158 Sersic fit on the masked 0.88 arcsec image: Re = 3.10 arcsec (semi-major), n = 0.60, b/a = 0.68, mean surface brightness within Re 25.29 AB mag/arcsec2, total 21.25 AB. Fit errors were calibrated with injected models only in the NGC 1433 field of the same search (Re = 4 arcsec, surface brightness 25: total magnitude -0.42 to +0.17, Re ratio 0.87 to 1.50); this field is 0.8 mag deeper, so those ranges are upper bounds here, not a measurement.
- Flux in an ellipse of 2 Re (about 85% of the light of an exponential profile), local sky from 3-5 Re, compact sources masked (AB): F062 22.00 ± 0.25, F106 21.47 ± 0.15, F146 21.46 ± 0.13, F158 21.26 ± 0.13, F213 21.61 ± 0.24. Errors are the scatter of equal-area boxes in the sky annulus, with a floor of 5%.
- Legacy Surveys DR10 images, same ellipse: g = 22.34 ± 0.13, r = 21.85 ± 0.12; z is not detected (2.4 sigma). g - r = 0.50 ± 0.17; r - F158 = 0.59.
- Angular separation from the NED position of Abell 3128: 19.1 arcmin.

## Inferred
- The cluster. NED gives z = 0.0601 for Abell 3128; 477 galaxies with NED redshifts within 0.45 degrees of the field centre lie at 0.05 < z < 0.07 (median 0.0604). At that redshift (H0 = 70 km/s/Mpc, flat, Omega_m = 0.3) the luminosity distance is 269 Mpc and 1 arcsec is 1.16 kpc.
- If the object is in the cluster: Re = 3.6 kpc, M(F158) = -15.9, M(r) about -15.5, projected 1.33 Mpc from the cluster centre. With a mean r-band surface brightness of about 25.7 mag/arcsec2 within Re that is the size and surface brightness of an ultra-diffuse galaxy. This is a consistency statement, not a measurement of membership.
- If it is in the foreground: the catalogued galaxy between 1 and 30 Mpc with the smallest projected separation is IC1954 (11.5 Mpc in the 50 Mpc Galaxy Catalog), 29 arcmin away, 97 kpc projected; at that distance Re would be 172 pc and M(F158) -9.0.
- No distance has been measured, and the colours do not separate the two cases.

## Confidence
- That the object is real and extended: high; five Roman filters, two detectors, and an independent ground-based survey.
- That it is uncatalogued as a galaxy: moderate; NED, SIMBAD and the low-surface-brightness catalogues listed under known_check return nothing, but HyperLEDA, the deeper WINGS photometric catalogues and two source catalogues could not be queried.
- That it belongs to Abell 3128: plausible from the position in a rich cluster field, where 5 of the 90 classified detections are diffuse galaxies, but not established.
- The class "diffuse dwarf-like" is a judgment made by eye on the cutouts.

## Left out
- C1061_r_1484 (faint diffuse elongated patch without a bright centre; barely visible in Legacy; not in NED or the dwarf catalogues), at 52.57802, -52.78295, Re 5.9 arcsec, mean surface brightness 26.4: uncatalogued, but its Legacy Surveys signal-to-noise is 2.5, 4.5 and 3.8 in g, r and z, below the rule, and it lies next to two compact galaxies; not claimed (other_objects.txt).
- C1061_r_0830 at 52.37519, -52.78972 (Re 3.6 arcsec, surface brightness 24.7) is the NED source WINGS J032930.00-524722.8: already catalogued.
- The 85 other classified detections of this field are ordinary galaxies, clumps of compact sources or artefacts (tables_C1061.txt). The 447 detections that pass the fit rule but not the classification cuts were not classified.

## Open questions
- A redshift, or a count of such objects against cluster-centric radius in a wider field, would settle membership.
- F213 is low against F158 (0.72 in flux; signal-to-noise 4.6). A similar low F213 flux in the parent search's candidate was traced to the choice of sky annulus in that filter (follow-up to roman-j034248-473222-dwarf-candidate); the same may apply here and it was not tested.

## Reproduce
The scripts under findings/code/roman-j033138-522330-lsb-galaxy-candidate/ are the ones that were run; run_all.sh lists the commands in order (the lines for tag C1061 and a21_make_entry_c1061.py concern this object). They read the public Roman products by HTTP range requests and need numpy, scipy, pandas, astropy, matplotlib, pillow, pyyaml and requests.

## Corrections
None.
