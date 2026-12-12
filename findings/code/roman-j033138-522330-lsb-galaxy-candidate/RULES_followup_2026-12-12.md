# Follow-up rules (distance test, F213, further objects, further hosts)

Written 2026-12-12 03:59 UTC (clock read with date -u), BEFORE any of the measurements below was made. What had been seen: the published
cutouts of Roman J034248.2-473222 (search id N1433_r_0392), its aperture photometry, the catalogue-source counts inside 2 Re
(13 and 11 against 4.2 and 5.3 expected), the vetting pages of the four fields. Amendments are appended with the clock time
and whether they came after seeing results.

## S. Surface-brightness fluctuations (item 1)
- S1 images: visit coadds (0.055 arcsec), filters F158, F129, F106, each of the two epochs separately; cutout 120 arcsec.
- S2 masking: sources whose flux in a 0.2 arcsec radius aperture on the high-passed image, aperture-corrected, is brighter
  than 24.5 AB are masked with a 0.6 arcsec disc (1 mag brighter than the red-giant tip at 9.04 Mpc as scaled from NGC 300,
  so that red giants are not masked at any of the distances tested). Same threshold in galaxy and comparison regions.
- S3 high-pass: the image minus its masked Gaussian smoothing (sigma 1.5 arcsec); no galaxy model is subtracted.
- S4 statistic: sums X_i in 6x6 pixel bins (0.33 arcsec; bins with a masked pixel dropped). With M_i the mean galaxy flux
  per bin (F158 Sersic shape, normalised to the aperture flux of that image) and V_b the variance of X in the comparison
  region (elliptical radius 5 to 13 Re): fbar_raw = sum M_i (X_i^2 - V_b) / sum M_i^2 over bins inside 2 Re.
- S5 error and zero: the same weights placed at >= 30 positions in the comparison region of the same image; their mean
  must be consistent with zero and their scatter is the error (it contains noise, flat-field, correlated-pixel and
  background-galaxy terms).
- S6 controls by injection into the full-resolution pixels before any step: (a) smooth Sersic models with the candidate's
  shape and flux at >= 30 comparison positions: must return zero; (b) models of the same shape made of point sources of
  equal flux (so fbar is known) convolved with a Gaussian of the measured stellar FWHM, for fbar corresponding to
  mbar = 27, 28, 29, 30 AB: gives the response R = fbar_raw / fbar_true used to convert, and its scatter.
- S7 calibration: the same measurement on catalogued Fornax dwarfs in the Fornax A F158 coadd (19.8 Mpc) that pass rules
  A4-A8 with Re >= 2.8 arcsec; their F062-F158 colour from the same apertures is compared with the candidate's. Only F158
  has an empirical zero point; F129 and F106 are reported as fluctuation magnitudes and as consistency checks.
- S8 statement: mbar and its error per image; combined per filter; implied distance from the Fornax zero point with the
  scatter among calibrators as the systematic; and the significance with which 9.04 Mpc, 18.63 Mpc and >= 50 Mpc are allowed
  or excluded. A detection is claimed only if the combined signal is >= 3 sigma AND the comparison placements and smooth
  injections are consistent with zero. Otherwise the result is an upper limit on fbar (lower limit on distance) or "too noisy",
  with the number.
- S9 point sources: on the sum of the two epochs per filter, local maxima of the 0.2 arcsec aperture image above 3 sigma;
  counts inside 1 Re and 2 Re (elliptical) against the 5-13 Re region scaled by area, in 0.5 mag bins, F158 primary (the
  red-giant tip is brightest in AB near 1.6 micron at all three distances), F184 and F129 as checks; completeness from
  artificial stars added inside 2 Re. Expected numbers at each distance from the NGC 300 red-giant luminosity function
  shifted in distance and scaled to the candidate's luminosity.

## F. F213 (item 2)
- F1 photometry of the candidate with sky annuli 3-5, 5-8 and 8-12 Re, and with a plane fitted to the 3-8 Re annulus.
- F2 recovery of smooth models with the candidate's F184 flux injected into the F213 coadds at >= 20 comparison positions.
- F3 F213/F184 and F158/F184 in the same apertures for the other extended objects on the NGC 1433 vetting list (classes G
  and D, same rule for all): if diffuse objects in general are low in F213 the cause is in the images, not in this object.
- F4 the object in the single F213 exposures (L2 times the header conversion) against the coadd.
- The deficit is called resolved only if one of F1-F4 reproduces it for other objects or removes it; otherwise open.

## O. Further objects (item 3)
- N1433_r_1204 and C1061_r_0830, C1061_r_0861, C1061_r_1484: same photometry, detector positions, Legacy DR10 photometry
  and novelty check as the candidate. An object goes into a draft only if: detected in both Roman filters/epochs available,
  at >= 2 detector positions, S/N >= 5 in at least one Legacy band, Sersic fit off the bounds, and nothing in NED/SIMBAD/
  the dwarf catalogues within 10 arcsec other than survey source-list entries (which are reported).

## H. Further hosts (item 4)
- Host list: galaxies of the 50 Mpc Galaxy Catalog and the Updated Nearby Galaxy Catalog with distance <= 30 Mpc inside a
  detector polygon of any exposure, plus those whose centre is within 0.5 deg of one (table from a01_hosts.py).
- Diffuse search with rules A1-A8 unchanged. Because of the review budget the vetting cut for the NEW fields is stricter
  than amendment 9 and is fixed here before any of them is processed: S/N >= 10, Re >= 3 arcsec, <mu>e(F158) >= 24, n <= 2.5.
  (The candidate, S/N 14.0, passes this cut.) Classes as before. A class-D object is a candidate only if uncatalogued and
  passing the O-rules above.
- Resolved-star search (channel B rules as amended) only where the red-giant tip scaled from NGC 300 is at least 1.5 mag
  brighter than the catalogue depth (95th percentile magnitude) and the field is not confusion-limited.

### Amendment S-A1, 2026-12-12 04:08 UTC. MADE AFTER SEEING a three-placement test run on the first F158 image
- What was seen: the smooth-model control FAILED (smooth injections gave +0.0047 uJy, not zero) because the unsharp mask
  leaves the cusp of an exponential profile; the object's raw value in the same run was 0.0048 uJy (i.e. equal to the smooth
  control). Change, forced by the control: the azimuthal mean profile about the centre is subtracted before the high-pass
  (S3), and the smooth control is run both for round models and for models with the object's axis ratio at random position
  angles. The zero point and the error of the statistic are taken from the smooth-model injections with the object's axis
  ratio (they contain everything the comparison placements contain, plus the model-subtraction residual).

## Amendment S-A2 (2026-12-12 04:38 UTC, clock read) -- MADE AFTER SEEING the first S9 result (code/dwarfgal/s05_points.py)
What was seen: on the mean of the two F158 epochs, peaks of the 0.2 arcsec aperture image above 3 sigma number 23 inside 1 Re
against 3.1 expected from the 5-13 Re field, and 34 against 12.5 inside 2 Re, nearly all at 25.5-27.0 AB; F129 18 against 3.6,
F184 8 against 3.1. The numbers of red giants predicted from the NGC 300 luminosity function were 28.9 at 9.04 Mpc and 1.0 at
18.63 Mpc inside 2 Re.
Why this is not yet a result: S9 as written has no control for the smooth light of the object itself. The centre of an
exponential profile survives the 1.5 arcsec high-pass as a positive pedestal (the same effect that failed the first smooth
control of the fluctuation statistic, amendment S-A1); a pedestal of a fraction of the noise turns 2-sigma noise peaks into
3-sigma "sources" exactly where the galaxy is brightest. The S9 count is therefore NOT to be quoted as evidence on its own.
Changes, fixed now before any of them is run (code/dwarfgal/s06_points_control.py):
 1. The azimuthal mean profile about the centre is subtracted before the high-pass (as in S-A1), for the object and for every control.
 2. Smooth control: exponential models with the object's flux, Re and axis ratio 0.87 (random position angle) are injected at
    >= 30 comparison positions of the same image (grid of 4.5 Re spacing, >= 10 Re from the object, no source brighter than
    24.0 AB inside 2 Re, which is also true of the object) and counted identically. The same positions are counted without injection.
    The excess statistic is N(< R) - N(5-13 Re) x area ratio; its zero point and error are the mean and scatter of the
    smooth-model placements. A claim needs the object >= 3 scatter above the smooth-model mean, in F158, on the mean of the two epochs.
 3. Prediction through the same pipeline: model galaxies whose stars are drawn from the NGC 300 red-giant luminosity function
    of this release (tip to tip + 3 mag), shifted to 9.04 and 18.63 Mpc, with the number N = L_V x 5.81e-4 (and that number
    divided and multiplied by 1.6), the rest of the light smooth; injected at the same positions and counted identically.
 4. Epoch test: sources found in one epoch (25.5-27.0 AB) are measured at the same place in the other epoch; the fraction above
    2 sigma there is compared between the object (inside 1 and 2 Re), the field, the smooth models (noise peaks: a few per cent
    expected) and artificial stars of 26.25 AB added to both epochs.
 5. Magnitude range of the statistic: bins with artificial-star completeness >= 0.3 (as in S9), and separately 25.5-27.0 AB.

## Amendment S-A3 (2026-12-12 04:46 UTC, clock read) -- MADE AFTER SEEING a two-placement test of s06_points_control.py
What was seen (F158, mean of two epochs, two comparison positions only): with the profile subtracted the object has 15 peaks of
25.5-27.0 AB inside 1 Re and 23 inside 2 Re (excess +12.6 and +13.5); two smooth models gave -1.5 and -5.6; star models at
9.04 Mpc +9 to +14 (1 Re), at 18.63 Mpc -0.5 to +5.5; sources found in one epoch repeat in the other at 0.56-0.78 (artificial
stars 0.87-1.00, smooth models 0.14-0.33). The full 40-position run is not done yet.
Added test, fixed now: the point sources could be unresolved clumps of a more distant irregular galaxy instead of red giants.
Test (code/dwarfgal/s07_points_sed.py): sources of 25.5-27.0 AB selected in F158 in one epoch are measured in the OTHER epoch
(independent noise, so no selection bias) in F062, F087, F106, F129, F158, F184, F213 with the same 0.2 arcsec aperture after
the same profile subtraction and high-pass, each filter with its own aperture correction; the two directions are averaged.
The summed spectral energy distribution of the sources inside 1 Re (and 2 Re) is compared with (a) the same number of
field sources selected the same way (resampled for the error), (b) the integrated light of the object (2 Re aperture
photometry of the published entry), (c) NGC 300 red giants within 1 mag of the tip in this release (F062 - F158 and
F184 - F158). Reading: red giants are redder than the integrated light in F062 - F158; clumps of young stars are bluer.
No claim beyond "consistent with" either reading is to be made from this test, and the number of sources is small.
The luminosity function of the excess (counts per 0.5 mag against the 9.04 and 18.63 Mpc star models) is reported as measured.

## Amendment S-A4 (2026-12-12 05:58 UTC, clock read; written by the agent that resumed the paused work) -- RECORDS A CHANGE MADE AFTER SEEING RESULTS
What had been seen when the change was made (about 05:0x UTC, by the previous agent; not recorded at the time): the first S-A2 grid
(4.5 Re spacing, offset 0,0) gave only 12 comparison positions that meet the criteria, against the 30 or more asked for in S-A2 item 2,
and its result was known (object +12.6 inside 1 Re against smooth models +0.14 +- 1.71). Change: three more grids of the same spacing
offset by half a step (2.25,0 / 0,2.25 / 2.25,2.25 Re) are counted identically, and the 1 Re statistics use the union of all grids
(1 Re discs of different grids do not overlap; 2 Re discs do, so 2 Re numbers use the first grid only). The 2.25,0 grid was run
before the pause (21 positions, 33 in total); the other two were rerun after the pause. No other criterion was changed.
Note on the new-field vetting cut (S/N >= 10): it is already part of rule H as written at 03:59 UTC, before any new field was processed;
no amendment is needed for it.
