# Close quasar-pair search in Roman commissioning L2 images: rules fixed before any parent object was measured

Written 2026-12-11 23:20 UTC. What had been looked at when this was written: the exposure index and field list
(`fields.csv`); column lists and row counts of the parent catalogues; the structure of one CRDS ePSF reference file;
and the fitting code run on four catalogue sources of one COSMOS detector strip chosen by brightness (none of them a
parent; one bright star, three faint sources) to check that it runs. No parent object, no control star sample, no
injection and no image of any quasar had been measured or viewed. Later changes go in "Amendments" at the bottom
with time and reason, and with a statement of whether results had been seen.

## 1. Data
- Fields: every in-focus `WFI_IMAGE` exposure (defocus 0) of programs 1009, 1012, 1013, 1015, 1016, 1020, 1023, 1024,
  1028, 1033, 1034, 1040, 1042, 1043, 1049, 1060, 1061, 1062, 1084, 1086, 1088, 1089, 1093, 1096 with wfi01 reference
  point at |b| >= 30 deg, more than 8 deg from the LMC centre and 5 deg from the SMC centre; grouped into fields by
  single linkage at 0.9 deg (`fields.csv`, 48 fields). Programs 1031, 1035, 1036, 1037 (defocused), the LMC, bulge,
  Kepler-field (|b| < 20), M13 and Galactic-plane programs are not used.
- Pixels: L2 `_cal.asdf` (data, err, dq) read as row strips by HTTP range requests; PSF: the CRDS ePSF library named in
  each file's header (4x oversampled, 9 positions per detector, interpolated bilinearly to the source position).
- Search filters per parent: filter A = first available of F158, F146, F129, F184, F106, F213, F087, F062 (in the field,
  covering the parent); filter B = first available of F062, F087, F106, F129 that differs from A. Up to 4 exposures per
  filter, chosen by a fixed rule: at most 2 per calendar date starting with the dates that have the most covering
  exposures, and within a date the exposures in which the parent lies farthest from a detector edge (>= 55 px required).
  Survivors are afterwards measured in every covering exposure of every filter and date.

## 2. Parent samples (live catalogue queries, logged in `queries.log`)
Spectroscopic: SDSS DR16Q (VizieR VII/289), DESI DR1 with SPECTYPE = QSO and ZWARN = 0 (V/161), Million Quasars v8
(VII/294; all types, type recorded). Gaia: DR3 `qso_candidates` (I/356) restricted to (gaia_crf_source or
host_galaxy_detected or classlabel_dsc_joint = quasar or vari_best_class_name = AGN), my reading of the purer subsample
of Gaia Collaboration, Bailer-Jones et al. 2023, or membership of Quaia (Storey-Fisher et al. 2024, J/ApJ/964/69).
Mid-infrared: Assef et al. 2018 (J/ApJS/234/23) R90 (90% reliability W1-W2 selection) as the main sample, C75 as a
lower-purity tier. X-ray: Chandra COSMOS-Legacy (Civano et al. 2016, J/ApJ/819/62) with the optical/IR counterparts of
Marchesi et al. 2016 (J/ApJ/817/34), CSC 2.1 (IX/70), 4XMM-DR13 (IX/69), eRASS1 main (J/A+A/682/A34; flag only).
Radio: VLA-COSMOS 3 GHz counterparts of Smolcic et al. 2017 (J/A+A/602/A2) with any of its AGN flags (X-ray, mid-IR,
SED, HLAGN, MLAGN, radio excess); FIRST (VIII/92) and VLASS epoch 1 (J/ApJS/255/30) elsewhere.
- Association: sources of different catalogues within 1.0 arcsec (optical, Gaia, radio counterparts), 1.5 arcsec
  (Chandra), 2.0 arcsec (WISE), 3.0 arcsec (XMM), 8 arcsec (eROSITA; never creates a parent) are one parent. Position
  priority: Gaia, SDSS, DESI, Marchesi optical counterpart, VLA counterpart, Milliquas, VLASS, FIRST, Chandra, WISE, XMM.
- Roman counterpart: brightest matched-filter peak within 0.5 arcsec of the adopted position (optical-quality
  positions), 1.0 arcsec (Chandra-only, radio-only), 1.5 arcsec (WISE-only), 2.5 arcsec (XMM-only). For WISE-only and
  XMM-only parents the counterpart identification is itself uncertain and is reported as such.
- Gaia indicators recorded for every parent with a Gaia match: ipd_frac_multi_peak (>= 10 is the multi-peak selection of
  Mannucci et al. 2022), RUWE (> 1.4), astrometric excess noise significance (> 2), proper-motion and parallax S/N.
- Tiers: T1 = spectroscopic quasar/AGN or Chandra/X-ray source with a counterpart or Gaia/Quaia quasar candidate or
  WISE R90; T2 = WISE C75 only, radio only, XMM only.

## 3. Measurement on each exposure (`psfphot.analyse`, identical for parents, control stars and injections)
- Cutout 97 x 97 px (+-5.3 arcsec). Background = clipped median of the 25-46 px annulus; the pipeline error map is
  scaled up if the annulus scatter exceeds it. Noise = sqrt(err^2 + (s x model)^2), s = PSF-model systematic.
  s is set, before parents are measured, to the value that brings the median one-PSF chi2 per pixel of control stars
  with S/N > 100 to 1 (start value 0.04).
- Pixels with DQ bit 0 (do not use) or bit 1 (saturated) are masked. An exposure is dropped for an object if any masked
  pixel lies within 1.6 px of the primary centre, or if the primary S/N < 20.
- Close channel: two-PSF + constant fit in a 13 x 13 px box (multi-start), compared with one PSF + constant in the same
  box and weights. Quantities: separation, position angle, flux ratio q = f2/f1 <= 1, dchi2 = chi2(1) - chi2(2),
  chi2(2)/n.
- Wide channel: matched-filter peaks (S/N >= 5, local maximum in 5 x 5) in the image after subtraction of the one-PSF
  model, 2.5 to 45.5 px from the primary; each fitted with the PSF in a 5 x 5 box; chi2 against the same fit with the
  PSF broadened by a 0.9 px Gaussian.

## 4. Per-exposure detection thresholds (set from the control stars only, never from the parents)
Control stars: Gaia DR3 sources in the same row strips with G 16-20.8, proper-motion or parallax S/N >= 5, not in
`qso_candidates`, up to 4 per 256-row chunk, those with the lowest CRC32 hash of the Gaia source id (so that the same stars are taken in every exposure). Bins of primary S/N: 20-50, 50-100, 100-300, > 300.
- Close detection: sep between 0.6 and 4.5 px, q >= 0.10, dchi2 >= the 99.5th percentile of dchi2 of control-star
  exposures in the same S/N bin, and chi2(2)/n <= the 99th percentile of the one-PSF chi2/n of control-star exposures in
  that bin (the object must be as well described by two point sources as a star is by one).
- Wide detection: S/N >= 6, q >= 0.03 recorded (candidates need q >= 0.10), PSF chi2 <= broadened-PSF chi2 (point-like),
  no masked pixel in its 5 x 5 box.

## 5. Per-object confirmation
- Detections are converted to sky offsets (east, north) with the local WCS Jacobian. A companion is CONFIRMED in a
  filter if detections in >= 2 exposures agree within 0.06 arcsec (close) or 0.08 arcsec (wide), in at least half of the
  usable exposures of that filter, with flux ratios within a factor 1.6 of their median.
- TWO-FILTER: confirmed in filter A or B and detected (same offset tolerance) in >= 1 exposure of the other filter.
  If the other filter has no usable exposure the companion is SINGLE-FILTER (kept, lower grade).
- Colour: d = (m_B - m_A)_companion - (m_B - m_A)_primary from the same exposures' fits. COMPARABLE if |d| <= 0.5 mag.

## 6. Candidate definition and grades
- A "candidate close quasar pair" (grade 1) needs all of: T1 parent; companion CONFIRMED and TWO-FILTER; projected
  separation 0.15 to 5.0 arcsec (lower edge replaced by the measured resolving limit if that is larger); q >= 0.10 in
  filter A; COMPARABLE colour; companion point-like in the wide channel or two-point-source model acceptable in the close
  channel; neither component a Gaia DR3 source with proper-motion or parallax S/N >= 5 (applied only where Gaia lists
  the component separately or the separation exceeds 0.7 arcsec; otherwise recorded as untestable); not a catalogued
  lensed quasar.
- Grade 2: as grade 1 but SINGLE-FILTER, or T2 parent, or colour difference between 0.5 and 1.0 mag.
- Everything else confirmed is "companion, not a pair candidate" and is only counted.
- For each grade 1/2 object the alternatives are tested as far as public data allow and reported: (a) foreground star
  (Gaia astrometry of each component, colour against the stellar locus of the control stars in the same filters),
  (b) lensed quasar (colour difference, flux-ratio stability between dates, a galaxy between the images in the
  two-PSF residual, lens catalogues), (c) inactive companion (point-likeness, X-ray/radio position against both
  components, variability of the companion), (d) chance projection of two AGN (redshifts where any exist).
  Without spectra of both components nothing is called confirmed. Which component carries the independent evidence of
  activity is stated; for WISE, XMM and eROSITA that is the blend.
- Images are viewed only for grade 1/2 objects, for the positive controls, and for an equal number of control stars
  with confirmed companions drawn at random.

## 7. Controls and statistics (reported whether or not any candidate survives)
- Negative: the identical search around the control stars. Companion rate per object in separation bins
  0.07-0.15, 0.15-0.3, 0.3-0.6, 0.6-1.2, 1.2-2.5, 2.5-5.0 arcsec for q >= 0.10 (and q >= 0.03 in the wide channel),
  for stars and for parents, restricted to primaries with median S/N >= 60 (able to show a q = 0.1 companion at S/N 6),
  with the excess (parents minus stars scaled to the same number) and its Poisson significance. Stars include physical
  binaries, so this excess is conservative.
- Chance projections: surface density of wide-channel detections 2.5-5.0 arcsec from the primaries, extrapolated inward
  by area, compared with the counts inside 2.5 arcsec.
- Positive: catalogued dual/binary quasars, quasar pairs and lensed quasars inside the footprints (VizieR tables found by
  keyword search, the lens agent's copy of lenscat, the Skydex index): each is run through the same chain and its
  outcome reported.
- Injections: artificial companions built from the ePSF model added to real parent cutouts (all exposures of the
  object at the same sky offset and flux ratio): separations 0.05 to 5 arcsec (log-uniform), q from 0.03 to 1
  (log-uniform), random position angle; efficiency = fraction CONFIRMED in filter A, by separation, q and primary S/N.
  The resolving limit quoted is the separation at which this efficiency reaches 50% for q >= 0.3 and primary S/N >= 60.
  Because model injections are optimistic if the PSF model is imperfect, a second test injects scaled images of real
  bright stars from the same strips (integer-pixel shifts, single-exposure detection only) and the two single-exposure
  efficiencies are compared.
- Reverse search (no parent catalogue): pairs of point-like Roman sources 0.3 to 3 arcsec apart whose colours in all
  available filter pairs agree within 0.3 mag and lie off the control-star locus, neither with significant Gaia motion;
  the expected number of chance pairs is computed from the measured density of point-like sources per field.
  Done after the parent search, in the multi-filter fields, if time allows; otherwise reported as not done.

## 8. Outcome
- If no grade 1 object survives the checks, the result is the companion-rate comparison and the injection sensitivity.
  Rules are not loosened to produce a candidate.

## Amendments
(none yet)
- A1, 2026-12-11 23:45 UTC (before any cutout was fetched or measured; no results seen). Implementation details of
  the harvest, fixed for cost reasons: (i) a parent-exposure row is fetched only if the L4 per-exposure catalogue has
  a source within (identification radius + 0.3 arcsec) of the parent with PSF or 0.4-arcsec-aperture S/N >= 10
  (the rule of section 3 drops exposures with primary S/N < 20 anyway; rows not fetched are listed in `cut/skipped_*.csv`);
  (ii) sky-to-pixel mapping is a polynomial (order 5, or 3 below 150 stars) fitted to the L4 catalogue's own PSF
  positions instead of the gwcs object; (iii) each cutout is centred on the brightest 3 x 3-smoothed pixel within the
  identification radius, and the fit then identifies the primary within 2 px of the cutout centre.
- A2, 2026-12-12 00:05 UTC (after running the fit on 39 control-star cutouts of two COSMOS detector-exposures in a
  code test; no parent measured, no parent result seen). The close-channel threshold of section 4 is restated so that
  it controls the false-detection rate directly: in each primary-S/N bin the dchi2 threshold is the smallest value for
  which at most 0.5% of ALL control-star exposures of that bin give a close detection (sep 0.6-4.5 px, q >= 0.10,
  dchi2 above threshold, chi2(2)/n cut). Reason: PSF-model mismatch makes most bright stars prefer a second component at
  0.3-0.5 px, below the 0.6 px floor; taking the percentile over all two-PSF solutions regardless of separation would
  let those unusable solutions set the threshold. A Gaussian broadening of the model PSF (0.15-0.5 px) was tried on the
  same 39 stars and did not improve the one-PSF chi2 (2.05 -> 2.02, 4.3, 12, 34), so the model is used as delivered.
- A3, 2026-12-12 00:35 UTC (after measuring 425 control-star exposures in F062 for the calibration of s; no parent
  measured). (i) The Gaia control stars all have S/N > 90 (G < 20.8), so they cannot set thresholds for parents of
  S/N 20-100. A second control class "F" is added: unresolved L4-catalogue sources (is_extended false, psf_flags 0) of
  catalogue S/N 15-120, at least 6 arcsec from any parent, up to 3 per chunk (lowest hash of the 2-arcsec sky cell).
  They are not guaranteed to be stars (compact galaxies and uncatalogued AGN are included), which makes thresholds and
  control rates derived from them conservative. Thresholds per S/N bin use Gaia stars and F sources together; the
  companion-rate comparison is reported against each class separately. (ii) s is set per filter
  (first measurement: F062 median chi2/n of S/N > 100 Gaia stars = 1.28, 1.11, 0.99 for s = 0.03, 0.05, 0.07).
- A4, 2026-12-12 01:10 UTC (after the parent table was built: 47,251 parents inside the footprints, 176,779
  parent-exposure rows on 23,815 detector-exposures; no parent measured, COSMOS harvest about one fifth done). For
  cost, parents whose ONLY catalogue is the Assef et al. C75 list (31,364 objects, the low-reliability mid-infrared
  tier) are not searched outside COSMOS. In COSMOS they were already in the harvest; they are measured and reported as
  a separate class and cannot be grade 1 or 2 anywhere. This leaves 15,887 parents (12,689 T1, 3,198 T2) and 67,616
  rows on 16,583 detector-exposures. Section 2's tier definition is otherwise unchanged.
- A5, 2026-12-12 02:00 UTC (after running the chain on controls only: 2,183 Gaia-star and 4,938 faint-control
  cutouts of COSMOS, one sixth of the shards; no parent measured). The close-channel thresholds of A2 are refined:
  (i) per filter (pooled over filters where a filter has fewer than 200 control exposures in an S/N bin);
  (ii) per separation bin 0.6-1.2, 1.2-2.2, 2.2-4.5 px; (iii) the allowed false-detection fraction is 2.5% of the
  control exposures of a filter and S/N bin, split equally over the three separation bins, instead of 0.5% in total;
  (iv) the chi2(2)/n ceiling is the 95th instead of the 99th percentile of the controls' one-PSF chi2/n;
  (v) dchi2 > 30 always. Reason, seen in the controls: under A2 the thresholds were set by a handful of control stars
  with genuine neighbours at 0.15-0.5 arcsec (dchi2 of 1,000 to 11,000 on every exposure of the same star), not by
  PSF-model artefacts, giving thresholds of 1,460 and 5,262 in the two bright bins and a 99th-percentile chi2/n of 36
  and 181; a companion of flux ratio 0.1 to 0.2 beside a bright quasar could not have passed. The two-exposure
  position agreement of section 5 remains the main protection against artefacts, and the object-level false rate is
  still measured on the controls and reported. Also a speed change with no rule content: the least-squares fits stop
  at a position tolerance of 1e-4 px and the two best (not three) starts of the two-PSF fit are refined.
- A6, 2026-12-12 00:20 UTC (reverse search of section 7 made specific; written after looking only at the colours of
  labelled objects - 30,974 Gaia proper-motion stars, 358 SDSS DR16Q / DESI DR1 spectroscopic quasars and 1,718
  DESI galaxies in the merged catalogues - and before any pair was formed).
  Data: the 26 fields that have F062, F106, F158 and F213; one exposure per filter at the same pointing; the
  per-exposure L4 catalogues (PSF fluxes). List: F158 PSF S/N >= 20, psf_flags(F158) = 0, m(F158) <= 22.0 AB,
  matched within 0.15 arcsec to F062, F106 and F213 detections of PSF S/N >= 10.
  Point-like: is_extended false in F158 and in F106.
  Quasar-like colour: K-band excess (the KX method, Warren, Hewett & Foltz 2000, MNRAS 312, 827) in Roman bands:
  kx = (F158 - F213) - L(F062 - F106) - o_field, where L is the median stellar locus of the proper-motion stars in
  0.2 mag bins of F062 - F106 and o_field the median residual of each field's own stars (zero-point differences of
  up to 0.39 mag between fields were seen). Cut: kx >= 0.25 and kx >= 5 sigma(kx), and F062 - F106 <= 1.0.
  No proper motion: if matched to Gaia DR3 within 0.3 arcsec, proper motion and parallax both below 3 sigma.
  Measured on the labelled sets before the magnitude limit: 87.7% of the spectroscopic quasars pass the colour cut,
  43.9% pass colour and point-likeness (52% of them are flagged extended in F158 or F106), 0.16% of the
  proper-motion stars and 0.12% of the DESI galaxies pass colour and point-likeness.
  Pair: two selected sources separated by 0.3 to 5 arcsec. Also counted, for the chance rates: a selected source
  with any other point-like list source ("mixed" pairs). Expected chance numbers: (i) Poisson from each field's
  measured surface densities, (ii) the counts of the same pair types at 10 to 40 arcsec scaled by area.
  The separation below which the catalogue stops listing both members of a pair is read from the separation
  histogram of all point-like pairs. Every pair found is then fitted in the pixels (section 6 follow-up) and tested
  against the alternatives of section 8; with one exposure per filter there is no two-exposure confirmation, so the
  second filter and the pixel fit take that role.
- Correction of time stamps, 2026-12-12 00:16 UTC (clock read with `date -u`). The times written on the header and on
  A1 to A5 were estimates entered without reading the clock and run ahead of it; their order is right. Times
  reconstructed from file modification times (UTC): rules written between 23:06 (field list) and 23:19 (first cutout
  test) on 2026-12-11; A1 about 23:18; A2 about 23:22 (after `tmp/mtest_0.parquet`, 23:21:54); A3 about 23:31
  (after `tmp/cal`, 23:29:58); A4 about 23:46 (after `parents.csv`, 23:45:21); A5 about 00:05 on 2026-12-12
  (`sel.py`, 00:05:45); A6 00:14 (this file, 00:14:35). No parent object had been measured before 00:07:46 UTC, when
  the COSMOS measurement run started; the first selection run on parents is noted below when it happens.
- Note on s (section 3), 2026-12-12 00:39 UTC, before any non-COSMOS parent was measured: values in `sys.json`.
  F062 0.084 and F158 0.050 from 238 and 247 COSMOS control stars (`sys_F19.csv`; used for the COSMOS measurement
  and kept for the other fields, where the same calibration on 131 and 253 stars gives 0.077 and 0.040);
  F087 0.072 (37 stars), F106 0.042 (212), F146 0.042 (159) from the control stars of the other fields harvested
  so far (`sys_rest.csv`). F129, F184 and F213 had 16, 2 and 16 control stars with S/N > 100 at that time, too few
  for the rule (> 20); they take the F106 value 0.042. These three are filter A for 127 of the 15,887 parents.
- Log, 2026-12-12 01:09 UTC: first selection run that includes parents: COSMOS alone (`sel_F19/`), thresholds from
  the COSMOS control exposures only. It is a preliminary pass (code check, start of the positive-control dossiers).
  The final selection uses the thresholds from the control exposures of all fields, as section 4 says; any
  difference between the two passes for COSMOS parents is reported.
- A7, 2026-12-12 01:20 UTC. Made AFTER seeing aggregate numbers of the preliminary COSMOS pass (no individual
  parent, image or candidate list had been looked at): 19.1% of usable parent exposures gave a close-channel
  detection against 2.3% (stars) and 2.2% (faint controls), and 270 "confirmed companions" at 0.15-0.30 arcsec
  among 2,202 parents with S/N >= 20 against 18 among 6,143 controls, while parents with S/N >= 60 showed none
  there (0 of 924). Cause: most COSMOS parents (X-ray and radio AGN) are resolved galaxies; two PSFs 1.5-2.5 px
  apart fit a resolved galaxy better than one PSF, and at S/N 20-50 the chi2(2)/n ceiling taken from the faint
  controls (6 to 7) does not reject them. The close channel as written measures "not a single point source", not
  "two point sources". Change: a close detection additionally requires that the two-PSF model has a LOWER chi2 than
  a single resolved source (the PSF convolved with an elliptical Gaussian, free position, widths and angle) fitted
  in the same box with the same weights; both models have 7 free parameters, so no threshold is tuned. The fit is
  made wherever the pre-conditions hold (sep 0.6-4.5 px, q >= 0.10, dchi2 > 30) for parents, controls and injections
  alike (`psfphot.fitext`; post-pass `06c_extfit.py` for cutouts measured earlier). Code test on 24 parent exposures
  drawn at random from the 7,172 with the pre-conditions and on 24 control stars with an injected model companion
  (0.8-4 px, q 0.1-1): the resolved-source model won in 24 of 24 parents, the two-PSF model in 24 of 24 injections.
  Consequence for the claim: a pair is only recognised if both components are point-like at Roman resolution; a
  point nucleus with a resolved companion nucleus is not a detection in the close channel.
  (A7, continued) The dchi2 thresholds of A5 are computed from the control exposures that pass the same test, so
  the allowed false-detection fraction (2.5% of control exposures per filter and S/N bin) keeps its meaning.
- Note, 2026-12-12 01:25 UTC (cost; no result involved): outside COSMOS and outside the first 104 cutout shards
  (`meas/rest_listA.txt`), one third of the control objects are measured (CRC32 of the object id divisible by 3; the
  same objects in every exposure), all parents are measured. The harvest takes about 6 control cutouts for every
  parent cutout there, more than the thresholds and the control rates need.

### Note (2026-12-12T02:21Z): harvest order outside COSMOS
The image harvest is limited by the 10-request politeness cap to about 0.3 detector-exposures per second.
Fields are therefore taken in order of parents per detector-exposure: after F33/F35/F04/F13/F27, F01, then F02,
then F03/F09/F05/F34, then F37 (single filter F106, so no grade-1 candidate is possible there). The harvest is
stopped on the clock, not on any result; fields not reached are reported as not searched. This order was set
without looking at any measurement from those fields (none exist).
- Decision (2026-12-12T02:37Z), on the clock and before any measurement outside COSMOS had been selected or graded: the harvest
  ends after F02. Not read and therefore not searched: F03, F05, F09, F34 and F37 (F37 has F106 only). The two F37
  parents that are catalogued dual-AGN candidates (F37_01295, F37_00662) are read separately as positive controls
  (`jobs_pc.csv`, `cut_pc/`); they are scored with the thresholds of the other fields and are not part of any rate.
- Note (2026-12-12T02:42Z): positive control added after an arXiv listing search (`lit/q*.xml`): CID-42
  (COSMOS J100043.15+020637.2; Comerford et al. 2009, arXiv:0906.3517; Li et al. 2023, arXiv:2307.05852), two cores
  about 0.5 arcsec apart, in `known/extra_controls.csv`. Its score in the preliminary COSMOS pass was looked up in the
  same step that added it; it is reported whatever it is. The COSMOS-Web dual and offset AGN candidates of Li et al.
  2024 (arXiv:2405.14980) were not found as a table on VizieR and are not used.
- Note (2026-12-12T02:50Z): a first multi-field selection (`sel_prelim/`) was run on the cutouts measured by then
  (COSMOS, lists A-D; without F01, F02 and the two F37 controls) to test the code path. Its grade counts and the
  comparison with controls were seen before the final selection (`sel/`, all measured cutouts) was run; no rule,
  threshold or grade definition was changed between the two. Both sets of numbers are kept.
- Change to the tests of alternatives (2026-12-12T02:53Z; written before the tests were run on any object outside
  COSMOS, after the COSMOS outcomes had been seen): in the 26 fields with F062, F106, F158 and F213 the K-excess
  colour kx of A6 is looked up for each component in the per-exposure catalogues. A companion that is not flagged
  extended and has sigma(kx) <= 0.05 and no K excess is counted as a star.
  Tightened at 03:13Z after the outcomes had been seen: "no K excess" is written as kx <= 0.10 (all companions
  rejected this way have kx <= 0.07, so no outcome changed); and a K excess counts as AGN evidence for a companion
  only if the source is in the registered colour-selected list of A6 (point-like, F158 <= 22). The first version
  counted any K excess, which made F42_00075 (companion F158 = 22.6, flagged extended) a "candidate"; under the
  registered A6 definition it is not one. This is the stricter reading and it removes a candidate; it is reported.
- Extra checks of two objects after they had been seen (2026-12-12T03:00-03:10Z), reported as such:
  (i) F42_00075: both components fitted in all seven filters of the field (`cand/full_F42_00075/`).
  (ii) F35_00217 + F35_00216, two Gaia quasar candidates 1.61 arcsec apart (each is the other's companion): fitted in
  F062, F146 and F184 at every date (`cand/full_F35_00217/`), and placed in the (F062-F146, F146-F184) plane of the
  public per-exposure catalogues against unresolved sources and the spectroscopic quasars of the same footprint
  (`17_pair_f35.py`, tolerance 0.10 mag as for kx). The fainter component lies on the stellar locus; the result
  enters the tests of alternatives through `extra_evidence.csv`. A companion that is itself a parent also brings
  its catalogue redshift into the projection test (added at the same time, because the two mirror entries of this
  pair had received different outcomes).
- Known limitation found in the same step: the all-exposure two-PSF fit of `10_dossier.py` and the registered
  search measurement do not always agree on the primary flux. For most grade-1 primaries they agree within 0.1 mag,
  but for about one in five (resolved hosts, and the brightest point sources, where the fit is weighted towards the
  PSF wings by the systematic term) the dossier flux is more than 0.3 mag brighter, and for the bright F35_00217
  it is 0.2 to 0.7 mag brighter than the public catalogue PSF flux, which agrees with the dossier to 0.02 mag for
  its fainter neighbour. Grades and the flux ratios quoted in the report use the registered search measurement;
  the dossier is used for positions, for which component a catalogue source belongs to, and for the panels.

### Amendment A8 (2026-12-12T03:20Z): three fields left out; comparison with the controls of the same field
Made AFTER the final selection had been run and its counts per field had been seen (`sel/g1like_by_field.csv`);
no image and no single object of the fields concerned had been looked at.
- What was seen: with F01 added, the number of companions passing the grade-1 measurement criteria rose from 67 to
  129 for T1 parents and from 7 to 75 for T2, against 112.5 and 34.8 expected from the pooled S/N-matched controls.
  59 + 67 of them are in F01, which is centred on the nearby galaxy NGC 300: its "parents" are mostly sources in
  that galaxy (Gaia candidates with redshift estimates up to 6, X-ray binaries) and its resolved stars give chance
  companions. The controls of F01 itself have 0.54 such companions per object, parents 0.24. Two more fields have
  control rates far above the rest: F27 (0.27 per control object; 88 exposures at 5 pointings, so detector artefacts
  repeat at the same sky offset) and F13 (0.12; 9 degrees from the LMC centre, in its outer stellar halo). The next highest field has 0.038.
- Change 1: fields in which more than one control object in ten has a companion passing the grade-1 measurement
  criteria are left out of the grades, the rates and the control samples: F01, F13, F27 (`14_grade.py --exclude`).
  They hold 521, 274 and 136 measured parents. The objects of these fields that passed the criteria (126, 0 and 1
  companions) are not candidates and were not examined one by one. The comparison with no field left out is kept
  in `g1like_vs_controls_allfields.csv`.
- Change 2: because the chance rate differs so much between fields, the pooled comparison used so far (`14_grade.py`: controls matched
  in filter and S/N over all fields) is supplemented by a comparison with the controls of the same field, filter
  and S/N class (20-50, 50-150, > 150; cells with fewer than 10 controls are not used):
  `g1like_field_matched.csv`. Both are reported. The pooled comparison of the preliminary run (67 against
  74.3 +- 8.3, "no excess") was biased high in its expectation by the controls of F13 and F27; that statement is
  withdrawn.
- Extra check of a third object after it had been seen on the contact sheet (2026-12-12T03:32Z): F35_00287, a Gaia
  quasar candidate with a point-like companion 0.73 arcsec away (the closest pair of two point sources in the
  list). Both components were fitted in the seven filters that cover it (`cand/full_F35_00287/`) and placed on the
  same three-band stellar locus (`17_pair_f35.py`). Both lie on it and both get fainter from F087 to F184; the
  spectroscopic quasars of the field lie a median 0.34 mag to the red of that locus. Entered through
  `extra_evidence.csv` like the other.
- Viewing step (2026-12-12T03:27Z): contact sheets of the 61 grade-1 companions and of 61 control-star companions
  drawn at random (`20_sheets.py`, seed in the script) were looked at after the grades were fixed. Nothing was
  regraded from the images; what was seen is described in the report as description only.
- Bookkeeping correction (2026-12-12T03:47Z, after the grades and outcomes were final; no grade, threshold or
  outcome changed): two parents of the unread field F37 (F37_01295, F37_00662) had been fetched only as members of
  listed dual-AGN candidates (`jobs_pc.csv`). One of them has two usable exposures and had been counted among the
  measured parents. `19_report.py` now counts as searched only parents of fields in which the search harvest read
  at least one detector-exposure: 6,663 parents in 40 fields (before: 6,664 in 41). The pooled comparison of
  `14_grade.py` was not rerun and still has these two objects in its denominator (2 of 6,773 strong-parent
  entries, none with a passing companion); the field-matched comparison never contained them.
- Machine limit (2026-12-12T03:45Z): the load limit for starting workers was lowered from 50 to 28 by the
  coordinator after all analysis workers of this search had finished; `queue.sh` now tests 28.
- Correction of the 03:47Z bookkeeping note (2026-12-12T03:58Z): the two F37 positive-control objects were never in the pooled
  comparison (its 6,773 strong-parent entries are those measured in F158 and F146 only). See
  RULES_followup_2026-12-12.md, which also records an error found in the control normalisation (amendment FA1).
