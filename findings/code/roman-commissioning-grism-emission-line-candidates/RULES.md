# muse_grism frozen rules — written 2026-12-12 (after positive-control evaluation, before any candidate-sample extraction or search)

What had been seen before this file: WFSS inventory of the public bucket; SIMBAD field cones (control query NGC 6543 returned);
PFAC grism geometry on 167 detector-exposures and the hierarchical field model; extraction+stack of the CONTROL sample only
(414 objects: 131 DESI galaxies with secure z, 240 highz "gal", 36 vstar, 6 target, 1 tdwarf — of which 152 stacked on usable
detectors). One strong clean peak was seen in controls: gal_023600 (20.2 sigma at 1772 nm, fnu ratios ~1.0, cmag 22.7, both
time-halves strong). It will be treated as an ordinary member of the candidate sample below (same cuts, no pre-judgement);
its presence in controls is disclosed here. No candidate-sample spectrum has been extracted or searched yet.

## Validation summary that motivates these rules (controls only)
- Wavelength: per-detector hierarchical model (46b_hiermodel.py): global surface + per-exposure offset. Leave-one-out MAD:
  t_ref 2.6 px (WFI01), 2.0 px (WFI02), 3.9 px (WFI03) => wavelength zero-point accuracy ~2-4 nm (k~1.02-1.10 nm/px).
  a (trace column) LOO MAD 4.3 / 7.6 / 2.4 px. Detectors 6,8,10,11,12,13,14,15,16,17 do NOT pass (see hiermodel_summary.csv)
  and are excluded — exact failure point: per-star wavefit/centroid scatter and, on most of those detectors, almost no clean
  stars (sig~3.3px, clean 0-5 per exposure vs 13-20 on WFI01-03); the dispersion-along-rows assumption of code/highz/44
  fails there with the data in hand.
- Flux scale: DESI/vstar/gal continuum ratios (extracted fnu / catalogue SED) medians 1.29 / 0.75 / 1.05 with wide scatter;
  clean DESI example ratio 1.09. Pixel injections (47b, kinds target/cand): recovered/injected flux medians 0.95-0.98 at
  2,4,8,16e-17 erg/s/cm2 (3 target stacks). Injection S/N>=5 recovery in those stacks: 0/3, 0/3, 1/3, 3/3 respectively.
- DESI positive control: predicted [SIII]9069/9531, HeI10830, Pa_gamma, [FeII]12567, Pa_beta, [FeII]16440 at the DESI z:
  best-line S/N <=3.7 for all 12 stacked DESI galaxies (sigma_med 2-6e-17). Their expected NIR line fluxes (~1e-17) are
  below the stacked sigma, so DESI galaxies validate continuum/wavelength but do NOT demonstrate line recovery.
  Line recovery is demonstrated by (a) injections above and (b) clean strong peaks in gal controls with cmag>21,
  fnu ratio ~1 and both halves strong (e.g. gal_023600; see disclosure above).
- Contamination lesson from controls: the largest peaks in the whole control sample (S/N 27-143) are bright-neighbour
  traces: cmag_at_peak 14.5-18.0 and extracted/catalogue fnu 15-270. Hence the cmag and fnu-ratio cuts below are mandatory.

## Frozen search (PFAC, program 1088 grism, cached frames)
S1 Data: Level-2 grism detector-exposures of program 1088 with a cached frame in work/highz/spec/frames (137 det-exp),
     restricted to hiermodel-usable detectors WFI01, WFI02, WFI03 and exposures with a measured per-exposure offset.
     Extraction: 47b_extract.py (trace from hiermodel; sum within h=ceil(2 sigma) of trace; per-row sideband median
     12-60 px subtracted; 16 blank offsets +-14..56 px; cmag per row from sources.parquet traces).
     Stack: 49_stack.py GRISM (line-sum +-h rows minus running median over +-40 rows outside +-(h+3); inverse-variance
     mean over exposures with 4-sigma clip if >=6; sigma(lambda) = 1.4826*MAD of stacked blanks within +-25 nm;
     blank rows dropped only under traces of sources brighter than 21.0, following highz amendment F1).
S2 Sample: sources.parquet (PFAC master, read-only copy) with 18.0 <= m_f158 <= 22.5 and finite m_f106, m_f129, m_f184,
     and >=8 covering grism frames (40_coverage over the cached-exposure index). kind=cand (pixel injections on).
S3 Statistic (frozen): max_sn = maximum of flux(lambda)/sigma(lambda) over 1020-1900 nm in the stack (1 nm grid).
S4 Candidate pass (all required): max_sn >= 6.0; cmag at peak > 21.0; 0.6 <= fnu_ratio_med <= 1.7 (49_stack definition);
     h1 and h2 S/N within +-2 nm of peak both >= 2.5; n_frames >= 8; max_sn > blank_max_max (largest blank-offset peak
     in the same stack); peak lies in 1020-1900 nm (by S3). No other cuts may be added after unblinding except by dated amendment.
S5 Controls reported at the same cuts: (a) anti-line count: objects with min_sn <= -6 in sample and in controls;
     (b) blank-offset maxima distribution (49_stack blanks: blank_n_gt4 etc.); (c) control-sample kinds (vstar, desigal,
     gal, target) passing S4 — these are expected false positives / known objects, counted not claimed;
     (d) injection recovery vs injected flux at S/N>=6 (08_injections.py with threshold 6) on cand stacks, plus the
     control target stacks at S/N>=5 already measured.
S6 Vetting of passers (before any claim): 2-D rectified cutouts from the extraction files (kind=cand saves cut) inspected
     per object (line centred on trace, not a neighbour trace or zeroth-order spot); direct-image morphology from
     sources.parquet (r50/ext); dates/detectors span (from ext start fields — if only one date, the latent-image test
     10_latent.py is run and stated; stacked multi-date objects state the span); SIMBAD (Harvard TAP, control NGC 6543)
     and Skydex index (code/skydex/match.py, existing index, no rebuild) cones at 10 arcsec; DESI field list match.
     Known emission-line objects (PN/HII/WR/AGN in catalogues) are controls, not discoveries.
S7 Classification (cautious): line identifications from 12_classify.py (rest lines incl. Halpha, [NII], [OIII], Hb, [OII],
     [SIII], HeI, Pa_gamma, Pa_beta, [FeII]) with wavelength tolerance +-10 nm (box+jitter width); a class is stated only
     if >=2 lines of one redshift solution are present at S/N>=3 or one line is unambiguous (e.g. Pa_beta+[SIII] at z~0
     with morphology); otherwise "emission-line candidate, class undetermined". Measured vs inferred kept separate.

## Amendments
- 2026-12-12 (coordinator follow-up): the S6 latent-image test, first run for the six strongest passers, was completed for all 18 new candidates (582 predecessor pairs total, 0 hits; see latent_all.txt). This is completion of the already-required test, not a change to any cut or threshold; no candidate was removed. What had been seen: the frozen-cut pass list and the top-six latent results.
