#!/bin/sh
# Low-surface-brightness dwarf search in the Roman commissioning release: commands in the order they were run.
# Run from the project root. Every script sets the four thread variables to 1 before importing numpy; long steps were
# started through runq.py (load-gated queue, nice -n 19 ionice -c3; the gate was a 1-minute load of 50 while the queue ran,
# and is 28 since 2026-12-12 03:45 UTC: pass 28 as the last argument of runq.py). Rules and their amendments: RULES_2026-12-11.md.
P=.venv/bin/python
D=code/dwarfgal

# --- hosts and known objects
$P $D/a01_hosts.py                      # nearby galaxies against the detector footprints of every exposure
$P $D/a03_known.py                      # catalogued dwarfs / LSB galaxies / NED galaxies per field, each query with a control

# --- channel B: resolved red giants around NGC 300 (program 1089, visits 03038001001001 F158, ...002001 F184, ...003001 F062)
$P $D/b01_fetch_cats.py n300 1089 03038001001001 03038001002001 03038001003001   # visit-coadd catalogues (afterwards cut to current-scheme cells, see dwlib.cells_new)
$P $D/b02_merge.py                      # merged catalogue, B0 diagnostics
$P $D/b03_density.py 200                # deep box, 180 arcsec model  (amendment 6)
$P $D/b03_density.py 200 bright 1.5     # bright box               (amendment 7)
$P $D/b03_density.py 200 bright90 1.5 90   # bright box, 90 arcsec model (amendment 8)
$P $D/b03_density.py 200 deep90 3.0 90     # deep box, 90 arcsec model
$P $D/b04_inspect.py halo ; $P $D/b04_inspect.py halo bright 1.5 ; $P $D/b04_inspect.py halo deep90 3.0 90
$P $D/b05_lum_scale.py                  # star count to luminosity scale (fuel-consumption estimate)

# --- channel A: diffuse light. Per field: stream and bin the coadds, mosaic + detect, rules, fits, pages
for spec in "1060 01001001003001 FornaxA" "1060 01001001004001 FornaxA" "1089 03032001001001 N1433" "1089 03032001007001 N1433" \
            "1089 05033001001001 N1433" "1061 01001001006001 C1061" "1061 01001001007001 C1061" "1049 01001001002001 COSMOS" "1049 02002001002001 COSMOS"; do
  set -- $spec; $P $D/a02_process_cells.py $1 $2 $3 0 1
done
$P $D/a04_mosaic_detect.py FornaxA f158 01001001003001 ; $P $D/a04_mosaic_detect.py FornaxA f146 01001001004001
$P $D/a04_mosaic_detect.py N1433 f158 03032001001001 ; $P $D/a04_mosaic_detect.py N1433 f129 03032001007001 ; $P $D/a04_mosaic_detect.py N1433 f158 05033001001001
$P $D/a04_mosaic_detect.py C1061 f158 01001001006001 ; $P $D/a04_mosaic_detect.py C1061 f146 01001001007001
$P $D/a04_mosaic_detect.py COSMOS f158 01001001002001 ; $P $D/a04_mosaic_detect.py COSMOS f158 02002001002001
$P $D/a05_candidates.py FornaxA f158:01001001003001 f146:01001001004001:filter
$P $D/a05_candidates.py N1433 f158:03032001001001 f129:03032001007001:filter f158:05033001001001:epoch
$P $D/a05_candidates.py C1061 f158:01001001006001 f146:01001001007001:filter
$P $D/a05_candidates.py COSMOS f158:01001001002001 f158:02002001002001:epoch
$P $D/a06_measure.py FornaxA f158:01001001003001 b16 pass f146:01001001004001
$P $D/a06_measure.py FornaxA f158:01001001003001 inj16_0 pass
$P $D/a06_measure.py N1433 f158:03032001001001 b16 pass f129:03032001007001
$P $D/a06_measure.py C1061 f158:01001001006001 b16 pass f146:01001001007001
$P $D/a06_measure.py COSMOS f158:01001001002001 b16 pass f158:02002001002001
for t in FornaxA N1433 C1061 COSMOS; do $P $D/a10_pages.py $t ; $P $D/a11_vet_xmatch.py $t ; done
$P $D/a07_known_recovery.py FornaxA f158:01001001003001 ; $P $D/a07_known_recovery.py N1433 f158:03032001001001
$P $D/a07_known_recovery.py C1061 f158:01001001006001 ; $P $D/a07_known_recovery.py COSMOS f158:01001001002001
$P $D/a09_diffuse_survival.py FornaxA f158:01001001003001 ; $P $D/a09_diffuse_survival.py N1433 f158:03032001001001
# do the coadds keep diffuse light? catalogued Fornax dwarfs in the visit coadd against the single exposures
$P $D/a19_coadd_vs_exposure.py FornaxA 1060 01001001003001 f158 FornaxA_r_0299 FornaxA_r_0700 FornaxA_r_0467 FornaxA_r_0449 FornaxA_r_0374 FornaxA_r_0451 FornaxA_r_0232 FornaxA_r_0074
# detector-position test of detection FornaxA_r_0728 (found to be persistence)
L=roman/public/1060/L2
$P $D/a12_exposure_check.py work/dwarfgal/FornaxA/detail/r0728_exposures.png 50.95895 -37.21890 25 \
   $L/r0106001001001003001_0018_wfi04_f158 $L/r0106001001001003001_0017_wfi04_f158 $L/r0106001001001002001_0036_wfi04_f062 $L/r0106001001001002001_0035_wfi04_f062
# candidate N1433_r_0392: measurements per visit coadd, exposure list, Legacy Surveys photometry; novelty; fit errors from injections
$P $D/a06_measure.py N1433 f158:03032001001001 inj16_0 pass
$P $D/a15_inj_errors.py N1433
$P $D/a14_candidate.py N1433 1089 N1433_r_0392 03032 05033
$P $D/a18_f213_check.py                 # F213/F184 of compact sources in the same cutouts against the candidate
$P $D/a08_novelty.py N1433 work/dwarfgal/N1433/novelty_in.csv NGC1433 55.506354 -47.222014
# visual classes were typed by hand into work/dwarfgal/<field>/vet_class.csv after looking at pages/page_NN.png
$P $D/a13_summary.py                    # the numbers quoted in the report
$P $D/a16_assets.py                     # cutouts of the draft entry
$P $D/a17_make_entry.py                 # the draft entry, photometry.csv, plot_series.json
sh skydex/dwarfgal/stage_dwarfgal.sh /path/to/skydex/checkout     # staging with limit and path checks
