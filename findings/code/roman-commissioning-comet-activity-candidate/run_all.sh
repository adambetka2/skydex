#!/bin/sh
# muse_comets: run order. Run from the project root (the project root).
# Resource rule for this search (2026-12-12 amendment): at most 2 computing
# workers; start a worker only while 1-minute load < 26, re-checked before
# each launch. gate() below enforces that for each sequential step; if it
# exits 2, wait for load to fall and re-run (steps are cached/resumable:
# footprints_near.csv, horizons_raw/, catcache/ are reused).
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=".venv/bin/python"
gate() {
  LD=$(cut -d' ' -f1 /proc/loadavg)
  N=$(python3 -c "print(1 if float('$LD') < 26 else 0)" 2>/dev/null || echo 0)
  if [ "$N" != "1" ]; then echo "load gate: 1-min load $LD >= 26; not starting $1 (re-run when below 26)" >&2; exit 2; fi
  echo "load gate ok ($LD < 26) for $1"
}
# 00: observer calibration (needs allowance/E_bound outputs before screen args are frozen in RULES amendment)
gate 00_observer_calibration
nice -n 19 ionice -c3 $PY code/muse_comets/00_observer_calibration.py
# 01: screen. ALLOW_AU and E_BOUND: pass the calibrated values (allowance_au, E_bound_deg)
#     printed by 00 and recorded in the dated RULES amendment. Defaults if omitted: 0.006 au and measured-in-script E_bound.
gate 01_screen
nice -n 19 ionice -c3 $PY code/muse_comets/01_screen.py ${ALLOW_AU:-0.006}
# 02: exact s_region intersections for flagged visits (streams _wcs.asdf headers, caches footprints_near.csv)
gate 02_exact
nice -n 19 ionice -c3 $PY code/muse_comets/02_exact.py
# 03: Horizons independent check (sequential read-only queries; raw responses cached)
gate 03_horizons
nice -n 19 ionice -c3 $PY code/muse_comets/03_horizons.py
# 03b/03c: SBDB-element diagnostic and sb_ident adjudication of the one edge-straddling near-miss (52P, see RULES amendment 2026-12-12)
gate 03b_sbdb_52p
nice -n 19 ionice -c3 $PY code/muse_comets/03b_sbdb_52p.py
gate 03c_sbident_52p
nice -n 19 ionice -c3 $PY code/muse_comets/03c_sbident_52p.py
# 04: pixel/catalogue measurements for attempted intersections (L2 cal images downloaded per detector-exposure and deleted)
gate 04_measure
nice -n 19 ionice -c3 $PY code/muse_comets/04_measure.py
# 04b/04c: diagnostics (neighbourhoods, R4 motion/saturation/masking, 372P crowd, 52P catalogue) and 52P clipped-pixel edge measurement
gate 04b_diag
nice -n 19 ionice -c3 $PY code/muse_comets/04b_diag.py
gate 04c_52p_clipped
nice -n 19 ionice -c3 $PY code/muse_comets/04c_52p_clipped.py
# 04d/04e: cutout cross/centroid verification and regenerated R4 cutouts with markers (2026-12-12 coordinator query)
gate 04d_crosscheck
nice -n 19 ionice -c3 $PY code/muse_comets/04d_crosscheck.py
gate 04e_cutouts_r4
nice -n 19 ionice -c3 $PY code/muse_comets/04e_cutouts_r4.py
# 05: latent-image predecessor test for attempted measurements
gate 05_latent
nice -n 19 ionice -c3 $PY code/muse_comets/05_latent.py
# 06: Skydex index check (existing index, not rebuilt)
$PY code/muse_comets/06_skydex_check.py
# 07: verdicts, limits, figures, draft entry
gate 07_summary
nice -n 19 ionice -c3 $PY code/muse_comets/07_summary.py
echo "done: see work/muse_comets/summary.txt"
