#!/bin/sh
# Stellar-flare search in the Roman commissioning time series: commands in order (run from the project root).
# Rules: work/flare/RULES_2026-12-12.md (written before any light curve was processed; amendments dated inside).
# Every job is single-threaded and runs under `nice -n 19 ionice -c3`; 02_run_all.py reads the 1-minute load average
# before starting each worker (gate in the script) and never runs more than --nwork workers.
#
# The whole chain is run twice:
#   v1  (no environment variables)            the pipeline as frozen before unblinding; outputs in work/flare/search, results
#   v2  (FLARE_FITSEED=1 FLARE_TAG=v2)        with the fit also seeded at the brightest point (amendment 6, made after
#                                             unblinding); outputs in work/flare/search_v2, results_v2
# 04_select.py reports the survivors of each run under the frozen opposite-sign rule (amendment 3) and under the
# relative one (amendment 4, made after unblinding).
set -e
PY=.venv/bin/python

# 0. Inputs made by earlier steps of the project (not part of this directory): the per-exposure light-curve matrices
#    of programs 1018 (LMC), 1055 (M13) and 1092, the detrending library tlib.py, the population tables
#    work/exoplanet/targets/*.parquet and the cutout reader pixlib.py (copies of the three libraries are attached).

# 1. control-only threshold check on detector wfi01 (LMC and M13, both dates), then thresholds frozen in cuts.json
for a in "lmc 1" "lmc 0" "m13 1" "m13 0"; do set -- $a; nice -n 19 ionice -c3 $PY code/flare/01_search.py $1 wfi01 $2; done
nice -n 19 ionice -c3 $PY code/flare/03_tune_controls.py

chain() {
  # 2. full search, all 90 detector-nights, five modes (real, inverted, reversed, inverted+reversed, scrambled), with injections
  nice -n 19 ionice -c3 $PY code/flare/02_run_all.py lmc m13 s1092 --nwork 10 --ninj 3000
  # 3. cuts and cut flow (real against controls), classification, descriptive statistics, efficiency, light-curve sheets
  nice -n 19 $PY code/flare/04_select.py
  nice -n 19 $PY code/flare/10_classify.py
  nice -n 19 $PY code/flare/14_describe.py
  nice -n 19 $PY code/flare/05_efficiency.py
  for m in real inv rev invrev scr; do nice -n 19 $PY code/flare/06_lcfig.py $1/survivors_$m.csv $2/$m; done
}
chain work/flare/results work/flare/fig
FLARE_FITSEED=1 FLARE_TAG=v2 chain work/flare/results_v2 work/flare/fig_v2

# 4. pixel-level verification of every real survivor and of the flare-shaped control survivors of both runs
#    (at most 10 concurrent requests to the public bucket: two processes of five threads), small-body control, verdicts
nice -n 19 $PY code/flare/09_sbcontrol.py
nice -n 19 $PY code/flare/15_final.py --prep
for i in 0 1; do nice -n 19 ionice -c3 $PY code/flare/07_pixvet.py work/flare/final/pixvet_todo.csv --out work/flare/vet --table pixvet_all_p$i.csv --part $i/2 & done; wait
for t in "" v2; do
  if [ -n "$t" ]; then export FLARE_FITSEED=1 FLARE_TAG=v2; fi
  nice -n 19 $PY code/flare/12_verdict.py work/flare/vet/pixvet_all*.csv
  nice -n 19 $PY code/flare/11_physics.py
  nice -n 19 $PY code/flare/13_rate.py
done
unset FLARE_FITSEED FLARE_TAG

# 5. known-object checks with controls, cross-check with the independent M13 search, merge of the two runs
nice -n 19 $PY code/skydex/build_index.py
nice -n 19 $PY code/flare/08_known.py work/flare/final/known_input.csv work/flare/known
nice -n 19 $PY code/flare/18_skydex_topic.py                    # Skydex by topic and by Roman program, with a control word
nice -n 19 $PY code/flare/16_m13check.py
nice -n 19 $PY code/flare/15_final.py
nice -n 19 $PY code/flare/17_artefact.py                        # pixel history of the cosmic-ray example (M13 wfi10 2343)
nice -n 19 $PY code/flare/19_latent.py                          # latent-image and pointing-change test (--reuse rewrites the text only)
nice -n 19 $PY code/flare/20_xray_detail.py m13_wfi11_d0_3973   # distance of the one X-ray source catalogued within 15 arcsec of a candidate
# after a later refresh of the Skydex index only the local checks need repeating:
#   $PY code/skydex/build_index.py; $PY code/flare/08_known.py work/flare/final/known_input.csv work/flare/known --local-only
# failed small-body queries are repeated with: 07_pixvet.py <csv> --out work/flare/vet --table pixvet_all_r1.csv --only ds:det:date:sid

# 6. cutouts, plotted points, entry
FLARE_FITSEED=1 FLARE_TAG=v2 $PY skydex/flare/roman-commissioning-stellar-flare-candidates/make_assets.py
$PY skydex/flare/roman-commissioning-stellar-flare-candidates/make_entry.py
