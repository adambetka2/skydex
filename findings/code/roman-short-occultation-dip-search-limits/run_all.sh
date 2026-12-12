#!/bin/bash
# muse_occulters full chain. The queue enforces <=2 workers and the load<26 gate.
set -e
cd "$(dirname "$0")/../.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=.venv/bin/python
$PY code/muse_occulters/make_jobs.py
nice -n 19 ionice -c3 $PY code/muse_occulters/run_queue.py work/muse_occulters/queues/jobs_search.txt work/muse_occulters/queues/q_search.log
nice -n 19 ionice -c3 $PY code/muse_occulters/run_queue.py work/muse_occulters/queues/jobs_inject.txt work/muse_occulters/queues/q_inject.log
$PY code/muse_occulters/04_collect.py
if [ -s work/muse_occulters/results/survivor_positions.csv ]; then
  $PY code/skydex/match.py --csv work/muse_occulters/results/survivor_positions.csv --ra-col ra --dec-col dec --id-col ref_sid --radius 10 --out work/muse_occulters/results/skydex_matches.csv || true
fi
$PY code/muse_occulters/05_pixelvet.py
$PY code/muse_occulters/05b_vet_failed.py
$PY code/muse_occulters/06_rate.py
$PY code/muse_occulters/08_cand_checks.py > work/muse_occulters/results/candidate_checks.txt
$PY code/muse_occulters/08b_neigh_check.py >> work/muse_occulters/results/candidate_checks.txt
$PY code/muse_occulters/07_entry.py
echo "chain done"
