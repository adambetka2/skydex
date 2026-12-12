#!/bin/sh
# muse_runaway pipeline. Worker gate (amended 2026-12-12): max 2 computing workers,
# start only while 1-min load < 26 (re-checked per launch). Run sequentially here (1 worker).
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
gate() { while :; do L=$(cut -d' ' -f1 /proc/loadavg | cut -d. -f1); [ "$L" -lt 26 ] && break; sleep 15; done; }
gate; nice -n 19 ionice -c3 .venv/bin/python code/muse_runaway/01_consolidate.py
gate; nice -n 19 ionice -c3 .venv/bin/python code/muse_runaway/02_novelty.py
gate; nice -n 19 ionice -c3 .venv/bin/python code/muse_runaway/03_gaia_traceback.py
# bow targets from 01 output, then 04 bowshock
gate; nice -n 19 ionice -c3 .venv/bin/python code/muse_runaway/08_bowtargets.py
if [ -f work/muse_runaway/bow_targets.csv ]; then gate; nice -n 19 ionice -c3 .venv/bin/python code/muse_runaway/04_bowshock2.py; fi
gate; nice -n 19 ionice -c3 .venv/bin/python code/muse_runaway/07_simbad.py
gate; nice -n 19 ionice -c3 .venv/bin/python code/muse_runaway/05_summary.py
gate; nice -n 19 ionice -c3 .venv/bin/python code/muse_runaway/06_fig.py
