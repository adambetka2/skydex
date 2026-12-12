#!/bin/sh
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
gate() { while :; do L=$(cut -d' ' -f1 /proc/loadavg | cut -d. -f1); [ "$L" -lt 26 ] && break; sleep 15; done; }
gate; nice -n 19 ionice -c3 .venv/bin/python code/muse_runaway/05_summary.py > work/muse_runaway/tables/summary_rev.txt 2>&1
gate; nice -n 19 ionice -c3 .venv/bin/python code/muse_runaway/06_fig.py
echo REV_DONE
