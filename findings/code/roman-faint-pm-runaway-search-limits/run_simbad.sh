#!/bin/sh
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
while :; do L=$(cut -d' ' -f1 /proc/loadavg | cut -d. -f1); [ "$L" -lt 26 ] && break; sleep 15; done
nice -n 19 ionice -c3 .venv/bin/python code/muse_runaway/07_simbad.py
echo SIMBAD_DONE
