#!/bin/bash
# usage: run_ztf.sh <iwd> <stage: shuffle|inject> <n workers>; each worker is started only while the 1-minute load is below 28
cd the project root; I=$1; ST=$2; N=$3; pids=""
KS=${4:-$(seq 0 $((N-1)))}
for k in $KS; do
  while [ $(cut -d' ' -f1 /proc/loadavg | cut -d. -f1) -ge 27 ]; do timeout 30 tail -f /dev/null; done
  nice -n 19 ionice -c3 .venv/bin/python code/wd/fu/f15_ztf.py $I $ST $k $N > work/wd/fu/ztfwork/log_${I}_${ST}_$k.txt 2>&1 &
  pids="$pids $!"; timeout 20 tail -f /dev/null
done
for p in $pids; do tail --pid=$p -f /dev/null; done; echo "stage $ST of $I finished"
