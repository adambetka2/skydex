#!/bin/bash
# usage: gate_run.sh <log> <cmd...> ; waits (no compute) until 1-min load <26, then runs cmd once.
LOG="$1"; shift
while :; do
  L=$(cut -d' ' -f1 /proc/loadavg)
  if awk -v l="$L" 'BEGIN{exit !(l<26)}'; then break; fi
  echo "$(date -u +%H:%M:%S) load $L >=26, waiting" >> "$LOG"
  sleep 45
done
echo "$(date -u +%H:%M:%S) load $L <26 launching: $*" >> "$LOG"
"$@" >> "$LOG" 2>&1; rc=$?
echo "$(date -u +%H:%M:%S) done rc=$rc : $*" >> "$LOG"
exit $rc
