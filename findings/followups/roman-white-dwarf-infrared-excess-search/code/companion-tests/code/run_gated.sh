#!/bin/bash
# usage: run_gated.sh <log> <command...>; waits until the 1-minute load is below 27, then runs one niced single-threaded process
cd the project root; L=$1; shift
while [ $(cut -d' ' -f1 /proc/loadavg | cut -d. -f1) -ge 27 ]; do timeout 30 tail -f /dev/null; done
nice -n 19 ionice -c3 "$@" > $L 2>&1
