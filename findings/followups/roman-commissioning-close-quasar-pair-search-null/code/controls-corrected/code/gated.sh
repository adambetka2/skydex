#!/bin/sh
# Start the commands of a file (one per line) under nice/ionice, one at a time, each only after reading the 1-minute
# load and finding it below 27 (machine limit of 2026-12-12 04:45 UTC; it was 28 from 03:45); then wait until all of them have ended.
# usage: gated.sh <command file>
F="$1"
cd "$(dirname "$0")/../.." || exit 1
while IFS= read -r cmd; do
  [ -z "$cmd" ] && continue
  while :; do
    L=$(cut -d' ' -f1 /proc/loadavg | cut -d. -f1)
    [ "$L" -lt 27 ] && break
    sleep 20
  done
  echo "$(date -u +%H:%M:%S) load $L: $cmd"
  nice -n 19 ionice -c3 sh -c "$cmd" &
  sleep 12
done < "$F"
wait
echo "$(date -u +%H:%M:%S) all done"
