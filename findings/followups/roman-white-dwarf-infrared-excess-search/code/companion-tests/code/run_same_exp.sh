#!/bin/bash
cd the project root
for a in "3230 main bright 9506 39632971942068741" "1400 main bright 11076 39633244441808344"; do
  while [ $(cut -d' ' -f1 /proc/loadavg | cut -d. -f1) -ge 27 ]; do timeout 30 tail -f /dev/null; done
  nice -n 19 ionice -c3 .venv/bin/python code/wd/fu/f18_desi_same_exposure.py $a > work/wd/fu/f18_${a%% *}.log 2>&1
done
