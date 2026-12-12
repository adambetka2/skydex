#!/bin/bash
# spectrum fits and velocities, one after another, each started only below the load gate
cd the project root; R=work/wd/fu/raw
gate() { while [ $(cut -d' ' -f1 /proc/loadavg | cut -d. -f1) -ge 27 ]; do timeout 60 tail -f /dev/null; done; }
S() { gate; nice -n 19 ionice -c3 .venv/bin/python code/wd/fu/f11_spec.py "$@" 2>&1 | grep -v Warn; }
V() { gate; nice -n 19 ionice -c3 .venv/bin/python code/wd/fu/f12_velocity.py "$@" 2>&1 | grep -v Warn | cut -c1-200; }
S pos100015 100015 $R/100015/spec-10908-58392-0114.fits 70627 8.0
S null1157 1157 $R/1157/desi_coadd.npz 11751.52 8.130918 ratio_from=3230:17748:7.576
S null1157_inject 1157 $R/1157/desi_coadd.npz 11751.52 8.130918 ratio_from=3230:17748:7.576 inject
S t3230 3230 $R/3230/desi_coadd.npz 17748 7.576
S null1165 1165 $R/1165/desi_coadd.npz 14422.75 8.412588 ratio_from=1400:32281:7.40
S null1165_inject 1165 $R/1165/desi_coadd.npz 14422.75 8.412588 ratio_from=1400:32281:7.40 inject
S t1400_desi 1400 $R/1400/desi_coadd.npz 32281 7.40
S t1400_boss 1400 $R/1400/spec-7430-57105-0810.fits 32281 7.40
S t1400_sdss 1400 $R/1400/spec-1669-53433-0054.fits 32281 7.40
V null1157 1157 $R/1157/desi_coadd.npz 11751.52 8.130918 ratio_from=3230:17748:7.576
V null1157_m150 1157 $R/1157/desi_coadd.npz 11751.52 8.130918 ratio_from=3230:17748:7.576 inject=-150:0.5
V null1157_p150 1157 $R/1157/desi_coadd.npz 11751.52 8.130918 ratio_from=3230:17748:7.576 inject=150:0.5
V null1165 1165 $R/1165/desi_coadd.npz 14422.75 8.412588 ratio_from=3230:17748:7.576
V t3230 3230 $R/3230/desi_coadd.npz 17748 7.576
V t1400 1400 $R/1400/desi_coadd.npz 32281 7.40
echo done
