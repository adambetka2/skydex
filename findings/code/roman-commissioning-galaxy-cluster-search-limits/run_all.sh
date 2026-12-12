#!/bin/bash
# muse_clusters — actual executed pipeline (see work/muse_clusters/RULES.md incl. A1-A3).
# Every step was run gated: 1-min load <26 checked before each launch, cap 2 workers,
# nice -n 19 ionice -c3, single-threaded env. Sequential form below (gated wrappers
# 00_gated_chain*.sh were used for the long runs).
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=.venv/bin/python
# 1. catalogues from cached L3-cell L4 cats (work/highz/cat/<prog>/, read-only input;
#    code/highz/01_fetch_l3cat.py built that cache; 07_fetch_l3cat.py is our copy for 1061)
for prog in 1049 1062 1084 1020 1089; do $PY code/muse_clusters/01_build_catalog.py $prog; done
$PY code/muse_clusters/07_fetch_l3cat.py 1061 2
$PY code/muse_clusters/01_build_catalog.py 1061
# 2. dedup within 1.5 arcsec (Amendment A1)
for prog in 1049 1062 1084 1061 1089 1020; do $PY code/muse_clusters/01b_dedup.py $prog; done
# 3. v3 search (Amendment A2 slice-fraction statistic) + controls
for prog in 1049 1062 1084; do $PY code/muse_clusters/02_search_v3.py $prog 3; done
$PY code/muse_clusters/02_search_v3.py 1061 1
# 4. catalogue-level injections
for prog in 1049 1062 1084; do $PY code/muse_clusters/03_inject_v3.py $prog; done
# 5. verification of survivors
$PY code/muse_clusters/04_simbad_skydex.py work/muse_clusters/results/real_1049_1062.csv
$PY code/muse_clusters/04b_nearest_clg.py work/muse_clusters/results/real_1049_1062.csv work/muse_clusters/results/nearest_clg_1049_1062.csv
$PY code/muse_clusters/04b_nearest_clg.py work/muse_clusters/results/top_1084_nonsuspect.csv work/muse_clusters/results/nearest_clg_1084top.csv
$PY code/muse_clusters/05_cutouts.py work/muse_clusters/results/top6_1049.csv 1049
$PY code/muse_clusters/06_pixels.py 1062 58.989382 -49.141705 f158 candA1062
$PY code/muse_clusters/06_pixels.py 1084 266.229597 73.153227 f158 candB1084
$PY code/muse_clusters/06_pixels.py 1062 59.462595 -49.283371 f158 candC1062
# 6. continuation (coordinator follow-up): SIMBAD for all fields + pixel-batch every unmatched candidate
$PY code/muse_clusters/04b_nearest_clg.py work/muse_clusters/results/real_all.csv work/muse_clusters/results/nearest_clg_all.csv
$PY code/muse_clusters/08_pixel_batch.py work/muse_clusters/results/unmatched_grouped.csv
$PY code/muse_clusters/09_montage.py
# 7. entry generation + staging (dry-run into a scratch copy of skydex_repo, never the mirror)
$PY code/muse_clusters/10_make_entry.py
bash skydex/muse_clusters/stage_muse_clusters.sh <scratch-checkout>
# v1/v2 scripts (02_search.py, 02_search_v2.py, 03_inject.py) are retained for the
# amendment record; their outputs are in results/*_v1* and chain logs.
