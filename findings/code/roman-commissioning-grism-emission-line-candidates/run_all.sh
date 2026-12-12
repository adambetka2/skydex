#!/bin/bash
# muse_grism pipeline, run from the project root. Every step is gated: gate_run.sh waits until the
# 1-minute load is below 26 (2026-12-12 amendment: at most 2 computing workers, 1 core kept free),
# then runs one worker under nice -n 19 ionice -c3 with single-threaded libraries (also set in-script).
set -e
mkdir -p work/muse_grism/logs
G="bash code/muse_grism/gate_run.sh work/muse_grism/logs/run_all.log"
E="env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 nice -n 19 ionice -c3"
PY=.venv/bin/python
# STEP ZERO: inventory + known-emitter cones + control setup (PFAC sources/frames are symlinked/copied there from work/highz by 02_setup.py)
$G $E $PY code/muse_grism/00_inventory.py
$G $E $PY code/muse_grism/01_simbad_controls.py
$G $E $PY code/muse_grism/02_setup.py
# Geometry (widened grid) on geom_list + all cached PFAC grism frames, hierarchical model, controls
$G $E $PY code/muse_grism/04_select_pfac.py 8
$G $E $PY code/muse_grism/44_geom.py work/muse_grism/spec/geom_list.csv
$G $E $PY code/muse_grism/44_geom.py work/muse_grism/spec/cached_grism_exposures.csv
$G $E $PY code/muse_grism/46b_hiermodel.py
$G $E $PY code/muse_grism/40_coverage.py work/muse_grism/spec/objects_controls.csv 1084,1088 work/muse_grism/spec/coverage_controls.csv
$G $E $PY code/muse_grism/47b_extract.py work/muse_grism/spec/objects_controls.csv work/muse_grism/spec/coverage_controls.csv GRISM
$G $E $PY code/muse_grism/49_stack.py work/muse_grism/spec/objects_controls.csv GRISM desigal,vstar,gal,tdwarf,target
$G $E $PY code/muse_grism/05_eval_controls.py
# RULES.md is frozen at this point in the project record (2026-12-12) - see attached RULES.md
# Candidate search (frozen cuts in RULES.md)
$G $E $PY code/muse_grism/40_coverage.py work/muse_grism/spec/objects_cand_allbright.csv 1088 work/muse_grism/spec/coverage_cand_all.csv work/muse_grism/spec/dispersed_index_cached.csv
$G $E $PY code/muse_grism/04b_filter_cov.py work/muse_grism/spec/objects_cand_allbright.csv work/muse_grism/spec/coverage_cand_all.csv 8 work/muse_grism/spec/objects_cand_pfac.csv work/muse_grism/spec/coverage_cand_pfac.csv
$G $E $PY code/muse_grism/47b_extract.py work/muse_grism/spec/objects_cand_pfac.csv work/muse_grism/spec/coverage_cand_pfac.csv GRISM
$G $E $PY code/muse_grism/49_stack.py work/muse_grism/spec/objects_cand_pfac.csv GRISM cand 0/2 &
$G $E $PY code/muse_grism/49_stack.py work/muse_grism/spec/objects_cand_pfac.csv GRISM cand 1/2 &
wait
$G $E $PY code/muse_grism/06_search.py work/muse_grism/spec/stack work/muse_grism/spec/objects_cand_pfac.csv work/muse_grism/candidates_pfac.csv
$G $E $PY code/muse_grism/08_injections.py work/muse_grism/spec/stack 6
$G $E $PY code/muse_grism/15_vet.py
$G $E $PY code/muse_grism/12b_secondary.py
$G $E $PY code/muse_grism/16_pixel_check.py work/muse_grism/candidates_pass.csv
$G $E $PY code/muse_grism/17_novelty.py
$G $E $PY code/muse_grism/18_final_table.py
$G $E $PY code/muse_grism/10_latent.py work/muse_grism/spec/coverage_cand_pfac.csv pfac_004661 pfac_018176 pfac_007237 pfac_026233 pfac_010943 pfac_032769
# Second field attempt (1089): sources from the single F158 exposure of the grism visit, geometry test (fails usable threshold - see entry)
$G $E $PY code/muse_grism/03c_sources_1089.py
# Draft entry + staging (staging itself is skydex/muse_grism/stage_muse_grism.sh in the project repo, not attached)
$G $E $PY code/muse_grism/19_draft.py
echo "muse_grism run_all done"
