#!/bin/bash
# muse_binaries pipeline as actually executed (see work/muse_binaries/HANDOFF.md).
# v1 frozen: 01_select, 02_fetch x4, 03_analysis (outputs archived *_v1.*).
# v2 amendment (RULES.md): 03b_analysis_v2, 05_pixels (ranked subset, see script),
# 10_control_pixels, 11_rollcheck, 07_latent (pixel passers only), 08_known
# (pixel passers only), 06_inject chunks 0-6, 09_summary.
# Each step gated: launched only when 1-min load <26 (gated_run.py), <=2 workers.
set -e
cd "$(dirname "$0")/../.."
G=".venv/bin/python code/muse_binaries/gated_run.py .venv/bin/python"
$G code/muse_binaries/01_select.py
for p in 1054 1018 1055 1049; do $G code/muse_binaries/02_fetch.py $p; done
$G code/muse_binaries/03_analysis.py
$G code/muse_binaries/03b_analysis_v2.py
$G code/muse_binaries/05_pixels.py
$G code/muse_binaries/10_control_pixels.py
$G code/muse_binaries/11_rollcheck.py
$G code/muse_binaries/07_latent.py
$G code/muse_binaries/08_known.py
for i in 0 1 2 3 4 5 6; do $G code/muse_binaries/06_inject.py $i; done
$G code/muse_binaries/09_summary.py
