#!/bin/sh
# Sector-96 post-processing, 2026-12-12 (EST), in the order it was run (one Linux machine; at most 2 compute workers).
# Pipeline scripts not in this folder are the published ones (byte-identical, MD5-checked 2026-12-12):
#   findings/code/tic-219329329-transit-candidate/   proc_sector.sh, 05-30, 24, 28, 29, 30, core.py, tlscore.py, vetlib.py, tap.py, novx.py
#   findings/code/tic-349197137-eclipsing-companion/ 09_novelty_p93.py, 25_deep_p93.py, 33-35, 35b_ephem_p93.py, 36_hr_p93.py,
#                                                    39_dr4_cone_p93.py, 42_archives.py, fit_p93.py, tmodel.py
#   findings/code/tic-121288508-eclipsing-companion/ 26_planet_tables_p93.py, 27_positional_p93.py, 43_pertransit_null_p99.py
# Here: 38_fig_p96.py (label change of 38_fig_p99.py), 40_collect_p96.py (sector-96 collect).
# User-Agent "skydex-client" forced for every step with a sitecustomize shim on PYTHONPATH (requests and urllib).
set -e
PY=python3; T=406406338; RA=341.858668364; DE=-18.6628505843

# 1. selection, rule E, mirrored-flux control, blind TOI recovery, triage, pixel vetting (04:38-05:02)
#    Gate: the six VizieR positive controls of 05_known_hits.py pass before; repeated after; accepted only if kostov.csv exists and
#    triage.csv has no lookup_error. (First attempt accepted, 05:01:55.)
$PY -c 'import importlib,sys; K=importlib.import_module("05_known_hits"); b=[k for k,(r,d) in K.CTRL.items() if (lambda v: v is None or len(v[k])<1)(K.viz(r,d,5.0))]; sys.exit(1 if b else 0)'
sh proc_sector.sh 96 <dir with the sector-96 results.csv and meta.csv>
test -f kostov.csv

# 2. all-sector check of the 6 pixel-clean stars that are not TOIs/CTOIs (by TIC or 21 arcsec, ExoFOP tables of 2026-12-12)
#    deep_a: 155083892 220017782 31998499; deep_b: 406406338 201815085 441462420 (rows of vetted.csv)
$PY 25_deep_p93.py deep_a.csv deep_a & $PY 25_deep_p93.py deep_b.csv deep_b & wait
mkdir -p deep; (head -1 deep_a/deep.csv; tail -n +2 deep_a/deep.csv; tail -n +2 deep_b/deep.csv) > deep/deep.csv
for f in deep_a/lc_*.npz deep_b/lc_*.npz; do ln -sfn ../$f deep/; done

# 3. fits (TIC 8.2: R 1.482 +- 0.103, M 1.02, density 0.313 +- 0.080 solar; Gaia DR3 FLAME: R 1.421, M 0.944)
$PY 28_fit.py $T deep 1.48213 1.02 5704
(cd arch && TM_NR=50 $PY fit_p93.py ../deep/lc_$T.npz prior -0.504 0.11 1.482 0.10 4000 fitmc_${T}_TIC.json 3.7124814002864204 3187.851552373827)
(cd arch && TM_NR=50 $PY fit_p93.py ../deep/lc_$T.npz free 0 1 1.482 0.10 3000 fitmc_${T}_free.json 3.7124814002864204 3187.851552373827)
#    (the held lead 155083892 was fitted the same way: 28_fit.py 155083892 deep 1.25909 1.23 6293; prior -0.210 0.10; free)

# 4. lookups (surv2.csv = the vetted rows of 155083892 and 406406338, with gaia_source_id = gaia_source_id_vet)
$PY 24_planet_lists.py surv2.csv planet_lists_p96.csv
$PY 09_novelty_p93.py surv2.csv novelty_p96.csv novelty_log_p96.json
$PY 26_planet_tables_p93.py surv2.csv planet_tables_p96.json
$PY 27_positional_p93.py surv2.csv positional_p96.json
$PY 29_gaia_dr4.py surv2.csv gaia_dr4_p96.json
$PY 39_dr4_cone_p93.py cand/dr4_cone.json surv2.csv
$PY 36_hr_p93.py cand/hr_p96.json surv2.csv
#    by hand (recorded in novelty_406406338.json, hand_run_lookups): Kostov+ 2025 cones with control TIC 1051 before and after,
#    SIMBAD CfA TAP with pi Men before and after, ExoFOP CSV TIC + 21-arcsec match, Skydex main grep and PR searches,
#    TIC 8.2 parameters, Gaia DR4 vari_classifier_result and vari_rad_vel_statistics rows, Gaia DR4 NSS rows of the held lead.

# 5. candidate products and centroid-method control (6 known TOIs pixel-clean in sector 96, TLS ephemerides of this search)
T14=0.07   # trap_T14_d of deep/deep.csv
$PY 30_candidate.py $T $RA $DE deep 96,2,29,42,69,92 cand
$PY 34_secondary.py $T $T14 cand/secondary_$T.json
$PY 35_timing.py $T cand/timing_$T.json
$PY 35b_ephem_p93.py $T
$PY 43_pertransit_null_p99.py $T cand/pertransit_null_$T.json
$PY 33_centroid_sky.py $T $RA $DE 3.712535763219645 3715.0259950273025 $T14 96,2,29,42,69,92 cand/centroid_$T.json
$PY 33_centroid_sky.py 141768070 91.9374190789 -73.3917326943 2.7877732440392133 3910.174965227396 0.06204018266758193 96 cand/ctrl_centroid_141768070.json
$PY 33_centroid_sky.py 230980206 24.0092753922 -55.7937863672 3.374922778070876 3913.25463918908 0.15006568655501806 96 cand/ctrl_centroid_230980206.json
$PY 33_centroid_sky.py 234489976 8.98044732262 -64.7224289052 3.8643045453942566 3912.252061679859 0.08623047485003574 96 cand/ctrl_centroid_234489976.json
$PY 33_centroid_sky.py 326522874 344.744054301 -23.1479975263 3.1813062702206722 3911.3947653207633 0.0878731444745089 96 cand/ctrl_centroid_326522874.json
$PY 33_centroid_sky.py 144276942 353.904083868 -44.8088227889 1.5344386609078473 3908.9444183424976 0.03249865728966461 96 cand/ctrl_centroid_144276942.json
$PY 33_centroid_sky.py 399571743 341.159959603 -18.9355066171 4.750529152656199 3911.338545434068 0.05743761593079679 96 cand/ctrl_centroid_399571743.json

# 6. ground archives, Gaia DR3 FLAME, Gaia-radius MCMC
$PY 42_archives.py $T $RA $DE 3.712535763219645 3715.0259950273025 1.845759611632623e-05 0.001493448140165651 $T14 0.0020 cand/archives_$T.json
#    FLAME: SELECT radius_flame, mass_flame, ... FROM gaiadr3.astrophysical_parameters WHERE source_id = 2401512512379264896 -> cand/flame_$T.json
(cd arch && TM_NR=50 $PY fit_p93.py ../deep/lc_$T.npz prior -0.483 0.05 1.421 0.05 4000 fitmc_${T}_Gaia.json 3.7124814002864204 3187.851552373827)

# 7. figure products and merge. 30_candidate.py re-run with sector order 96,42,69,92,29 because sector 2 (TESScut) failed in the
#    first run and left an empty figure panel; numbers identical.
$PY 30_candidate.py $T $RA $DE deep 96,42,69,92,29 cand
$PY 38_fig_p96.py $T cand/$T-checks.png
$PY 40_collect_p96.py out
