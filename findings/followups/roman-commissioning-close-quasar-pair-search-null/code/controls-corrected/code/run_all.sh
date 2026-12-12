#!/bin/sh
# Close quasar-pair search in the Roman commissioning L2 images: the commands, in the order they were run
# (2026-12-11 23:00 UTC to 2026-12-12 04:00 UTC). Run from the project root. W = work/qsopair.
# Rules and dated amendments: work/qsopair/RULES_2026-12-11.md.
#
# This file is a record, not a tested one-shot script. Three things differ from a clean rerun and are marked below:
#  (a) the image harvest was stopped and restarted several times with different request-thread counts while the
#      politeness and load limits were being set, and was finally run in phases by field;
#  (b) measurement started while the harvest was still running, on lists of the cutout shards finished at that
#      moment (rest_listA..E.txt, built from the directory listing; a rerun can measure cut_rest in one pass);
#  (c) a few small table steps were typed inline (marked INLINE): they are given here as the same code where it is
#      short, and described where it is long.
# Every script sets OMP/OPENBLAS/MKL/NUMEXPR threads to 1 before importing numpy. CPU-bound workers were started
# under nice -n 19 ionice -c3, at most 10 at a time, and only while the 1-minute load was below the limit in force
# (50 during this run; 28 since 2026-12-12 03:45 UTC, which is what code/qsopair/queue.sh now tests before each
# single start). The "for ... & done; wait" lines below show which workers ran together; to rerun them, put the
# commands in a file and start them with queue.sh so that the load is read before every worker.
# At most 10 concurrent requests went to the image bucket and at most 4 to any catalogue server.
set -e
PY=".venv/bin/python"; C=code/qsopair; W=work/qsopair
N="nice -n 19 ionice -c3"

# ---- 1. exposures, focal-plane geometry, fields
$N $PY -u $C/01_exposures.py            > $W/01_exposures.log      # exposures_all.csv, fp_geometry.json
$N $PY -u $C/02_fields.py               > $W/02_fields.log         # fields.csv (48 fields), exposures.csv

# ---- 2. parent catalogues (VizieR mirrors; every query is logged in queries.log), known pairs and lenses
VIZ_FIRST=idia $N $PY -u $C/03_parents.py > $W/03_parents.log      # cat/<field>_<catalogue>.csv
#   rerun for two lists of fields after a table name (Quaia) was corrected in the script:
#   VIZ_FIRST=idia $PY -u $C/03_parents.py F19 F09 F34 F35 F05 F33 F48 ... F27 > $W/03_parents_b.log
#   VIZ_FIRST=idia $PY -u $C/03_parents.py F02 F03 F04 ... F26 F01          > $W/03_parents_c.log
VIZ_FIRST=idia $N $PY -u $C/09_known.py > $W/09_known.log          # known/*.tsv, known/incone_*.csv, literature_tables.csv
#   INLINE (long): known/incone_*.csv were concatenated to known/known_all.csv (one row per listed object: source
#   table, name, position, listed separation where the table has one), cover.coverage() added the number of covering
#   exposures and the field, rows with n_cover > 0 were written to known/known_in_footprint.csv with the nearest
#   parent (after step 3). known/extra_controls.csv (CID-42, added from the arXiv listing search lit/q*.xml) was
#   written by hand and appended to known_in_footprint.csv; the addition is dated in the rules file.

# ---- 3. parent table, coverage, search exposures
$N $PY $C/04_targets.py _F19 F19                                    # parents_F19.csv, jobs_F19.csv (COSMOS)
$N $PY $C/04_targets.py                                             # parents.csv, coverage.parquet, jobs.csv
#   INLINE: amendment A4 (parents whose only catalogue is WISE C75 are not searched outside COSMOS)
$PY - <<'EOF'
import pandas as pd
P=pd.read_csv('work/qsopair/parents.csv'); J=pd.read_csv('work/qsopair/jobs.csv')
c75=P.cats.isin(['wise_c75','erass1|wise_c75'])
P['searched']=~c75
P.to_csv('work/qsopair/parents.csv',index=False)
J2=J[J.pid.isin(set(P.pid[~c75]))&(J.field!='F19')]
J2.to_csv('work/qsopair/jobs_rest.csv',index=False)
EOF
$N $PY $C/04b_known_jobs.py                                         # jobs_known.csv (known pair members that are not parents)

# ---- 4. cutouts from the L2 files by HTTP range requests (resumable: done_<k>.txt lists finished detector-exposures)
$N $PY -u $C/05b_prefetch_psf.py 4 > $W/05b_prefetch.log            # CRDS ePSF references -> crds/*.npz
for k in 0 1 2; do $N $PY -u $C/05_harvest.py $W/jobs_F19.csv $W/cut_F19 $k 3 --threads 4 >> $W/cut_F19/log_$k.txt 2>&1 & done; wait
$N $PY -u $C/05_harvest.py $W/jobs_known.csv $W/cut_known 0 1 --nostars --noprefilter --threads 3 > $W/cut_known.log 2>&1
#   (a) outside COSMOS the harvest first ran as 3 workers on jobs_rest.csv (--threads 5, then 9, then 16, with the
#   per-file chunk pools reduced in the script from 8+4 to 3+2 to 1+1 threads), was stopped, and was then run as
#   5 workers x 2 request threads on per-field job files in this order (set without any measurement of those fields):
$PY - <<'EOF'
import pandas as pd
W='work/qsopair/'; J=pd.read_csv(W+'jobs_rest.csv',low_memory=False)
for ph,fl in ((1,['F33','F35','F04','F13','F27']),(2,['F01']),(3,['F02']),(4,['F03','F09','F05','F34']),(5,['F37'])):
    J[J.field.isin(fl)].to_csv(W+'jobs_rest_ph%d.csv'%ph,index=False)
EOF
for k in 0 1 2 3 4; do
  ( for ph in 1 2 3; do $N $PY -u $C/05_harvest.py $W/jobs_rest_ph$ph.csv $W/cut_rest $k 5 --threads 2 >> $W/cut_rest_log_$k.txt 2>&1; done ) &
done; wait
#   The fields harvested before the phases (all except those named above) came from the first passes over
#   jobs_rest.csv. Phases 4 and 5 were emptied before they started (stopped on the clock): F03, F05, F09, F37 were
#   not read and F34 only in the part fetched by the first passes.
#   INLINE: jobs_pc.csv = the rows of jobs.csv for the parents F37_01295 and F37_00662 (members of listed dual-AGN
#   candidates in the unread field F37), harvested alone as positive controls:
$N $PY -u $C/05_harvest.py $W/jobs_pc.csv $W/cut_pc 0 1 --nostars --noprefilter --threads 4

# ---- 5. PSF-model systematic term per filter from control stars; companion search on every cutout
$N $PY $C/06b_calib_sys.py $W/sys_F19.json $W/cut_F19  > $W/meas/calib_F19.log    # F062, F158
$N $PY $C/06b_calib_sys.py $W/sys_rest.json $W/cut_rest > $W/meas/calib_rest.log  # other filters, on the shards present at 00:38 UTC
#   INLINE: sys.json (dated note in the rules file)
$PY - <<'EOF'
import json
W='work/qsopair/'
a=json.load(open(W+'sys_F19.json')); b=json.load(open(W+'sys_rest.json'))
s=dict(F062=a['F062'],F158=a['F158'],F087=b['F087'],F106=b['F106'],F146=b['F146'],F129=b['default'],F184=b['default'],F213=b['default'],default=b['default'])
json.dump(s,open(W+'sys.json','w'),indent=1)
EOF
for k in 0 1; do $N $PY $C/06_measure.py $W/cut_F19 $W/meas/F19 $k 2 --sysfile $W/sys_F19.json > $W/meas/F19_$k.log 2>&1 & done; wait
#   (b) outside COSMOS, in five lists of shards as the harvest delivered them (A: 104 shards, all control objects;
#   B 171, C 105, D 30, E 39 shards with one third of the control objects, --ctrlfrac 3; dated note in the rules file):
for k in 0 1; do $N $PY -u $C/06_measure.py $W/cut_rest $W/meas/rest.A $k 2 --sysfile $W/sys.json --list $W/meas/rest_listA.txt > $W/meas/rest.A_$k.log 2>&1 & done; wait
for k in 0 1; do $N $PY -u $C/06_measure.py $W/cut_rest $W/meas/rest.B $k 2 --sysfile $W/sys.json --list $W/meas/rest_listB.txt --ctrlfrac 3 > $W/meas/rest.B_$k.log 2>&1 & done; wait
for L in C D; do for k in 0 1 2 3; do $N $PY -u $C/06_measure.py $W/cut_rest $W/meas/rest.$L $k 4 --sysfile $W/sys.json --list $W/meas/rest_list$L.txt --ctrlfrac 3 > $W/meas/rest.${L}_$k.log 2>&1 & done; wait; done
for k in 0 1 2 3 4 5; do $N $PY -u $C/06_measure.py $W/cut_rest $W/meas/rest.E $k 6 --sysfile $W/sys.json --list $W/meas/rest_listE.txt --ctrlfrac 3 > $W/meas/rest.E_$k.log 2>&1 & done; wait
$N $PY -u $C/06_measure.py $W/cut_known $W/meas/known 0 1 --sysfile $W/sys.json
$N $PY -u $C/06_measure.py $W/cut_pc    $W/meas/pc    0 1 --sysfile $W/sys.json
#   amendment A7 (resolved-source fit) was added to 06_measure.py after F19, rest.A and rest.B had been measured;
#   for those three it was run as a separate pass over the same cutouts:
for k in 0 1 2 3; do $N $PY -u $C/06c_extfit.py $W/cut_F19  $W/meas/F19    $k 4 --sysfile $W/sys.json > $W/meas/F19_ext$k.log 2>&1 & done; wait
for k in 0 1 2;   do $N $PY -u $C/06c_extfit.py $W/cut_rest $W/meas/rest.A $k 3 --sysfile $W/sys.json > $W/meas/rest.A_ext$k.log 2>&1 & done; wait
for k in 0 1 2;   do $N $PY -u $C/06c_extfit.py $W/cut_rest $W/meas/rest.B $k 3 --sysfile $W/sys.json > $W/meas/rest.B_ext$k.log 2>&1 & done; wait

# ---- 6. selection (thresholds from controls, cross-exposure confirmation), grades, control statistics
$N $PY $C/07_select.py $W/sel_F19 $W/meas/F19                       # COSMOS alone (preliminary; thresholds used by the injections)
$N $PY $C/14_grade.py $W/sel_F19
#   a preliminary selection of all fields measured by 02:42 UTC (without list E, i.e. without F01/F02) is kept in sel_prelim/
$N $PY $C/07_select.py $W/sel $W/meas/F19 $W/meas/rest.A $W/meas/rest.B $W/meas/rest.C $W/meas/rest.D $W/meas/rest.E $W/meas/known $W/meas/pc
$N $PY -u $C/14_grade.py $W/sel --minsep 0.274                      # all fields (numbers kept as *_allfields.csv by the next line)
$N $PY -u $C/14_grade.py $W/sel --minsep 0.274 --exclude F01,F13,F27   # amendment A8: final grades and comparisons

# ---- 7. injections (model PSF on parents and on stars through the whole chain; real-star stamps, single exposure)
for k in 0 1 2; do $N $PY -u $C/08_inject.py $W/cut_F19 $W/sel_F19 $W/inj_F19/model_$k.parquet $k 3 --sysfile $W/sys.json --maxobj 300 > $W/inj_F19/model_$k.log 2>&1 & done
$N $PY -u $C/08_inject.py $W/cut_F19 $W/sel_F19 $W/inj_F19/modelS_0.parquet 0 1 --sysfile $W/sys.json --kindP S --maxobj 300 > $W/inj_F19/modelS_0.log 2>&1 &
for k in 0 1 2 3 4 5; do $N $PY -u $C/08_inject.py $W/cut_F19 $W/sel_F19 $W/inj_F19/star_$k.parquet $k 6 --sysfile $W/sys.json --mode star --ninj 2 > $W/inj_F19/star_$k.log 2>&1 & done
wait
$N $PY $C/15_inject_summary.py $W/inj_F19                           # inj_F19/efficiency.csv, limit.json

# ---- 8. reverse search without a parent catalogue (amendment A6)
$N $PY -u $C/11_revcat.py > $W/11_revcat.log                        # per-filter L4 catalogues of the 26 four-filter fields
$N $PY -I $C/12_revmerge.py                                         # rev/merged.parquet, rev/locus.json
$N $PY -I $C/13_reverse.py                                          # rev/selected.parquet, pairs.csv, pair_counts.csv, summary.json

# ---- 9. tests of the alternatives for every grade 1 companion, extra checks, positive controls
#    $PY $C/10_dossier.py <tag> <pid> <ra> <dec> <rid> <dE> <dN>   all filters and dates of one object -> cand/<tag>/
$N $PY -u $C/10_dossier.py full_F42_00075 F42_00075 322.21387 -25.028488 0.5 -1.124 -0.509
$N $PY -u $C/10_dossier.py full_F35_00217 F35_00217 267.563444 64.256032 0.5 1.082 1.192 --maxexp 40
$N $PY -u $C/16_checks.py $W/sel > $W/sel/checks.log 2>&1           # runs 10_dossier.py for each companion; catalogue, SIMBAD, NED, Skydex checks
$N $PY -u $C/10_dossier.py full_F35_00287 F35_00287 268.827253 65.028283 0.5 0.727 -0.094 --maxexp 40
$N $PY -I $C/17_pair_f35.py                                         # three-band star test (post-hoc extra check) -> extra_evidence.csv
$N $PY $C/10_dossier.py pc_COSMOS5921 F19_05842 149.84071 2.11063 0.5 -0.062 0.727 --fromsel $W/sel_F19
$N $PY $C/10_dossier.py pc_CID42 F19_00200 150.17973306 2.11034694 0.5 0.319 -0.373 --fromsel $W/sel
$N $PY -u $C/16_checks.py $W/sel --nodossier > $W/sel/checks2.log 2>&1   # final outcomes, with the extra evidence
$N $PY $C/18_controls.py $W/sel                                     # sel/positive_controls.csv
$N $PY $C/20_sheets.py $W/sel                                       # contact sheets viewed after the grades were fixed

# ---- 10. numbers, figures, draft entry
$PY code/skydex/build_index.py                                      # shared Skydex index (not part of this directory)
$N $PY $C/19_report.py $W/sel $W/inj_F19                            # sel/report/summary.json, fields.csv, figures, lens-search overlap
$PY skydex/qsopair/roman-commissioning-close-quasar-pair-search-null/make_entry.py
