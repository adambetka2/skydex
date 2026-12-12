#!/bin/sh
# NIRPS near-infrared laser-line search: every step from public ESO data to every number in the finding.
#
# usage:  sh run.sh [download | analyse | all]          (default: all)
#
# Needs Python >= 3.11 with the packages in requirements.txt, network access to archive.eso.org, about 5 GB of
# disk with CLEAN=1 (about 9 GB without), and about 14-15 GB of byte-range downloads (about 8 MB per spectrum,
# 1,799 spectra): about 4 h at the default 1 MB/s. Analysis is about 6 CPU-hours (each step runs on one core) and
# needs about 3 GB of RAM (the cube, search and injection steps hold all of a target's epochs in memory).
#
# Environment:
#   TECHNO_DATA   working directory for spectra and outputs (default ./data)
#   PY            python interpreter (default python3)
#   NICE          prefix for every step (default "nice -n 15"; set NICE= to disable)
#   CLEAN=1       delete each target's spectrum cube once its last step has run
#   TECHNO_NIGHT_PAUSE=1   pause downloads 22:00-07:00 London (the budget this search ran under)
#   The download rate (bytes/s) is read from $TECHNO_DATA/.netrate on every request (default 1e6).
#
# Outputs: $TECHNO_DATA/out/<target>/{summary,final,vet2,...}.json, $TECHNO_DATA/figs/*.png and
# $TECHNO_DATA/RESULTS_tables.md, d8loss.json (coverage, D8 loss), counts.json
# (candidate accounting) and out/<target>/atmfrac.json (searched pixels with ATM < 0.9). Compare with the committed results:  $PY techno/compare.py results $TECHNO_DATA/out <targets>
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
export TECHNO_DATA="${TECHNO_DATA:-$PWD/data}"
export TECHNO_NIST="${TECHNO_NIST:-$HERE/inputs/nist_lines.json}"
D=$TECHNO_DATA; O=$D/out; F=$D/figs; S=$HERE/techno
PYI="${NICE-nice -n 15} ${PY:-python3} -I"
STAGE=${1:-all}
mkdir -p "$D" "$O" "$F"

# Proxima b (Suarez Mascareno et al. 2020, Table 3): P, T_periastron (BJD), e, omega (rad). Used only for S1b.
PLANET=11.18427,2458530.1,0.124,-1.32
# 2MASS J, H and Gaia DR3 parallax (mas) for the power conversion
PHOT_proxima="5.357 4.835 768.0665"
PHOT_barnard_all="5.244 4.834 546.976"
PHOT_gj581="6.706 6.095 158.718"
PHOT_gj317="7.934 7.321 65.87719"
PHOT_l98_59="7.933 7.359 94.26636"

dl() { $PYI "$S/download.py" "$D/$1" --ids "$HERE/pins/$1.txt" ${2:+--reuse "$D/$2"}; }
cube() { [ -f "$D/$1/f.npy" ] || $PYI "$S/cube.py" "$D/$1"; }
clean() { [ "${CLEAN:-0}" = 1 ] && rm -f "$D/$1"/f.npy "$D/$1"/e.npy "$D/$1"/sky.npy "$D/$1"/atm.npy "$D/$1"/qual.npy || true; }

if [ "$STAGE" = download ] || [ "$STAGE" = all ]; then
  dl barnard_all
  dl barnard barnard_all          # the 141-epoch reference set is a subset of the full Barnard set
  dl hr1903
  dl proxima
  dl gj581
  dl gj317
  dl l98-59
  echo DOWNLOAD_DONE
fi
[ "$STAGE" = download ] && exit 0

# --- reference stars: instrument catalogue (HR 1903, rule 4) and S2 reference (Barnard, 141 epochs) ---
cube barnard                       # before barnard_all: its files are hard links to barnard_all's
cube barnard_all
cube hr1903;  [ -f "$O/hr1903/main.npz" ]  || $PYI "$S/search.py" "$D/hr1903" "$O/hr1903";   clean hr1903
[ -f "$O/barnard/main.npz" ] || $PYI "$S/search.py" "$D/barnard" "$O/barnard";              clean barnard

# --- stage A for one target: main search, raw (airglow-control) search, injections (S1c 6 passes, S1b 6, S1a 2) ---
stageA() {  # NAME [PLANET]
  N=$1; P=$2; mkdir -p "$O/$N"; cube "$N"
  $PYI "$S/search.py" "$D/$N" "$O/$N" ${P:+--planet $P}
  $PYI "$S/search.py" "$D/$N" "$O/$N/raw" --raw
  for c in S1c S1b S1a; do
    [ "$c" = S1b ] && [ -z "$P" ] && continue
    np=6; [ "$c" = S1a ] && np=2
    rm -f "$O/$N/inj_$c.jsonl"
    p=0; while [ $p -lt $np ]; do $PYI "$S/inject.py" "$D/$N" "$O/$N" $c $p ${P:+--planet $P}; p=$((p+1)); done
  done
}
# --- stage B: S2 vs reference, S2 injections, rules 1-6, controls, D7 diagnostics, rules 7-8, D8-D10 labels, report ---
stageB() {  # NAME REF "J H PLX" [PLANET] [proxima-S2-passes]
  N=$1; REF=$2; PH=$3; P=$4
  $PYI "$S/s2.py" "$O/$N" "$O/$REF"
  rm -f "$O/$N/inj_S2.jsonl"
  if [ "$5" = proxima ]; then   # Proxima: 6 passes at the pre-registered amplitudes, then 2 at the D6 extension
    for p in 0 1 2 3 4 5; do $PYI "$S/inject.py" "$D/$N" "$O/$N" S2 $p --ref "$O/$REF"; done
    for p in 6 7; do $PYI "$S/inject.py" "$D/$N" "$O/$N" S2 $p --ref "$O/$REF" --amps 0.32,0.64,1.28,2.56; done
  else                          # extension targets: the full D6 amplitude list in all 6 passes (D8)
    for p in 0 1 2 3 4 5; do $PYI "$S/inject.py" "$D/$N" "$O/$N" S2 $p --ref "$O/$REF" --amps 0.005,0.01,0.02,0.04,0.08,0.16,0.32,0.64,1.28,2.56; done
  fi
  $PYI "$S/vet.py" "$D/$N" "$O/$N" "$O/hr1903" ${P:+--planet $P} --skip=S1b
  $PYI "$S/s2diag.py" "$O/$N" "$O/$REF"
  $PYI "$S/controls.py" "$O/$N" "$O/$N/raw"
  $PYI "$S/vet_s1c.py" "$D/$N" "$O/$N"
  $PYI "$S/vet2.py" "$D/$N" "$O/$N" ${P:+--planet $P} --ref "$O/$REF" --isolated_only
  $PYI "$S/profile_fit.py" "$D/$N" "$O/$N" --vet2
  $PYI "$S/vetted_look.py" "$D/$N" "$O/$N" "$F" "$N"
  $PYI "$S/finalize.py" "$O/$N"
  $PYI "$S/report.py" "$O/$N" "$N" $PH "$F"
  $PYI "$S/atmfrac.py" "$D/$N" "$O/$N/atmfrac.json"
  clean "$N"
}

stageA proxima "$PLANET";  stageB proxima barnard "$PHOT_proxima" "$PLANET" proxima
for N in gj581 gj317 l98-59; do
  eval PH=\"\$PHOT_$(echo $N | tr - _)\"
  stageA $N;  stageB $N barnard "$PH"
done
stageA barnard_all;  stageB barnard_all proxima "$PHOT_barnard_all"
$PYI "$S/table.py" proxima gj581 gj317 l98-59 barnard_all > "$D/RESULTS_tables.md"
$PYI "$S/d8loss.py" "$O" "$D/d8loss.json"
$PYI "$S/counts.py" "$O" "$D/counts.json"
echo ANALYSIS_DONE
