#!/bin/bash
# Order of the follow-up steps. Run from the project root. Each analysis step is one single-threaded process under nice and ionice;
# start a step only while the 1-minute load is below the project's gate. Requests: at most 4 at a time per outside host.
PY="nice -n 19 ionice -c3 .venv/bin/python"; R=work/wd/fu/raw
for i in 3230 1400 4699; do $PY code/wd/fu/f01_fetch.py $i gaia ps1 sdss viz; $PY code/wd/fu/f02_ztf_cmp.py $i n=10; done   # (the lead object's own ZTF light curve came from f01_fetch.py <iwd> ztf, by position)
$PY code/wd/fu/f01_fetch.py 100015 sdss; $PY code/wd/fu/f02_desi.py; $PY code/wd/fu/f04_nullcontrol.py 3230; $PY code/wd/fu/f04_nullcontrol.py 1400; $PY code/wd/fu/f05_models.py
$PY code/wd/fu/f03_desispec.py 3230 main bright 9506 39632971942068741; $PY code/wd/fu/f03_desispec.py 1400 main bright 11076 39633244441808344
$PY code/wd/fu/f03_desispec.py 1157 main bright 11740 39633513275720520; $PY code/wd/fu/f03_desispec.py 1165 main bright 11734 39633511488948078
$PY code/wd/fu/f10_phot.py 3230:17748:480:7.576:0.412; $PY code/wd/fu/f10_phot.py 1400:32281:414:7.40:0.40; $PY code/wd/fu/f10_phot.py 4699:6415:500:8.0:0.6 h0=5843
bash work/wd/fu/run_spec.sh          # f11_spec.py and f12_velocity.py on targets and controls (the list of calls is in that file, copied below as run_spec.sh)
$PY code/wd/fu/f13_roman_visits.py; for i in 3230 1400 4699; do $PY code/wd/fu/f14_ps1_gaia.py $i; done; $PY code/wd/fu/f16_ps1_cmp.py 3230; $PY code/wd/fu/f16_ps1_cmp.py 1400; $PY code/wd/fu/f17_halpha.py
for i in 3230 1400 4699; do bash work/wd/fu/run_ztf.sh $i shuffle 5; bash work/wd/fu/run_ztf.sh $i inject 5; $PY code/wd/fu/f15_ztf.py $i final; done
$PY code/wd/fu/f20_prog1006.py; $PY code/wd/fu/f21_prog1087.py; $PY code/wd/fu/f30_figure.py; $PY code/wd/fu/f31_make_followup.py
$PY code/wd/fu/f19_latent.py; bash code/wd/fu/run_same_exp.sh   # latent-image test; other fibres of the same DESI exposures (post hoc)
$PY code/wd/fu/f22_period_checks.py   # after f15 final of the lead object (post hoc checks of the period)
