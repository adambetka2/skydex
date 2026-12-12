#!/bin/sh
# Rebuilds every number in the finding for WDJ120327.24-035150.56 (Gaia DR3/DR4 3600784101453881088).
# Needs python3 with numpy, scipy, pandas, pyarrow, requests. Run from anywhere; works in this folder.
set -e
cd "$(dirname "$0")"
W=data/raw/wd3600; mkdir -p $W/ztf data/raw/wdmodels data/logs
# Public inputs. Gaia DR4 epoch astrometry of the target is bundled (data/epoch/ast/); nbh.gaprun.fetch_one refetches from ESA DataLink.
curl -sS "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv?ra=180.863&dec=-3.864&radius=0.06&columns=%5BobjID,detectID,imageID,obsTime,ra,dec,raErr,decErr,filterID,psfFlux,psfQfPerfect,infoFlag,infoFlag2,airMass%5D&pagesize=100000" -o $W/field_det.csv
curl -sS "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE%20180.8631%20-3.8640%200.0004&FORMAT=csv" -o $W/ztf/tgt.csv
curl -sS "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE%20180.8631%20-3.8640%200.07&FORMAT=csv&BAD_CATFLAGS_MASK=32768" -o $W/ztf/field.csv
for t in Table_DA Table_Mass_0.80 Table_Mass_0.85 Table_Mass_0.90 Table_Mass_0.95 Table_Mass_1.00 Table_Mass_1.05 Table_Mass_1.10 Table_Mass_1.15 Table_Mass_1.20 Table_Mass_1.25 Table_Mass_1.30; do
  curl -sS "https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/$t" -o data/raw/wdmodels/$t; done
# 1. PS1 per-image calibration on Gaia field stars, then the corrected positions with errors 1.25x quoted (+8 mas floor in the fit)
python3 -m nbh.ps1sys
python3 - <<'PY'
import pandas as pd
t = pd.read_csv('data/raw/wd3600/target_det_corrected.csv')
pd.DataFrame(dict(obsTime=t.obsTime, ra=t.ra_c, dec=t.dec_c, raErr=1.25*t.raErr, decErr=1.25*t.decErr,
                  psfQfPerfect=t.psfQfPerfect, filterID=t.filterID)).to_csv('data/raw/wd3600/det_corr.csv', index=False)
PY
# 2. Gaia + PS1 mass profiles (PS1 frame fixed / free offset)
python3 -m nbh.jointps1 3600784101453881088 11.0 0.6 $W/det_corr.csv 2.16 8 nooff _corr_nooff
python3 -m nbh.jointps1 3600784101453881088 11.0 0.6 $W/det_corr.csv 2.16 8 off _corr_off
# 3. ZTF calibration and out-of-sample test; 4. joint Gaia + PS1 + ZTF profiles; 5. DR3 prediction
python3 -m nbh.ztfastro
python3 -m nbh.jointztf off
python3 -m nbh.jointztf nooff
python3 -m nbh.dr3check
# 6. Photometric M1, companion light (beta) and composite SED: any cooling age, then coeval prior.
#    W1 = 18.48 +- 0.17 (Legacy Surveys DR10 forced photometry, deblended from the 3.5" neighbour; data/lsdr10/cat.csv, columns cut from
#    from https://www.legacysurvey.org/viewer/ls-dr10/cat.fits?ralo=180.8605&rahi=180.8657&declo=-3.8665&dechi=-3.8615).
#    Parallax prior 11.0 and 10.5 mas (the orbit-corrected parallax depends on M2 and the PS1 reading).
for p in 11.0 10.5; do t=_w1ls; [ $p = 10.5 ] && t=_w1ls_p105
  WDSED_PLX=$p WDSED_TAG=$t python3 -m nbh.wdsed; WDSED_PLX=$p WDSED_TAG=$t python3 -m nbh.wdsed coeval; done
# 7. False-alarm controls (Gaia TAP in HEALPix slices; about 30 s per star)
python3 -m nbh.wdcontrols 64 generic
WDFALSE_OUT=data/wd_false_generic.jsonl python3 -m nbh.wdfalse data/wd_controls_generic.parquet 2 1000 11.0
# 8. SED with the GALEX GII NUV point (22.69 +- 0.07, MAST) at two model errors
for e in 0.1 0.3; do WDSED_NUV=$e python3 -m nbh.wdsed; WDSED_NUV=$e python3 -m nbh.wdsed coeval; done
# 9. Period profile (each P: all other orbit parameters and M2 free), PS1 offset free and frame fixed
python3 -m nbh.pprofile off
python3 -m nbh.pprofile nooff
# 10. Independent PS1-only test (target and 17 Gaia field stars through the same calibration); parallax per M2 and
#     the ZTF chi2 of the no-companion fit
python3 -m nbh.ps1only
python3 -m nbh.plxtable
# 11. Empirical GALEX NUV - G of 78 colour-matched white dwarfs within 50 pc (data/galex_cmp_gaia.csv, from ESA TAP:
#     select source_id, ra, dec, parallax, phot_g_mean_mag as g, bp_rp, pmra, pmdec from gaiadr3.gaia_source where
#     parallax > 20 and parallax_over_error > 20 and bp_rp between 0.67 and 0.81 and
#     phot_g_mean_mag + 5*log10(parallax/100) between 14.25 and 14.9 and ruwe < 1.4)
python3 -m nbh.galexcmp
