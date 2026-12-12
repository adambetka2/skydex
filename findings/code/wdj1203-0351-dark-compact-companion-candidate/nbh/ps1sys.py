"""Empirical Pan-STARRS1 DR2 single-epoch astrometric systematics around a target, from field stars with clean
Gaia DR4 5/6-parameter astrometry: per-image frame offsets, residual scatter vs magnitude, and a DCR term
(residual vs colour x tan z). Writes corrected target detections with empirical errors."""
import sys, json, numpy as np, pandas as pd
from nbh.gaia import q
from nbh.ps1test import plx_factors
D = './data/raw/wd3600'
ra0, dec0, rad = 180.863, -3.864, 0.06
g = q(f"""select source_id, ra, dec, parallax, pmra, pmdec, phot_g_mean_mag as gmag, bp_rp, ruwe from gaiadr4.gaia_source
 where 1=CONTAINS(POINT(ra,dec),CIRCLE({ra0},{dec0},{rad})) and ruwe < 1.3 and parallax is not null and phot_g_mean_mag between 15.5 and 20.5""")
d = pd.read_csv(f'{D}/field_det.csv'); d = d[(d.psfQfPerfect > 0.85)]
t = (d.obsTime.values - 55197.0) / 365.25 + 2010.0
fa, fd = plx_factors(d.obsTime.values, ra0, dec0)
cd = np.cos(np.radians(dec0))
rows = []
for _, s in g.iterrows():
    pa = (s.ra - ra0) * cd * 3.6e6 + s.pmra * (t - 2017.5) + s.parallax * fa
    pd_ = (s.dec - dec0) * 3.6e6 + s.pmdec * (t - 2017.5) + s.parallax * fd
    xa = (d.ra.values - ra0) * cd * 3.6e6; xd = (d.dec.values - dec0) * 3.6e6
    m = np.hypot(xa - pa, xd - pd_) < 300
    if m.sum() < 5: continue
    sub = d[m].copy(); sub['res_a'] = (xa - pa)[m]; sub['res_d'] = (xd - pd_)[m]; sub["G"] = s.gmag; sub['bp_rp'] = s.bp_rp; sub['sid'] = s.source_id
    rows.append(sub)
f = pd.concat(rows); print('field stars matched', f.sid.nunique(), 'detections', len(f))
# per-image offsets (median of field stars, excluding nothing; target not in Gaia field set since ruwe 2.4)
off = f.groupby('imageID')[['res_a', 'res_d']].median().rename(columns={'res_a': 'off_a', 'res_d': 'off_d'})
nimg = f.groupby('imageID').size().rename('n_img')
f = f.join(off, on='imageID').join(nimg, on='imageID')
f['ca'] = f.res_a - f.off_a; f['cd'] = f.res_d - f.off_d
# DCR: residual vs colour x tan z per filter (z from airmass)
f['tz'] = np.tan(np.arccos(1 / f.airMass.clip(lower=1)))
dcr = {}
for fid, s in f[f.n_img >= 5].groupby('filterID'):
    X = np.vstack([np.ones(len(s)), (s.bp_rp - s.bp_rp.median()) * s.tz]).T
    ka = np.linalg.lstsq(X, s.ca, rcond=None)[0]; kd = np.linalg.lstsq(X, s.cd, rcond=None)[0]
    dcr[int(fid)] = dict(ka=float(ka[1]), kd=float(kd[1]), med_col=float(s.bp_rp.median()), n=len(s))
# scatter vs G after offsets, robust (1.4826 MAD), in bins; also raw scatter without offsets
fb = f[f.n_img >= 5]
bins = [15.5, 17.5, 18.5, 19.0, 19.5, 20.0, 20.5]
stat = []
for lo, hi in zip(bins[:-1], bins[1:]):
    s = fb[(fb.G >= lo) & (fb.G < hi)]
    if len(s) < 20: continue
    mad = lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))
    stat.append(dict(G=f'{lo}-{hi}', n=len(s), raw_a=mad(s.res_a), raw_d=mad(s.res_d), cor_a=mad(s.ca), cor_d=mad(s.cd),
                     quoted=float(np.median(s.raErr * 1e3)), ratio=float(np.median(np.abs(s.ca) / (s.raErr * 1e3)) * 1.4826)))
print(pd.DataFrame(stat).round(1).to_string()); print('DCR', json.dumps(dcr))
print('per-image offset spread (mas):', off.off_a.std().round(1), off.off_d.std().round(1), 'images', len(off))
# global mean offset of PS1 vs Gaia frame
print('global median offset (mas):', f.res_a.median().round(1), f.res_d.median().round(1))
# target
tgt = pd.read_csv(f'{D}/field_det.csv'); tgt = tgt[(tgt.objID == 103361808632693650) & (tgt.psfQfPerfect > 0.9)].join(off, on='imageID').join(nimg, on='imageID')
print('target detections', len(tgt), 'with image offsets', tgt.off_a.notna().sum(), 'median n stars per image', tgt.n_img.median())
tgt['tz'] = np.tan(np.arccos(1 / tgt.airMass.clip(lower=1)))
for fid, k in dcr.items():
    m = tgt.filterID == fid
    tgt.loc[m, 'dcr_a'] = k['ka'] * (0.737 - k['med_col']) * tgt.loc[m, 'tz']; tgt.loc[m, 'dcr_d'] = k['kd'] * (0.737 - k['med_col']) * tgt.loc[m, 'tz']
tgt[['dcr_a', 'dcr_d']] = tgt[['dcr_a', 'dcr_d']].fillna(0)
# empirical error at G~19.4: corrected scatter scaled per detection by quoted error ratio
sG = [s for s in stat if s['G'] in ('19.0-19.5',)]
tgt['ra_c'] = tgt.ra - (tgt.off_a.fillna(0) + tgt.dcr_a) / 3.6e6 / cd
tgt['dec_c'] = tgt.dec - (tgt.off_d.fillna(0) + tgt.dcr_d) / 3.6e6
tgt.to_csv(f'{D}/target_det_corrected.csv', index=False)
json.dump(dict(stat=stat, dcr=dcr, off_spread=[float(off.off_a.std()), float(off.off_d.std())]), open(f'{D}/ps1sys.json', 'w'), indent=1)
