"""ZTF DR per-epoch positions of WD 3600784101453881088, calibrated per exposure/quadrant against Gaia DR4 field stars,
then compared out of sample with the light and heavy joint Gaia+PS1 orbit solutions."""
import json, numpy as np, pandas as pd
from nbh.gaia import q
from nbh.ps1test import plx_factors
from nbh.jointps1 import Joint
from nbh.gapfit import orbit_sky
D = './data'; Z = f'{D}/raw/wd3600/ztf'
ra0, dec0, cd = 180.8631, -3.8640, np.cos(np.radians(-3.8640))
f = pd.read_csv(f'{Z}/field.csv'); f = f[(f.catflags == 0)]
f['key'] = f.expid.astype(str) + '_' + f.ccdid.astype(str) + '_' + f.qid.astype(str)
g = q(f"""select source_id, ra, dec, parallax, pmra, pmdec, phot_g_mean_mag as gmag, bp_rp, ruwe from gaiadr4.gaia_source
 where 1=CONTAINS(POINT(ra,dec),CIRCLE({ra0},{dec0},0.07)) and parallax is not null and phot_g_mean_mag < 20.5""")
mean = f.groupby('oid')[['ra', 'dec']].median()
t = (f.mjd.values - 55197.0) / 365.25 + 2010.0; fa, fd = plx_factors(f.mjd.values, ra0, dec0)
f['xa'] = (f.ra - ra0) * cd * 3.6e6; f['xd'] = (f.dec - dec0) * 3.6e6
f['pa'] = np.nan; f['pd'] = np.nan; f['G'] = np.nan; f['col'] = np.nan; f['ok'] = False
for oid, m in mean.iterrows():
    sep = np.hypot((g.ra - m.ra) * cd, g.dec - m.dec) * 3600
    if sep.min() > 1.5: continue
    s = g.iloc[int(np.argmin(sep))]; ii = (f.oid == oid).values
    f.loc[ii, 'pa'] = (s.ra - ra0) * cd * 3.6e6 + s.pmra * (t[ii] - 2017.5) + s.parallax * fa[ii]
    f.loc[ii, 'pd'] = (s.dec - dec0) * 3.6e6 + s.pmdec * (t[ii] - 2017.5) + s.parallax * fd[ii]
    f.loc[ii, 'G'] = s.gmag; f.loc[ii, 'col'] = s.bp_rp; f.loc[ii, 'ok'] = (s.ruwe < 1.3) and (s.source_id != 3600784101453881088)
f['ra_'] = f.xa - f.pa; f['rd_'] = f.xd - f.pd
c = f[f.ok & f.pa.notna()]
off = c.groupby('key')[['ra_', 'rd_']].median().rename(columns={'ra_': 'oa', 'rd_': 'od'}); n = c.groupby('key').size().rename('nk')
f = f.join(off, on='key').join(n, on='key'); f['ca'] = f.ra_ - f.oa; f['cdd'] = f.rd_ - f.od
c = f[f.ok & f.pa.notna() & (f.nk >= 8)]
mad = lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))
print('field stars', c.oid.nunique(), 'detections', len(c), 'exposures', c.key.nunique())
for (lo, hi) in [(15.5, 17.5), (17.5, 18.5), (18.5, 19.0), (19.0, 19.5), (19.5, 20.0), (20.0, 20.5)]:
    s = c[(c.G >= lo) & (c.G < hi)]
    if len(s) > 20: print(f'G {lo}-{hi} n {len(s)} raw {mad(s.ra_):.0f}/{mad(s.rd_):.0f} corrected {mad(s.ca):.0f}/{mad(s.cdd):.0f} mas')
# DCR per filter vs colour*tan z
c = c.assign(tz=np.tan(np.arccos(1 / c.airmass.clip(lower=1))))
dcr = {}
for fc, s in c.groupby('filtercode'):
    X = np.vstack([np.ones(len(s)), (s.col - s.col.median()) * s.tz]).T
    dcr[fc] = (np.linalg.lstsq(X, s.ca, rcond=None)[0][1], np.linalg.lstsq(X, s.cdd, rcond=None)[0][1], s.col.median())
print('DCR mas per mag colour per tan z', {k: tuple(round(x, 1) for x in v) for k, v in dcr.items()})
# target
T = pd.read_csv(f'{Z}/tgt.csv'); T = T[T.catflags == 0].copy()
T['key'] = T.expid.astype(str) + '_' + T.ccdid.astype(str) + '_' + T.qid.astype(str)
T = T.join(off, on='key').join(n, on='key'); T = T[T.nk >= 8].copy()
tz = np.tan(np.arccos(1 / T.airmass.clip(lower=1)))
T['dcra'] = [dcr[fc][0] * (0.737 - dcr[fc][2]) * z for fc, z in zip(T.filtercode, tz)]
T['dcrd'] = [dcr[fc][1] * (0.737 - dcr[fc][2]) * z for fc, z in zip(T.filtercode, tz)]
T['xa'] = (T.ra - ra0) * cd * 3.6e6 - T.oa - T.dcra; T['xd'] = (T.dec - dec0) * 3.6e6 - T.od - T.dcrd
# empirical per-epoch error: corrected scatter of field stars at the target's ZTF mag (match by ZTF mag, same filter)
err = {}
for fc, s in c.groupby('filtercode'):
    mt = T[T.filtercode == fc].mag.median()
    ss = s[(s.mag > mt - 0.3) & (s.mag < mt + 0.3)]
    err[fc] = (mad(ss.ca), mad(ss.cdd), len(ss), mt)
print('target ZTF epochs used', len(T), T.filtercode.value_counts().to_dict(), 'empirical errors', {k: tuple(round(x, 1) for x in v) for k, v in err.items()})
T['ea'] = [err[fc][0] for fc in T.filtercode]; T['ed'] = [err[fc][1] for fc in T.filtercode]
T.to_csv(f'{Z}/target_ztf_corrected.csv', index=False)
# predictions from each joint solution
res = {}
for tag, offs in (('_corr_nooff', False), ('_corr_off', True)):
    J = Joint(3600784101453881088, 11.0, 0.6, f'{D}/raw/wd3600/det_corr.csv', sG=2.16, floor=8, offsets=offs)
    ra_g, de_g = J.st.ep.ra0.iloc[0], J.st.ep.dec0.iloc[0]
    xa = T.xa.values + (ra0 - ra_g) * cd * 3.6e6; xd = T.xd.values + (dec0 - de_g) * 3.6e6
    tt = (T.mjd.values - 55197.0) / 365.25; za, zd = plx_factors(T.mjd.values, ra_g, de_g)
    o = json.load(open(f'{D}/joint_3600784101453881088_f8{tag}.json'))
    for m, v in o.items():
        th = np.array(v['theta']); st = J.st; M2 = float(m)
        b = J.resid(th, M2); bb = np.concatenate([(st.ep.w.values) / (st.sig * np.sqrt(J.sG)), J.xa / J.ea, J.xd / J.ed])
        lp, sc, ss_, Om, ci, ph = th; P = 10**lp; e = min(sc * sc + ss_ * ss_, .97); om = np.arctan2(ss_, sc); inc = np.arccos(ci); tp = ph * P
        a = st.plx * (P * P * (st.M1 + M2))**(1 / 3) * M2 / (st.M1 + M2)
        oa, od, _ = orbit_sky(st.t, P, e, om, Om, inc, tp, a); pa, pd_, _ = orbit_sky(J.tp_, P, e, om, Om, inc, tp, a)
        y = np.concatenate([(st.ep.w.values - (st.sn * oa + st.cs * od)) / (st.sig * np.sqrt(J.sG)), (J.xa - pa) / J.ea, (J.xd - pd_) / J.ed])
        p, *_ = np.linalg.lstsq(J.A, y, rcond=None)
        qa, qd, _ = orbit_sky(tt, P, e, om, Om, inc, tp, a)
        from nbh.orbitfit import TREF
        ma = p[0] + p[2] * za + p[3] * (tt - TREF) + qa; md = p[1] + p[2] * zd + p[4] * (tt - TREF) + qd
        ra_r = (xa - ma) / T.ea.values; rd_r = (xd - md) / T.ed.values
        # also allow a free constant ZTF offset (2 params) as a check
        oA, oD = np.median(xa - ma), np.median(xd - md)
        chi = float(np.sum(ra_r**2 + rd_r**2)); chio = float(np.sum(((xa - ma - oA) / T.ea)**2 + ((xd - md - oD) / T.ed)**2))
        res[f'{tag}:{m}'] = dict(chi2=chi, chi2_freeoff=chio, med_off=[float(oA), float(oD)], P=P, e=e)
        print(tag, m, f'P {P:.1f} e {e:.2f}  ZTF chi2 {chi:.1f}  (with free offset {chio:.1f}, offset {oA:.0f},{oD:.0f} mas)  N {2*len(T)}')
# yearly means of residuals against light (1.2, nooff) for display
json.dump(res, open(f'{D}/ztf_oos_3600784101453881088.json', 'w'), indent=1)
