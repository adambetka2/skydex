"""Independent PS1-only test for WD 3600784101453881088: fit position + proper motion (parallax fixed at 11 mas) to the
per-image-calibrated PS1 DR2 positions (2010-2014), compare with the Gaia DR4 5-parameter linear motion, and put the
same calibrated field stars (Gaia DR4 RUWE < 1.3) through the identical fit to measure the scatter."""
import json, numpy as np, pandas as pd
from nbh.ps1test import plx_factors
from nbh.gaia import q
D = './data'; W = f'{D}/raw/wd3600'
ra0, dec0 = 180.863, -3.864; cd = np.cos(np.radians(dec0))
def fit(t_mjd, x, y, ex, ey, plx, ra_c, dec_c):
    t_mjd = np.asarray(t_mjd, float); x, y, ex, ey = (np.asarray(v, float) for v in (x, y, ex, ey))
    t = (t_mjd - 55197.0) / 365.25 + 2010.0; fa, fd = plx_factors(t_mjd, ra_c, dec_c); tc = 2012.3
    out = []
    for v, e, f in ((x, ex, fa), (y, ey, fd)):
        A = np.vstack([np.ones_like(t), t - tc]).T / e[:, None]; b = (v - plx * f) / e
        p, *_ = np.linalg.lstsq(A, b, rcond=None); C = np.linalg.inv(A.T @ A); r = b - A @ p
        s = max(1, np.sum(r**2) / (len(b) - 2)); out.append((p, np.sqrt(np.diag(C) * s)))
    return out
g = q(f"""select source_id, ra, dec, parallax, pmra, pmdec, phot_g_mean_mag as gmag, ruwe from gaiadr4.gaia_source
 where 1=CONTAINS(POINT(ra,dec),CIRCLE({ra0},{dec0},0.06)) and parallax is not null""")
T = g[g.source_id == 3600784101453881088].iloc[0]
def gaia_pred(s, t):   # Gaia DR4 linear position at epoch t (no parallax: removed above), mas relative to ra0/dec0
    return (s.ra - ra0) * cd * 3.6e6 + s.pmra * (t - 2017.5), (s.dec - dec0) * 3.6e6 + s.pmdec * (t - 2017.5)
# target
d = pd.read_csv(f'{W}/det_corr.csv'); d = d[d.psfQfPerfect > 0.9]
x = (d.ra.values - ra0) * cd * 3.6e6; y = (d.dec.values - dec0) * 3.6e6
(pa, ea), (pd_, ed) = fit(d.obsTime.values, x, y, np.hypot(d.raErr * 1e3, 8), np.hypot(d.decErr * 1e3, 8), 11.0, ra0, dec0)
gx, gy = gaia_pred(T, 2012.3)
res = dict(target=dict(n=len(d), pm=[pa[1], pd_[1]], pm_err=[ea[1], ed[1]], dpos_2012=[pa[0] - gx, pd_[0] - gy], pos_err=[ea[0], ed[0]],
                       gaia_dr4_pm=[T.pmra, T.pmdec]))
# field stars through the same calibration (target_det_corrected style): recompute per-image offsets from ps1sys outputs
f = pd.read_csv(f'{W}/field_det.csv'); f = f[f.psfQfPerfect > 0.9]
tt = (f.obsTime.values - 55197.0) / 365.25 + 2010.0; fa, fd = plx_factors(f.obsTime.values, ra0, dec0)
f['xa'] = (f.ra - ra0) * cd * 3.6e6; f['xd'] = (f.dec - dec0) * 3.6e6; f['sid'] = 0; f['ra_'] = np.nan; f['rd_'] = np.nan
cl = g[(g.ruwe < 1.3) & (g.source_id != T.source_id)]
for k, s in enumerate(cl.itertuples()):
    px = (s.ra - ra0) * cd * 3.6e6 + s.pmra * (tt - 2017.5) + s.parallax * fa; py = (s.dec - dec0) * 3.6e6 + s.pmdec * (tt - 2017.5) + s.parallax * fd
    m = np.hypot(f.xa - px, f.xd - py) < 300
    f.loc[m, 'sid'] = k + 1; f.loc[m, 'ra_'] = (f.xa - px)[m]; f.loc[m, 'rd_'] = (f.xd - py)[m]
c = f[f.sid > 0]; off = c.groupby('imageID')[['ra_', 'rd_']].median(); n = c.groupby('imageID').size()
f = f.join(off.rename(columns={'ra_': 'oa', 'rd_': 'od'}), on='imageID').join(n.rename('nk'), on='imageID')
f = f[f.nk >= 5]
fs = []
for sid, s in f[f.sid > 0].groupby('sid'):
    if len(s) < 20: continue
    G = cl.iloc[int(sid) - 1]
    (a1, _), (d1, _) = fit(s.obsTime.values, s.xa - s.oa, s.xd - s.od, np.hypot(s.raErr * 1e3, 8), np.hypot(s.decErr * 1e3, 8), G.parallax, ra0, dec0)
    gx, gy = gaia_pred(G, 2012.3)
    fs.append(dict(G=G.gmag, dpm=[a1[1] - G.pmra, d1[1] - G.pmdec], dpos=[a1[0] - gx, d1[0] - gy]))
F = pd.DataFrame(fs); F = F[(F.G > 18) & (F.G < 20.5)]
dpm = np.array(F.dpm.tolist()); dpos = np.array(F.dpos.tolist())
res['field'] = dict(n=len(F), G_range=[float(F.G.min()), float(F.G.max())], dpm_std=list(dpm.std(0)), dpm_mean=list(dpm.mean(0)), dpos_std=list(dpos.std(0)), dpos_mean=list(dpos.mean(0)))
print(json.dumps(res, indent=1, default=float)); json.dump(res, open(f'{D}/ps1only_3600784101453881088.json', 'w'), indent=1, default=float)
