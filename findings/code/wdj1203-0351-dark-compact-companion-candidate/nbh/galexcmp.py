"""Empirical NUV check for WD 3600784101453881088: GALEX (MAST Mast.Galex.Catalog) NUV of the 78 Gaia DR3 white dwarfs within
50 pc with the same colour and absolute magnitude (BP-RP 0.67-0.81, M_G 14.25-14.9, RUWE < 1.4), positions moved to 2007.0.
Compares NUV - G with the target (22.69 - 19.36 = 3.33) and with the Montreal 6050 K DA model (24.08 - 19.36 = 4.72)."""
import json, time, requests, numpy as np, pandas as pd
D = './data'; d = pd.read_csv(f'{D}/galex_cmp_gaia.csv'); rows = []
for s in d.itertuples():
    dt = 2007.0 - 2016.0; ra = s.ra + s.pmra * dt / 3.6e6 / np.cos(np.radians(s.dec)); de = s.dec + s.pmdec * dt / 3.6e6
    for k in range(3):
        try:
            j = requests.post('https://mast.stsci.edu/api/v0/invoke', data={'request': json.dumps({"service": "Mast.Galex.Catalog", "params": {"ra": ra, "dec": de, "radius": 0.0015}, "format": "json", "pagesize": 50})}, timeout=60).json(); break
        except Exception:
            time.sleep(5); j = {'data': []}
    best = None
    for r in j.get('data', []):
        sep = np.hypot((r['ra'] - ra) * np.cos(np.radians(de)), r['dec'] - de) * 3600
        if r['nuv_mag'] > 0 and sep < 3 and (best is None or r['nuv_exptime'] > best['nuv_exptime']): best = dict(r, sep=sep)
    rows.append(dict(source_id=s.source_id, G=s.g, bp_rp=s.bp_rp, MG=s.g + 5 * np.log10(s.parallax / 100), plx=s.parallax,
                     nuv=best['nuv_mag'] if best else np.nan, nuv_err=best['nuv_magerr'] if best else np.nan, exptime=best['nuv_exptime'] if best else np.nan,
                     survey=best['survey'] if best else None, artifact=best['nuv_artifact'] if best else None, ndet=len(j.get('data', []))))
    time.sleep(0.3)
R = pd.DataFrame(rows); R['nuv_g'] = R.nuv - R.G; R.to_csv(f'{D}/galex_cmp.csv', index=False)
det = R[R.nuv.notna()]
print(len(R), 'matched;', len(det), 'NUV detected within 3"')
print(det[['source_id', 'G', 'bp_rp', 'MG', 'nuv', 'nuv_err', 'nuv_g', 'survey', 'exptime', 'artifact']].sort_values('nuv_g').to_string(index=False))
print('NUV-G median %.2f, 16-84%% %.2f-%.2f' % (det.nuv_g.median(), *det.nuv_g.quantile([.16, .84])))
