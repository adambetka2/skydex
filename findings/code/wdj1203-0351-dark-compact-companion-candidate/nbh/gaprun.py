"""Run the dark-companion profile over a sample (parquet with source_id, parallax, phot_g_mean_mag, bp_rp, MG,
radial_velocity_error, rv_nb_transits, hip_* columns). Resumable; results appended to <out>.jsonl."""
import sys, os, json, glob, zipfile, io, time, numpy as np, pandas as pd, requests
from multiprocessing import Pool
from nbh.epochast import load
from nbh.gapfit import Star, profile
EP = './data/epoch/ast'
os.makedirs(EP, exist_ok=True)
URL = 'https://gea.esac.esa.int/data-server/data'

def fetch_one(sid):
    f = f'{EP}/{sid}.csv'
    if os.path.exists(f): return
    for t in range(4):
        try:
            r = requests.get(URL, params=dict(RETRIEVAL_TYPE='EPOCH_ASTROMETRY', ID=str(sid), RELEASE='Gaia DR4', FORMAT='csv',
                             DATA_STRUCTURE='DATAMODEL_STANDARD', VALID_DATA='false'), timeout=600)
            c = r.content
            if c[:2] == b'PK':
                z = zipfile.ZipFile(io.BytesIO(c)); c = z.read(z.namelist()[0])
            if r.status_code == 200 and b'source_id' in c[:5000]:
                open(f + '.tmp', 'wb').write(c); os.rename(f + '.tmp', f); return
        except Exception as e:
            pass
        time.sleep(15 * (t + 1))
    open(f'{EP}/{sid}.failed', 'w').write('x')

def download_all(ids, nthreads=5):
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(nthreads) as ex:
        for k, _ in enumerate(ex.map(fetch_one, ids)):
            if k % 20 == 0: print('downloaded', k, '/', len(ids), flush=True)

def download(ids):
    need = [i for i in ids if not os.path.exists(f'{EP}/{i}.csv')]
    for k in range(0, len(need), 100):
        b = need[k:k + 100]
        for t in range(4):
            try:
                r = requests.get(URL, params=dict(RETRIEVAL_TYPE='EPOCH_ASTROMETRY', ID=','.join(map(str, b)), RELEASE='Gaia DR4', FORMAT='csv',
                                                  DATA_STRUCTURE='DATAMODEL_STANDARD', VALID_DATA='false'), timeout=600)
                z = zipfile.ZipFile(io.BytesIO(r.content))
                for n in z.namelist():
                    sid = n.split('_')[-1].replace('.csv', '')
                    open(f'{EP}/{sid}.csv', 'wb').write(z.read(n))
                break
            except Exception as e:
                print('retry', k, e, flush=True); time.sleep(10)
        print('downloaded', k + len(b), '/', len(need), flush=True)

def m1_guess(r):
    MG, c = r.MG, r.bp_rp
    giant = (MG < 3.0) & (c > 0.8)
    if giant: return 2.5
    mv = np.array([-1, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 7, 9, 11, 13]); ms = np.array([5, 2.8, 2.1, 1.6, 1.3, 1.07, 0.9, 0.7, 0.5, 0.3, 0.15])
    return float(np.clip(np.interp(MG, mv, ms), 0.15, 5))  # luminosity-based mass: overluminous -> heavier (conservative)

def one(row):
    r = pd.Series(row); f = f'{EP}/{int(r.source_id)}.csv'
    out = dict(source_id=int(r.source_id), G=r.phot_g_mean_mag, plx=r.parallax, M1=m1_guess(r))
    try:
        ep = load(f)
        if len(ep) < 15:
            out['status'] = 'few transits'; return out
        hip = None
        if np.isfinite(r.get('hip_HIP', np.nan)) and r.get('hip_Sn', np.nan) in (1, 5, 7, 9):
            dec0 = ep.dec0.iloc[0]; ra0 = ep.ra0.iloc[0]
            hip = dict(pa=(r.hip_RArad - ra0) * np.cos(np.radians(dec0)) * 3.6e6, pd=(r.hip_DErad - dec0) * 3.6e6, pma=r.hip_pmRA, pmd=r.hip_pmDE,
                       epa=np.hypot(r.hip_e_RArad, 0.6), epd=np.hypot(r.hip_e_DErad, 0.6), epma=np.hypot(r.hip_e_pmRA, 0.25), epmd=np.hypot(r.hip_e_pmDE, 0.25))
            out['HIP'] = int(r.hip_HIP)
        elif np.isfinite(r.get('hip_HIP', np.nan)):
            out['HIP'] = int(r.hip_HIP); out['hip_skipped'] = f'Sn={r.hip_Sn}'
        s2 = n = None
        if np.isfinite(r.get('rv_nb_transits', np.nan)) and r.rv_nb_transits >= 6 and np.isfinite(r.radial_velocity_error):
            n = int(r.rv_nb_transits); s2 = r.radial_velocity_error**2 * 2 * n / np.pi
        st = Star(ep, r.parallax, out['M1'], hip=hip, rv_s2=s2, rv_n=n)
        res = profile(st)
        out.update({k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in res.items()}); out['n_tr'] = len(ep); out['status'] = 'ok'
    except Exception as e:
        out['status'] = 'error: ' + str(e)[:100]
    return out

def order(s):
    s = s.copy(); s['_hip'] = s.get('hip_HIP', pd.Series(np.nan, index=s.index)).notna()
    return s.sort_values(['_hip', 'phot_g_mean_mag'], ascending=[False, True])

if __name__ == '__main__' and sys.argv[1] == 'download':
    ids = []
    for p in sys.argv[2:]:
        ids += list(order(pd.read_parquet(p)).source_id)
    download_all(ids); sys.exit()

if __name__ == '__main__' and sys.argv[1] == 'fit':
    samp, outp, nproc = sys.argv[2], sys.argv[3], int(sys.argv[4])
    s = order(pd.read_parquet(samp))
    while True:
        done = {json.loads(l)['source_id'] for l in open(outp)} if os.path.exists(outp) else set()
        todo = s[~s.source_id.isin(done)]
        ready = todo[[os.path.exists(f'{EP}/{i}.csv') for i in todo.source_id]]
        failed = todo[[os.path.exists(f'{EP}/{i}.failed') for i in todo.source_id]]
        for i in failed.source_id:
            with open(outp, 'a') as fo: fo.write(json.dumps(dict(source_id=int(i), status='no epoch data')) + '\n')
        if len(ready) == 0:
            if len(todo) - len(failed) == 0: break
            time.sleep(60); continue
        with Pool(nproc) as pool:
            for res in pool.imap_unordered(one, [r.to_dict() for _, r in ready.iterrows()]):
                with open(outp, 'a') as fo: fo.write(json.dumps(res) + '\n')
        print('fitted batch', len(ready), 'remaining', len(todo) - len(ready), flush=True)
    sys.exit()

if __name__ == '__main__':
    samp, outp, nproc = sys.argv[1], sys.argv[2], int(sys.argv[3])
    s = pd.read_parquet(samp)
    done = set()
    if os.path.exists(outp):
        done = {json.loads(l)['source_id'] for l in open(outp)}
    s = s[~s.source_id.isin(done)].sort_values('phot_g_mean_mag')
    print('to do', len(s), flush=True)
    ids = list(s.source_id)
    for k in range(0, len(ids), 300):
        chunk = s.iloc[k:k + 300]
        download(list(chunk.source_id))
        with Pool(nproc) as pool:
            for res in pool.imap_unordered(one, [r._asdict() if hasattr(r, '_asdict') else r.to_dict() for _, r in chunk.iterrows()]):
                with open(outp, 'a') as fo: fo.write(json.dumps(res) + '\n')
        print('fitted', k + len(chunk), flush=True)
