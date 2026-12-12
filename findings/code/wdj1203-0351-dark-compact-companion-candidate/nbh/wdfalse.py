"""False-alarm test for the WD 3600784101453881088 detection: run the same Gaia-only fixed-mass orbit profile
(M1 = 0.6) on control white dwarfs and count how often it 'finds' a companion >= 0.5 Msun
(D_orbit >= 9 against no companion AND D(M2 = 0.4) >= 9, D = dchi2 / max(1, chi2min/dof))."""
import sys, os, json, numpy as np, pandas as pd
from multiprocessing import Pool
from nbh.epochast import load
from nbh.gapfit import Star, grid, refine, chi2_fixed_mass
from nbh.gaprun import fetch_one, EP
OUT = os.environ.get('WDFALSE_OUT', './data/wd_false.jsonl')

def one(row):
    sid, plx = int(row[0]), float(row[1])
    try:
        fetch_one(sid)
        ep = load(f'{EP}/{sid}.csv'); st = Star(ep, plx, 0.6)
        g = grid(st, 10**np.linspace(np.log10(0.5), 2, 40), np.array([0, .2, .4, .6, .75, .85, .9, .95]))
        res = {}
        for M2 in [1e-4, 0.4, 1.0, 3.0, 10.0]:
            near = g[np.abs(np.log(g[:, 6] / max(M2, 0.05))) < 0.5]
            seeds = list(g[np.argsort(g[:, 3])[:6]]) + (list(near[np.argsort(near[:, 3])[:6]]) if len(near) else [])
            res[M2] = float(refine(st, [(r[0], r[1], r[2], r[7], r[8], r[5]) for r in seeds], M2=M2, Pmax=100))
        dof = len(ep) - 12; cmin = min(min(res.values()), float(g[:, 3].min()))
        s = max(1.0, cmin / dof)
        o = dict(source_id=sid, plx=plx, n=len(ep), dof=dof, chi2=res and {str(k): v for k, v in res.items()}, chi2min=cmin, s=s,
                 D_orbit=(res[1e-4] - cmin) / s, D04=(res[0.4] - cmin) / s, D3=(res[3.0] - cmin) / s)
        o['finds'] = bool(o['D_orbit'] >= 9 and o['D04'] >= 9)
    except Exception as e:
        o = dict(source_id=sid, error=str(e)[:200])
    return o

if __name__ == '__main__':
    c = pd.read_parquet(sys.argv[1]); nproc = int(sys.argv[2]); lim = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9
    fixplx = float(sys.argv[4]) if len(sys.argv) > 4 else None
    done = set()
    if os.path.exists(OUT): done = {json.loads(l)['source_id'] for l in open(OUT)}
    todo = [(r.source_id, fixplx or r.parallax) for r in c.itertuples() if r.source_id not in done][:lim]
    with Pool(nproc) as p, open(OUT, 'a') as f:
        for o in p.imap_unordered(one, todo):
            f.write(json.dumps(o) + '\n'); f.flush(); print(json.dumps({k: (round(v, 1) if isinstance(v, float) else v) for k, v in o.items() if k != 'chi2'}), flush=True)
