"""Period profile for WD 3600784101453881088: at each fixed P, minimise the joint Gaia + PS1 + ZTF chi2 over
companion mass (dark, M1 = 0.6 in the amplitude; masses re-mapped later), e, omega, Omega, i, phase and the linear terms."""
import sys, json, numpy as np
from scipy.optimize import least_squares
from nbh.jointztf import JointZ
D = './data'
tag = sys.argv[1]
J = JointZ(3600784101453881088, 11.0, 0.6, f'{D}/raw/wd3600/det_corr.csv', sG=2.16, floor=8, offsets=(tag != 'nooff'), ztf=f'{D}/raw/wd3600/ztf/target_ztf_corrected.csv')
rng = np.random.default_rng(7); out = {}
for P in [5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 16, 18, 20, 25, 30, 40, 60, 100, 200]:
    f = lambda x: J.resid([np.log10(P), x[1], x[2], x[3], x[4], x[5]], 10**x[0])
    best = (np.inf, None)
    for k in range(60):
        x0 = [rng.uniform(-0.4, 1.5), rng.uniform(-.9, .9), rng.uniform(-.9, .9), rng.uniform(0, 2 * np.pi), rng.uniform(-1, 1), rng.uniform(0, 1)]
        try:
            r = least_squares(f, x0, bounds=([-0.7, -.985, -.985, -10, -1, -5], [2.0, .985, .985, 20, 1, 6]), max_nfev=400)
        except Exception:
            continue
        c = float(np.sum(r.fun**2))
        if c < best[0]: best = (c, r.x)
    x = best[1]; out[P] = dict(chi2=best[0], M2=float(10**x[0]), e=float(min(x[1]**2 + x[2]**2, .97)), theta=[float(v) for v in x])
    print(P, json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in out[P].items() if k != 'theta'}), flush=True)
json.dump({str(k): v for k, v in out.items()}, open(f'{D}/pprofile_3600784101453881088_{tag}.json', 'w'), indent=1)
