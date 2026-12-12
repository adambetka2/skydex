"""Out-of-sample test of Gaia DR4 epoch-astrometry orbit solutions against Pan-STARRS1 DR2 single-epoch
detections (2010-2014; MAST). For each fixed companion mass, refine orbits to the Gaia data from many seeds,
keep solutions within dchi2/s < 4 of the Gaia minimum, predict PS1-epoch positions (barycentric motion +
parallax + photocentre orbit), and report the best PS1 chi2 (PS1 errors with a 10 mas floor)."""
import sys, json, numpy as np, pandas as pd
from scipy.optimize import least_squares
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from nbh.epochast import load
from nbh.gapfit import Star, grid, chi2_fixed_mass, orbit_sky
from nbh.orbitfit import TREF

def gaia_lin(theta, st, M2):
    lp, sc, ss, Om, ci, ph = theta
    P = 10**lp; e = min(sc * sc + ss * ss, 0.97); om = np.arctan2(ss, sc); inc = np.arccos(np.clip(ci, -1, 1)); tp = ph * P
    a = st.plx * (P * P * (st.M1 + M2))**(1 / 3) * M2 / (st.M1 + M2)
    oa, od, _ = orbit_sky(st.t, P, e, om, Om, inc, tp, a)
    A = np.vstack([st.sn, st.cs, st.ep.pf.values, st.sn * st.dt, st.cs * st.dt]).T
    p, *_ = np.linalg.lstsq(A / st.sig[:, None], (st.ep.w.values - (st.sn * oa + st.cs * od)) / st.sig, rcond=None)
    return p, (P, e, om, Om, inc, tp, a)

def predict(theta, st, M2, t, fa, fd):
    p, orb = gaia_lin(theta, st, M2)
    oa, od, _ = orbit_sky(t, *orb)
    return p[0] + p[3] * (t - TREF) + p[2] * fa + oa, p[1] + p[4] * (t - TREF) + p[2] * fd + od

def plx_factors(mjd, ra, dec):
    E = get_body_barycentric('earth', Time(mjd, format='mjd', scale='tdb'))
    X, Y, Z = E.x.to('AU').value, E.y.to('AU').value, E.z.to('AU').value
    a, d = np.radians(ra), np.radians(dec)
    return X * np.sin(a) - Y * np.cos(a), X * np.cos(a) * np.sin(d) + Y * np.sin(a) * np.sin(d) - Z * np.cos(d)

def run(sid, plx, M1, det_csv, masses, Pmin=0.5, Pmax=100, floor=10.0):
    ep = load(f'./data/epoch/ast/{sid}.csv'); st = Star(ep, plx, M1)
    ra0, dec0 = ep.ra0.iloc[0], ep.dec0.iloc[0]
    d = pd.read_csv(det_csv); d = d[(d.psfQfPerfect > 0.9) & (d.raErr > 0)]
    t = (d.obsTime.values - 55197.0) / 365.25
    xa = (d.ra.values - ra0) * np.cos(np.radians(dec0)) * 3.6e6; xd = (d.dec.values - dec0) * 3.6e6
    ea = np.hypot(d.raErr.values * 1e3, floor); ed = np.hypot(d.decErr.values * 1e3, floor)
    fa, fd = plx_factors(d.obsTime.values, ra0, dec0)
    Ps = 10**np.linspace(np.log10(Pmin), np.log10(Pmax), 50); es = np.array([0, .2, .4, .6, .75, .85, .9, .95])
    g = grid(st, Ps, es)
    sols = {}
    for M2 in masses:
        near = g[np.abs(np.log(g[:, 6] / M2)) < 0.7]
        seeds = list(g[np.argsort(g[:, 3])[:10]]) + (list(near[np.argsort(near[:, 3])[:30]]) if len(near) else [])
        for r in seeds:
            P, e, tp, om, Om, incd = r[0], r[1], r[2], r[7], r[8], r[5]
            x0 = [np.log10(P), np.sqrt(e) * np.cos(om), np.sqrt(e) * np.sin(om), Om, np.cos(np.radians(incd)), (tp / P) % 1]
            try:
                f = least_squares(chi2_fixed_mass, x0, args=(st, M2), bounds=([np.log10(Pmin), -.985, -.985, -10, -1, -5], [np.log10(Pmax), .985, .985, 20, 1, 6]), max_nfev=400)
            except Exception:
                continue
            pa, pd_ = predict(f.x, st, M2, t, fa, fd)
            ra_, rd_ = (xa - pa) / ea, (xd - pd_) / ed
            sols.setdefault(M2, []).append(dict(cg=float(np.sum(f.fun**2)), cps=float(np.sum(ra_**2 + rd_**2)), P=float(10**f.x[0]),
                                                e=float(min(f.x[1]**2 + f.x[2]**2, .97)), mean_ra=float(np.mean(xa - pa)), mean_de=float(np.mean(xd - pd_))))
    cmin = min(s['cg'] for v in sols.values() for s in v); dof = len(ep) - 12; sc = max(1, cmin / dof)
    out = []
    for M2, v in sols.items():
        ok = [s for s in v if (s['cg'] - cmin) / sc < 4]
        best_g = min(v, key=lambda s: s['cg'])
        best_ps = min(ok, key=lambda s: s['cps']) if ok else None
        joint = min(v, key=lambda s: (s['cg'] - cmin) / sc + s['cps'])
        out.append(dict(M2=M2, dG=(best_g['cg'] - cmin) / sc, gaia_best_ps1chi2=best_g['cps'], best_ps1chi2_within4=best_ps['cps'] if best_ps else None,
                        P_ps=best_ps['P'] if best_ps else None, joint=(joint['cg'] - cmin) / sc + joint['cps'], joint_P=joint['P'], joint_dG=(joint['cg'] - cmin) / sc,
                        n_ps1=2 * len(d)))
        print(json.dumps(out[-1]), flush=True)
    return out

if __name__ == '__main__':
    sid, plx, M1, det = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
    out = run(sid, plx, M1, det, [0.5, 0.7, 1.0, 1.4, 2.0, 3.0, 5.0, 10.0])
    json.dump(out, open(f'./data/ps1test_{sid}.json', 'w'), indent=1)
