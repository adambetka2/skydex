"""Joint Gaia DR4 epoch astrometry + Pan-STARRS1 DR2 detections orbit fit at fixed companion mass (mass profile).
Linear parameters (position, parallax, proper motion) shared; free PS1-Gaia frame offset (2 params, conservative).
Gaia AL errors scaled by sqrt(sG) (Gaia-only chi2/dof), PS1 errors = hypot(quoted, floor)."""
import sys, json, numpy as np, pandas as pd
from scipy.optimize import least_squares
from nbh.epochast import load
from nbh.gapfit import Star, grid, orbit_sky
from nbh.orbitfit import TREF
from nbh.ps1test import plx_factors

class Joint:
    def __init__(self, sid, plx, M1, det_csv, sG=1.0, floor=30.0, offsets=True, extra=None):
        ep = load(f'./data/epoch/ast/{sid}.csv'); self.st = Star(ep, plx, M1)
        self.sG = sG; ra0, dec0 = ep.ra0.iloc[0], ep.dec0.iloc[0]
        d = pd.read_csv(det_csv); d = d[(d.psfQfPerfect > 0.9) & (d.raErr > 0)]
        self.tp_ = (d.obsTime.values - 55197.0) / 365.25
        self.xa = (d.ra.values - ra0) * np.cos(np.radians(dec0)) * 3.6e6; self.xd = (d.dec.values - dec0) * 3.6e6
        self.ea = np.hypot(d.raErr.values * 1e3, floor); self.ed = np.hypot(d.decErr.values * 1e3, floor)
        self.fa, self.fd = plx_factors(d.obsTime.values, ra0, dec0); self.offsets = offsets
        st = self.st; n = len(self.tp_); dt = self.tp_ - TREF
        G = np.vstack([st.sn, st.cs, st.ep.pf.values, st.sn * st.dt, st.cs * st.dt]).T / (st.sig * np.sqrt(sG))[:, None]
        Ra = np.vstack([np.ones(n), np.zeros(n), self.fa, dt, np.zeros(n)]).T / self.ea[:, None]
        Rd = np.vstack([np.zeros(n), np.ones(n), self.fd, np.zeros(n), dt]).T / self.ed[:, None]
        if offsets:
            G = np.hstack([G, np.zeros((len(G), 2))]); Ra = np.hstack([Ra, (1 / self.ea)[:, None], np.zeros((n, 1))]); Rd = np.hstack([Rd, np.zeros((n, 1)), (1 / self.ed)[:, None]])
        self.A = np.vstack([G, Ra, Rd]); self.nG = len(st.t); self.n = n

    def resid(self, theta, M2):
        st = self.st; lp, sc, ss, Om, ci, ph = theta
        P = 10**lp; e = min(sc * sc + ss * ss, 0.97); om = np.arctan2(ss, sc); inc = np.arccos(np.clip(ci, -1, 1)); tp = ph * P
        a = st.plx * (P * P * (st.M1 + M2))**(1 / 3) * M2 / (st.M1 + M2)
        oa, od, _ = orbit_sky(st.t, P, e, om, Om, inc, tp, a)
        pa, pd_, _ = orbit_sky(self.tp_, P, e, om, Om, inc, tp, a)
        b = np.concatenate([(st.ep.w.values - (st.sn * oa + st.cs * od)) / (st.sig * np.sqrt(self.sG)), (self.xa - pa) / self.ea, (self.xd - pd_) / self.ed])
        p, *_ = np.linalg.lstsq(self.A, b, rcond=None)
        return b - self.A @ p

    def parts(self, theta, M2):
        r = self.resid(theta, M2); return np.sum(r[:self.nG]**2), np.sum(r[self.nG:]**2)

def profile(J, masses, Pmin=0.5, Pmax=100, nseed=40, rng=np.random.default_rng(1)):
    g = grid(J.st, 10**np.linspace(np.log10(Pmin), np.log10(Pmax), 50), np.array([0, .2, .4, .6, .75, .85, .9, .95]))
    out = {}
    for M2 in masses:
        seeds = list(g[np.argsort(g[:, 3])[:nseed // 2]])
        near = g[np.abs(np.log(g[:, 6] / M2)) < 0.7]; seeds += list(near[np.argsort(near[:, 3])[:nseed // 2]]) if len(near) else []
        best = (np.inf, None)
        x0s = [[np.log10(r[0]), np.sqrt(r[1]) * np.cos(r[7]), np.sqrt(r[1]) * np.sin(r[7]), r[8], np.cos(np.radians(r[5])), (r[2] / r[0]) % 1] for r in seeds]
        x0s += [[rng.uniform(np.log10(Pmin), np.log10(Pmax)), rng.uniform(-.9, .9), rng.uniform(-.9, .9), rng.uniform(0, 2 * np.pi), rng.uniform(-1, 1), rng.uniform(0, 1)] for _ in range(nseed)]
        for x0 in x0s:
            try:
                f = least_squares(J.resid, x0, args=(M2,), bounds=([np.log10(Pmin), -.985, -.985, -10, -1, -5], [np.log10(Pmax), .985, .985, 20, 1, 6]), max_nfev=400)
            except Exception:
                continue
            c = np.sum(f.fun**2)
            if c < best[0]:
                best = (c, f.x)
        cg, cp = J.parts(best[1], M2)
        out[M2] = dict(chi2=best[0], chi2_gaia=cg, chi2_ps1=cp, P=10**best[1][0], e=min(best[1][1]**2 + best[1][2]**2, .97), cosi=best[1][4], theta=list(best[1]))
        print(M2, json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in out[M2].items() if k != 'theta'}), flush=True)
    return out

if __name__ == '__main__':
    sid, plx, M1, det, sG, floor = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], float(sys.argv[5]), float(sys.argv[6])
    offs = (sys.argv[7] != 'nooff') if len(sys.argv) > 7 else True; tag = sys.argv[8] if len(sys.argv) > 8 else ''
    J = Joint(sid, plx, M1, det, sG=sG, floor=floor, offsets=offs)
    out = profile(J, [0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 2.0, 3.0, 5.0, 10.0, 20.0])
    json.dump({str(k): v for k, v in out.items()}, open(f'./data/joint_{sid}_f{int(floor)}{tag}.json', 'w'), indent=1, default=float)
