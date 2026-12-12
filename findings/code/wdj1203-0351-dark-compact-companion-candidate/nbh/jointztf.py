"""Joint Gaia DR4 + PS1 (free frame offset) + ZTF (frame fixed by per-exposure Gaia field-star calibration) mass profile
for WD 3600784101453881088. ZTF errors are the empirical per-filter scatter times sZ (default 1.6, from chi2/N)."""
import sys, json, numpy as np, pandas as pd
from nbh.jointps1 import Joint, profile
from nbh.gapfit import orbit_sky
from nbh.ps1test import plx_factors
from nbh.orbitfit import TREF
D = './data'

class JointZ(Joint):
    def __init__(self, *a, ztf=None, sZ=1.6, **k):
        super().__init__(*a, **k)
        T = pd.read_csv(ztf); st = self.st; ra_g, de_g = st.ep.ra0.iloc[0], st.ep.dec0.iloc[0]
        cd = np.cos(np.radians(-3.8640))
        self.zx = T.xa.values + (180.8631 - ra_g) * cd * 3.6e6; self.zy = T.xd.values + (-3.8640 - de_g) * 3.6e6
        self.zt = (T.mjd.values - 55197.0) / 365.25; za, zd = plx_factors(T.mjd.values, ra_g, de_g)
        self.zea = T.ea.values * sZ; self.zed = T.ed.values * sZ; m = len(T); dt = self.zt - TREF; k_ = self.A.shape[1]
        Za = np.zeros((m, k_)); Zd = np.zeros((m, k_))
        Za[:, 0] = 1; Za[:, 2] = za; Za[:, 3] = dt; Zd[:, 1] = 1; Zd[:, 2] = zd; Zd[:, 4] = dt
        self.A = np.vstack([self.A, Za / self.zea[:, None], Zd / self.zed[:, None]])

    def resid(self, theta, M2):
        st = self.st; lp, sc, ss, Om, ci, ph = theta
        P = 10**lp; e = min(sc * sc + ss * ss, 0.97); om = np.arctan2(ss, sc); inc = np.arccos(np.clip(ci, -1, 1)); tp = ph * P
        a = st.plx * (P * P * (st.M1 + M2))**(1 / 3) * M2 / (st.M1 + M2)
        oa, od, _ = orbit_sky(st.t, P, e, om, Om, inc, tp, a); pa, pd_, _ = orbit_sky(self.tp_, P, e, om, Om, inc, tp, a)
        qa, qd, _ = orbit_sky(self.zt, P, e, om, Om, inc, tp, a)
        b = np.concatenate([(st.ep.w.values - (st.sn * oa + st.cs * od)) / (st.sig * np.sqrt(self.sG)), (self.xa - pa) / self.ea, (self.xd - pd_) / self.ed,
                            (self.zx - qa) / self.zea, (self.zy - qd) / self.zed])
        p, *_ = np.linalg.lstsq(self.A, b, rcond=None)
        return b - self.A @ p

    def parts(self, theta, M2):
        r = self.resid(theta, M2); n1 = self.nG; n2 = n1 + 2 * self.n
        return np.sum(r[:n1]**2), np.sum(r[n1:]**2)

    def parts3(self, theta, M2):
        r = self.resid(theta, M2); n1 = self.nG; n2 = n1 + 2 * self.n
        return np.sum(r[:n1]**2), np.sum(r[n1:n2]**2), np.sum(r[n2:]**2)

if __name__ == '__main__':
    offs = sys.argv[1] != 'nooff'; tag = sys.argv[1]
    J = JointZ(3600784101453881088, 11.0, 0.6, f'{D}/raw/wd3600/det_corr.csv', sG=2.16, floor=8, offsets=offs, ztf=f'{D}/raw/wd3600/ztf/target_ztf_corrected.csv')
    r0 = J.resid([0.5, 0, 0, 0, 0, 0], 1e-9); print('no companion chi2', round(float(np.sum(r0**2)), 1), 'N', len(r0), 'nlin', J.A.shape[1], flush=True)
    out = profile(J, [0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 2.0, 3.0, 5.0, 10.0, 20.0])
    for m, v in out.items():
        v['parts'] = [float(x) for x in J.parts3(np.array(v['theta']), m)]
    out['nocomp'] = float(np.sum(r0**2)); out['N'] = len(r0)
    json.dump({str(k): v for k, v in out.items()}, open(f'{D}/jointztf_3600784101453881088_{tag}.json', 'w'), indent=1, default=float)
