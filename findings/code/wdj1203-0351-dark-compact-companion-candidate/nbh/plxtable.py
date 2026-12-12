"""Parallax of each joint Gaia + PS1 + ZTF mass-profile solution (the M2 - parallax correlation), with its formal error
(scaled by sqrt(s)); and the ZTF chi2 of the best no-companion Gaia + PS1 fit, for comparison with the orbit solutions."""
import json, numpy as np
from nbh.jointztf import JointZ
from nbh.jointps1 import Joint
from nbh.gapfit import orbit_sky
from nbh.ps1test import plx_factors
from nbh.orbitfit import TREF
D = './data'; out = {}
for tag, offs, nlin in (('off', True, 7), ('nooff', False, 5)):
    J = JointZ(3600784101453881088, 11.0, 0.6, f'{D}/raw/wd3600/det_corr.csv', sG=2.16, floor=8, offsets=offs, ztf=f'{D}/raw/wd3600/ztf/target_ztf_corrected.csv')
    o = json.load(open(f'{D}/jointztf_3600784101453881088_{tag}.json')); N = o['N']
    cmin = min(v['chi2'] for k, v in o.items() if k not in ('nocomp', 'N')); s = max(1, cmin / (N - nlin - 6))
    C = np.linalg.inv(J.A.T @ J.A); eplx = float(np.sqrt(C[2, 2] * s)); rows = {}
    for m, v in o.items():
        if m in ('nocomp', 'N'): continue
        th = np.array(v['theta']); M2 = float(m); st = J.st; lp, sc, ss, Om, ci, ph = th
        P = 10**lp; e = min(sc * sc + ss * ss, .97); om = np.arctan2(ss, sc); inc = np.arccos(ci); tp = ph * P
        a = st.plx * (P * P * (st.M1 + M2))**(1 / 3) * M2 / (st.M1 + M2)
        oa, od, _ = orbit_sky(st.t, P, e, om, Om, inc, tp, a); pa, pd_, _ = orbit_sky(J.tp_, P, e, om, Om, inc, tp, a); qa, qd, _ = orbit_sky(J.zt, P, e, om, Om, inc, tp, a)
        y = np.concatenate([(st.ep.w.values - (st.sn * oa + st.cs * od)) / (st.sig * np.sqrt(J.sG)), (J.xa - pa) / J.ea, (J.xd - pd_) / J.ed, (J.zx - qa) / J.zea, (J.zy - qd) / J.zed])
        p, *_ = np.linalg.lstsq(J.A, y, rcond=None)
        rows[m] = dict(plx=float(p[2]), A=float((0.6 + M2)**(1 / 3) * M2 / (0.6 + M2)), P=P, e=e)
    # ZTF chi2 of the no-companion Gaia+PS1 fit (orbit-free, linear only), predicted into ZTF
    J2 = Joint(3600784101453881088, 11.0, 0.6, f'{D}/raw/wd3600/det_corr.csv', sG=2.16, floor=8, offsets=offs)
    y2 = np.concatenate([st.ep.w.values / (st.sig * np.sqrt(J2.sG)), J2.xa / J2.ea, J2.xd / J2.ed]); p2, *_ = np.linalg.lstsq(J2.A, y2, rcond=None)
    za, zd = plx_factors(J.zt * 365.25 + 55197.0, st.ep.ra0.iloc[0], st.ep.dec0.iloc[0])
    ma = p2[0] + p2[2] * za + p2[3] * (J.zt - TREF); md = p2[1] + p2[2] * zd + p2[4] * (J.zt - TREF)
    zchi = float(np.sum(((J.zx - ma) / (J.zea / 1.6))**2 + ((J.zy - md) / (J.zed / 1.6))**2))
    zchio = float(np.sum(((J.zx - ma - np.median(J.zx - ma)) / (J.zea / 1.6))**2 + ((J.zy - md - np.median(J.zy - md)) / (J.zed / 1.6))**2))
    out[tag] = dict(s=s, eplx=eplx, rows=rows, ztf_nocomp_chi2=zchi, ztf_nocomp_chi2_freeoff=zchio)
    print(tag, 'eplx', round(eplx, 3), 'ZTF no-companion chi2', round(zchi, 1), '(free ZTF offset', round(zchio, 1), ')')
    for m, r in rows.items(): print('  M2', m, 'plx %.2f' % r['plx'], 'P %.1f e %.2f' % (r['P'], r['e']))
json.dump(out, open(f'{D}/plxtable_3600784101453881088.json', 'w'), indent=1)
