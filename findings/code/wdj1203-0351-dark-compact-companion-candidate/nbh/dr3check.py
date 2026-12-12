"""Does the fitted orbit reproduce Gaia DR3's single-star astrometry of WD 3600784101453881088?
DR3 (2014.57-2017.40) gave pm (-92.00, +2.34) mas/yr and plx 9.93 with RUWE 1.03; DR4 5-p gives (-105.36, -1.11) and 12.01.
Fit a 5-parameter model to each orbit solution's predicted along-scan positions over the DR3 and DR4 windows."""
import json, numpy as np
from nbh.jointztf import JointZ
from nbh.gapfit import orbit_sky
D = './data'
for tag, offs in (('off', True), ('nooff', False)):
    J = JointZ(3600784101453881088, 11.0, 0.6, f'{D}/raw/wd3600/det_corr.csv', sG=2.16, floor=8, offsets=offs, ztf=f'{D}/raw/wd3600/ztf/target_ztf_corrected.csv')
    o = json.load(open(f'{D}/jointztf_3600784101453881088_{tag}.json')); st = J.st
    for m in ['0.8', '1.0', '1.2', '1.4', '3.0', '10.0']:
        th = np.array(o[m]['theta']); M2 = float(m); lp, sc, ss, Om, ci, ph = th
        P = 10**lp; e = min(sc * sc + ss * ss, .97); om = np.arctan2(ss, sc); inc = np.arccos(ci); tp = ph * P
        a = st.plx * (P * P * (st.M1 + M2))**(1 / 3) * M2 / (st.M1 + M2)
        y = np.concatenate([(st.ep.w.values - (st.sn * orbit_sky(st.t, P, e, om, Om, inc, tp, a)[0] + st.cs * orbit_sky(st.t, P, e, om, Om, inc, tp, a)[1])) / (st.sig * np.sqrt(J.sG)),
                            (J.xa - orbit_sky(J.tp_, P, e, om, Om, inc, tp, a)[0]) / J.ea, (J.xd - orbit_sky(J.tp_, P, e, om, Om, inc, tp, a)[1]) / J.ed,
                            (J.zx - orbit_sky(J.zt, P, e, om, Om, inc, tp, a)[0]) / J.zea, (J.zy - orbit_sky(J.zt, P, e, om, Om, inc, tp, a)[1]) / J.zed])
        p, *_ = np.linalg.lstsq(J.A, y, rcond=None)
        oa, od, _ = orbit_sky(st.t, P, e, om, Om, inc, tp, a)
        w = st.sn * (p[0] + p[3] * st.dt + oa) + st.cs * (p[1] + p[4] * st.dt + od) + st.ep.pf.values * p[2]
        out = []
        for name, msk in (('DR3', st.t <= 7.40), ('DR4', np.ones(len(st.t), bool))):
            X = np.vstack([st.sn, st.cs, st.ep.pf.values, st.sn * st.dt, st.cs * st.dt]).T[msk]
            q, *_ = np.linalg.lstsq(X, w[msk], rcond=None); out.append(f'{name}: pm ({q[3]:.1f}, {q[4]:.1f}) plx {q[2]:.2f} [n {msk.sum()}]')
        print(tag, m, f'P {P:.1f} e {e:.2f}', ' | '.join(out))
print('observed DR3: pm (-92.0 +- 0.4, +2.3 +- 0.2) plx 9.93 +- 0.35 ; DR4 5-p: pm (-105.4, -1.1) plx 12.01 +- 0.62')
