"""Grid over (P, e, tp) with linear Thiele-Innes solves: astrometry (DR4 epoch AL + Hipparcos line + cluster pm prior)
gives A,B,F,G and barycentre; the Campbell elements they imply give C,H (two choices of sign), whose RV chi2 is added
(gamma free). Dark companion: photocentre = primary. Output per grid point: chi2, a (mas), P, e, inc."""
import numpy as np
from nbh.orbitfit import kepler, HIP_T, HIP_TREF, TREF, K

def XY(t, P, e, tp):
    E = kepler(np.mod(2 * np.pi * (t - tp) / P, 2 * np.pi), e)
    X, Y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
    Ed = 2 * np.pi / P / (1 - e * np.cos(E))
    return X, Y, -np.sin(E) * Ed, np.sqrt(1 - e * e) * np.cos(E) * Ed

def campbell(A, B, F, G):
    u = (A * A + B * B + F * F + G * G) / 2; v = A * G - B * F
    a = np.sqrt(u + np.sqrt(max((u + v) * (u - v), 0)))
    wpO = np.arctan2(B - F, A + G); wmO = np.arctan2(-B - F, A - G)
    w, O = (wpO + wmO) / 2, (wpO - wmO) / 2
    ci = v / a**2
    return a, w, O, np.arccos(np.clip(ci, -1, 1))

def run(d, Ps, es, nph=48, plx=21.6):
    ep = d.ep; sn, cs = np.sin(ep.psi.values), np.cos(ep.psi.values); dt = ep.t.values - TREF
    W = 1 / d.s_ast
    out = []
    for P in Ps:
        for e in es:
            for ph in np.arange(nph) / nph:
                tp = ph * P
                X, Y, _, _ = XY(ep.t.values, P, e, tp)
                # unknowns: da, dd, plx, mua, mud, A, B, F, G ; dRA* = B X + G Y ; dDec = A X + F Y
                Aa = np.vstack([sn, cs, ep.pf.values, sn * dt, cs * dt, cs * X, sn * X, cs * Y, sn * Y]).T
                rows, rhs, wt = [Aa], [ep.w.values], [W]
                h = d.hip
                hX, hY, _, _ = XY(HIP_T, P, e, tp)
                L = np.vstack([np.ones_like(HIP_T), HIP_T - HIP_TREF]).T; Lp = np.linalg.pinv(L)
                cX, cY = Lp @ hX, Lp @ hY  # [pos, pm] of the fitted line for unit X and Y
                dtH = HIP_TREF - TREF
                rows.append(np.array([[1, 0, 0, dtH, 0, 0, cX[0], 0, cY[0]],  # dRA*: B*X + G*Y -> cols B(6), G(8)
                                      [0, 1, 0, 0, dtH, cX[0], 0, cY[0], 0],
                                      [0, 0, 0, 1, 0, 0, cX[1], 0, cY[1]],
                                      [0, 0, 0, 0, 1, cX[1], 0, cY[1], 0]], float))
                rhs.append(np.array([h['pa'], h['pd'], h['pma'], h['pmd']])); wt.append(1 / np.array([h['epa'], h['epd'], h['epma'], h['epmd']]))
                if 'plx' in h:
                    rows.append(np.eye(9)[[2]]); rhs.append([h['plx']]); wt.append([1 / h['eplx']])
                if d.cluster:
                    c = d.cluster
                    r = np.zeros((2, 9)); r[0, 2], r[0, 3], r[1, 2], r[1, 4] = -c['ua'], 1, -c['ud'], 1
                    rows.append(r); rhs.append([0, 0]); wt.append([1 / c['epm']] * 2)
                Am = np.vstack(rows); b = np.concatenate([np.atleast_1d(x) for x in rhs]); w = np.concatenate([np.atleast_1d(x) for x in wt])
                p, *_ = np.linalg.lstsq(Am * w[:, None], b * w, rcond=None)
                chi_a = np.sum(((b - Am @ p) * w)**2)
                A_, B_, F_, G_ = p[5], p[6], p[7], p[8]
                a, om, Om, inc = campbell(A_, B_, F_, G_)
                chi_r = 0.0
                if d.rv is not None:
                    _, _, Xd, Yd = XY(d.rv_t, P, e, tp)
                    best = np.inf
                    for sgn in (1, -1):
                        C, H = sgn * a * np.sin(om) * np.sin(inc), sgn * a * np.cos(om) * np.sin(inc)
                        model = K * (C * Xd + H * Yd) / plx
                        r = d.rv - model; wr = 1 / d.rv_err
                        g = np.sum(r * wr**2) / np.sum(wr**2)
                        best = min(best, np.sum(((r - g) * wr)**2))
                    chi_r = best
                out.append((P, e, tp, chi_a, chi_r, a, np.degrees(inc), p[2]))
    return np.array(out)
