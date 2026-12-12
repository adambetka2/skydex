"""Dark-companion mass profile for one star from Gaia DR4 epoch astrometry, optional Hipparcos (2007) 5-parameter
solution and the DR4 RV epoch scatter. Census-style rule (Mathur 2026): D(M2>=3) = dchi2 / s, s = max(1, chi2min/dof);
excluded if D >= 9 over all periods searched.
RV scatter term: sample variance s2 of N RVS epochs (s2 = rv_err^2 * 2N/pi) vs model variance Vm at the astrometric
transit times; penalty (N-1)(Vm/s2 - 1 - ln(Vm/s2)) only when Vm > s2 (noise floor taken as zero: conservative)."""
import numpy as np
from scipy.optimize import least_squares
from nbh.orbitfit import kepler, HIP_T, HIP_TREF, TREF, K
from nbh.tigrid import XY, campbell

class Star:
    def __init__(self, ep, plx, M1, hip=None, rv_s2=None, rv_n=None, floor=0.05):
        self.ep, self.plx, self.M1, self.hip, self.rv_s2, self.rv_n = ep, plx, M1, hip, rv_s2, rv_n
        self.sig = np.sqrt(ep.ew_formal.values**2 + floor**2)
        self.t = ep.t.values; self.sn, self.cs = np.sin(ep.psi.values), np.cos(ep.psi.values); self.dt = self.t - TREF

def rv_pen(st, Vm):
    if st.rv_s2 is None or st.rv_n is None or st.rv_n < 3 or not np.isfinite(st.rv_s2):
        return 0.0
    r = Vm / max(st.rv_s2, 1e-6)
    return (st.rv_n - 1) * (r - 1 - np.log(r)) if r > 1 else 0.0

def lin_solve(st, X, Y, hX=None, hY=None):
    """Astrometric linear solve for given orbit basis. Returns chi2, params [da,dd,plx,mua,mud,A,B,F,G]."""
    sn, cs = st.sn, st.cs
    rows = [np.vstack([sn, cs, st.ep.pf.values, sn * st.dt, cs * st.dt, cs * X, sn * X, cs * Y, sn * Y]).T]
    rhs = [st.ep.w.values]; wt = [1 / st.sig]
    if st.hip is not None and hX is not None:
        h = st.hip; L = np.vstack([np.ones_like(HIP_T), HIP_T - HIP_TREF]).T; Lp = np.linalg.pinv(L)
        cX, cY = Lp @ hX, Lp @ hY; dtH = HIP_TREF - TREF
        rows.append(np.array([[1, 0, 0, dtH, 0, 0, cX[0], 0, cY[0]], [0, 1, 0, 0, dtH, cX[0], 0, cY[0], 0],
                              [0, 0, 0, 1, 0, 0, cX[1], 0, cY[1]], [0, 0, 0, 0, 1, cX[1], 0, cY[1], 0]], float))
        rhs.append(np.array([h['pa'], h['pd'], h['pma'], h['pmd']])); wt.append(1 / np.array([h['epa'], h['epd'], h['epma'], h['epmd']]))
    A = np.vstack(rows); b = np.concatenate(rhs); w = np.concatenate(wt)
    p, *_ = np.linalg.lstsq(A * w[:, None], b * w, rcond=None)
    return np.sum(((b - A @ p) * w)**2), p

def m2_from(a_mas, plx, P, M1):
    f = (a_mas / plx)**3 / P**2; lo, hi = 0.0, 500.0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if mid**3 / (M1 + mid)**2 < f else (lo, mid)
    return mid

def grid(st, Ps, es, nbase=24):
    out = []
    for P in Ps:
        for e in es:
            nph = int(nbase * (1 + 3 * e / (1 - e)**0.5))
            for ph in np.arange(nph) / nph:
                tp = ph * P
                X, Y, Xd, Yd = XY(st.t, P, e, tp)
                hX = hY = None
                if st.hip is not None:
                    hX, hY, _, _ = XY(HIP_T, P, e, tp)
                c, p = lin_solve(st, X, Y, hX, hY)
                a, om, Om, inc = campbell(*p[5:9])
                zd = K * a * np.sin(inc) * (np.sin(om) * Xd + np.cos(om) * Yd) / st.plx
                c += rv_pen(st, np.var(zd))
                out.append((P, e, tp, c, a, np.degrees(inc), m2_from(a, st.plx, P, st.M1), om, Om))
    return np.array(out)

def orbit_sky(t, P, e, om, Om, inc, tp, a):
    X, Y, Xd, Yd = XY(t, P, e, tp)
    A = a * (np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * np.cos(inc))
    B = a * (np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * np.cos(inc))
    F = a * (-np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * np.cos(inc))
    G = a * (-np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * np.cos(inc))
    return B * X + G * Y, A * X + F * Y, a * np.sin(inc) * (np.sin(om) * Xd + np.cos(om) * Yd)

def chi2_fixed_mass(theta, st, M2):
    lp, sc, ss, Om, ci, ph = theta
    P = 10**lp; e = min(sc * sc + ss * ss, 0.97); om = np.arctan2(ss, sc); inc = np.arccos(np.clip(ci, -1, 1)); tp = ph * P
    a = st.plx * (P * P * (st.M1 + M2))**(1 / 3) * M2 / (st.M1 + M2)
    oa, od, zd = orbit_sky(st.t, P, e, om, Om, inc, tp, a)
    sn, cs = st.sn, st.cs
    rows = [np.vstack([sn, cs, st.ep.pf.values, sn * st.dt, cs * st.dt]).T]; rhs = [st.ep.w.values - (sn * oa + cs * od)]; wt = [1 / st.sig]
    if st.hip is not None:
        ha, hd, _ = orbit_sky(HIP_T, P, e, om, Om, inc, tp, a)
        L = np.vstack([np.ones_like(HIP_T), HIP_T - HIP_TREF]).T; ca = np.linalg.lstsq(L, ha, rcond=None)[0]; cd = np.linalg.lstsq(L, hd, rcond=None)[0]
        h = st.hip; dtH = HIP_TREF - TREF
        rows.append(np.array([[1, 0, 0, dtH, 0], [0, 1, 0, 0, dtH], [0, 0, 0, 1, 0], [0, 0, 0, 0, 1]], float))
        rhs.append(np.array([h['pa'] - ca[0], h['pd'] - cd[0], h['pma'] - ca[1], h['pmd'] - cd[1]])); wt.append(1 / np.array([h['epa'], h['epd'], h['epma'], h['epmd']]))
    A = np.vstack(rows); b = np.concatenate(rhs); w = np.concatenate(wt)
    p, *_ = np.linalg.lstsq(A * w[:, None], b * w, rcond=None)
    r = (b - A @ p) * w
    pen = rv_pen(st, np.var(K * zd / st.plx))
    return np.concatenate([r, [np.sqrt(pen)]])

def refine(st, seeds, M2=3.0, Pmax=300.0):
    best = np.inf
    for P, e, tp, om, Om, incd in seeds:
        x0 = [np.log10(P), np.sqrt(e) * np.cos(om), np.sqrt(e) * np.sin(om), Om, np.cos(np.radians(incd)), (tp / P) % 1]
        try:
            r = least_squares(chi2_fixed_mass, x0, args=(st, M2), bounds=([-1.3, -0.985, -0.985, -10, -1, -5], [np.log10(Pmax), 0.985, 0.985, 20, 1, 6]), max_nfev=300)
            best = min(best, np.sum(r.fun**2))
        except Exception:
            pass
    return best

def profile(st, Pmin=0.05, Pmax=None, nP=48, M2thr=3.0, nseed=8):
    Pmax = Pmax or (300.0 if st.hip is not None else 100.0)
    Ps = 10**np.linspace(np.log10(Pmin), np.log10(Pmax), nP)
    es = np.array([0, 0.2, 0.4, 0.6, 0.75, 0.85, 0.9, 0.95])
    g = grid(st, Ps, es)
    i0 = np.argmin(g[:, 3]); c0 = g[i0, 3]
    dof = max(len(st.ep) + (4 if st.hip is not None else 0) - 9 - 3, 1)
    s = max(1.0, c0 / dof)
    heavy = g[g[:, 6] >= M2thr]
    D_grid = (heavy[:, 3].min() - c0) / s if len(heavy) else np.inf
    # refine the best heavy grid points with the mass fixed at the threshold (guards against coarse-grid false exclusions)
    seeds = heavy[np.argsort(heavy[:, 3])[:nseed]] if len(heavy) else g[np.argsort(g[:, 3])[:nseed]]
    c3 = refine(st, [(r[0], r[1], r[2], r[7], r[8], r[5]) for r in seeds], M2=M2thr, Pmax=Pmax)
    light = g[g[:, 6] < 1.4]
    lseeds = light[np.argsort(light[:, 3])[:nseed]] if len(light) else []
    cl = min([light[:, 3].min()] if len(light) else [np.inf])
    if len(lseeds):
        for mm in (1.0, 0.4):
            cl = min(cl, refine(st, [(r[0], r[1], r[2], r[7], r[8], r[5]) for r in lseeds], M2=mm, Pmax=Pmax))
    ch = min(heavy[:, 3].min() if len(heavy) else np.inf, c3)
    c0 = min(c0, ch, cl)
    D = (ch - c0) / s
    D_light = (cl - c0) / s
    return dict(D_light=D_light, D_grid_raw=D_grid, chi2min=c0, dof=dof, s=s, best_P=g[i0, 0], best_e=g[i0, 1], best_M2=g[i0, 6], best_a=g[i0, 4],
                D_grid=D_grid, D=D, P_heavy=heavy[np.argmin(heavy[:, 3]), 0] if len(heavy) else np.nan, Pmax=Pmax)
