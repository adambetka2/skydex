"""Joint orbit fit: Gaia DR4 epoch AL abscissae + Hipparcos 5-parameter solution (as a line fitted over the mission)
+ DR4 epoch RVs, optional cluster prior on the barycentric proper motion. Units: mas, yr (since J2010.0), km/s.
Dark-companion model (photocentre = primary) or luminous (photocentre orbit scaled by s)."""
import numpy as np
from scipy.optimize import least_squares
K = 4.740470446
TREF = 7.5
HIP_T = np.linspace(1989.85, 1993.21, 25) - 2010.0
HIP_TREF = 1991.25 - 2010.0

def kepler(M, e):
    E = M.copy()
    for _ in range(50):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E

def orbit_xyz(t, P, e, om, Om, inc, tp, a):
    """Primary's (photocentre's) offset on the sky (dRA*, dDec) in mas, and RV term dz/dt in mas/yr."""
    M = 2 * np.pi * (t - tp) / P
    E = kepler(np.mod(M, 2 * np.pi), e)
    X, Y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
    A = a * (np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * np.cos(inc))
    B = a * (np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * np.cos(inc))
    F = a * (-np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * np.cos(inc))
    G = a * (-np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * np.cos(inc))
    C, H = a * np.sin(om) * np.sin(inc), a * np.cos(om) * np.sin(inc)
    Edot = 2 * np.pi / P / (1 - e * np.cos(E))
    Xd, Yd = -np.sin(E) * Edot, np.sqrt(1 - e * e) * np.cos(E) * Edot
    return B * X + G * Y, A * X + F * Y, C * Xd + H * Yd

class Data:
    def __init__(self, ep, rv_t=None, rv=None, rv_err=None, hip=None, cluster=None, ast_jit=0.0):
        self.ep, self.rv_t, self.rv, self.rv_err, self.hip, self.cluster, self.ast_jit = ep, rv_t, rv, rv_err, hip, cluster, ast_jit
        self.s_ast = np.sqrt(ep.ew_formal.values**2 + ast_jit**2)

def residuals(theta, d, model):
    P, e, om, Om, inc, tp, a, s = model(theta)
    ep = d.ep
    oa, od, _ = orbit_xyz(ep.t.values, P, e, om, Om, inc, tp, a)
    sn, cs, dt = np.sin(ep.psi.values), np.cos(ep.psi.values), ep.t.values - TREF
    # linear barycentric part solved by weighted LS: [da0, dd0, plx, mua, mud, gamma]
    rows, rhs, wts = [], [], []
    A_ast = np.vstack([sn, cs, ep.pf.values, sn * dt, cs * dt, 0 * sn]).T
    rows.append(A_ast); rhs.append(ep.w.values - s * (sn * oa + cs * od)); wts.append(1 / d.s_ast)
    if d.rv is not None:
        _, _, zd = orbit_xyz(d.rv_t, P, e, om, Om, inc, tp, a)
        plx_guess = d.cluster['plx'] if d.cluster else 21.9
        A_rv = np.zeros((len(d.rv), 6)); A_rv[:, 5] = 1
        rows.append(A_rv); rhs.append(d.rv - K * zd / plx_guess); wts.append(1 / d.rv_err)
    if d.hip is not None:
        ha, hd, _ = orbit_xyz(HIP_T, P, e, om, Om, inc, tp, a)
        X = np.vstack([np.ones_like(HIP_T), HIP_T - HIP_TREF]).T
        ca, *_ = np.linalg.lstsq(X, s * ha, rcond=None); cd, *_ = np.linalg.lstsq(X, s * hd, rcond=None)
        h = d.hip  # dict: pa, pd (mas, rel. to Gaia ref position, at 1991.25), pma, pmd, errors
        dtH = HIP_TREF - TREF
        A_h = np.array([[1, 0, 0, dtH, 0, 0], [0, 1, 0, 0, dtH, 0], [0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 1, 0]], float)
        rows.append(A_h); rhs.append(np.array([h['pa'] - ca[0], h['pd'] - cd[0], h['pma'] - ca[1], h['pmd'] - cd[1]]))
        wts.append(1 / np.array([h['epa'], h['epd'], h['epma'], h['epmd']]))
        if 'plx' in h:
            rows.append(np.array([[0, 0, 1, 0, 0, 0]], float)); rhs.append(np.array([h['plx']])); wts.append(np.array([1 / h['eplx']]))
    if d.cluster:
        c = d.cluster  # barycentric pm ~ cluster prediction scaled by plx: pm = u * plx
        rows.append(np.array([[0, 0, -c['ua'], 1, 0, 0], [0, 0, -c['ud'], 0, 1, 0]], float)); rhs.append(np.zeros(2))
        wts.append(np.array([1 / c['epm'], 1 / c['epm']]))
    A = np.vstack(rows); b = np.concatenate(rhs); w = np.concatenate(wts)
    lin, *_ = np.linalg.lstsq(A * w[:, None], b * w, rcond=None)
    return (b - A @ lin) * w, lin
