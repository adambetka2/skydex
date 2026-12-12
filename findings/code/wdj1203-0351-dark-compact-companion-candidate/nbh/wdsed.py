"""WD 3600784101453881088 (run with argument coeval to tie the companion cooling age to the primary's +0.15 +- 0.5 Gyr): photometric M1 (Montreal DA cooling models, Bedard et al. 2020) and a composite two-WD test.
The photocentre orbit is a_rel (B - beta) with beta the companion's G-band flux fraction, tied to the cooling tracks.
Astrometric chi2 comes from the joint Gaia+PS1+ZTF profiles (computed at M1 = 0.6, beta = 0, plx 11). The model depends
on the masses only through A = (plx/11)(M1+M2)^(1/3)(M2/(M1+M2) - beta), so those profiles are re-mapped, not refitted."""
import json, numpy as np
from scipy.interpolate import RegularGridInterpolator as RGI
D = './data'
T = np.loadtxt(f'{D}/raw/wdmodels/Table_DA', skiprows=2)
lg = np.unique(T[:, 1]); te = T[T[:, 1] == lg[0], 0]
cols = dict(G=38, BP=39, RP=40, g=30, r=31, i=32, z=33, y=34, W1=17, NUV=42, M=2, age=49)
cube = {k: RGI((np.log10(te), lg), np.stack([T[T[:, 1] == l, c] for l in lg], 1), bounds_error=False, fill_value=None) for k, c in cols.items()}
obs = dict(G=(19.360, .02), BP=(19.657, .05), RP=(18.920, .05), g=(19.685, .02), r=(19.366, .02), i=(19.225, .02), z=(19.247, .025), y=(19.258, .035), W1=(18.48, .17))   # W1: LS DR10 forced (deblended); CatWISE 17.94 blends the 3.5" neighbour
import os
NUVERR = float(os.environ.get('WDSED_NUV', '0'))   # >0: include GALEX GII NUV = 22.69 +- 0.07 with this model error added in quadrature
if NUVERR > 0: obs['NUV'] = (22.689, float(np.hypot(0.072, NUVERR)))
B = list(obs); m_o = np.array([obs[b][0] for b in B]); e_o = np.array([obs[b][1] for b in B])
plx0, eplx = float(os.environ.get('WDSED_PLX', '11.0')), 0.4          # joint-fit parallax (Gaia 5-p 12.0 +- 0.6 is biased by the orbit)

def track(M2):
    """Companion cooling track from Table_Mass_<M2> (pure-H and pure-He blocks): Teff, mags in bands B, age [Gyr], atm."""
    L = open(f'{D}/raw/wdmodels/Table_Mass_{M2:.2f}').read().split('\n'); out = []
    hdr = [k for k, l in enumerate(L) if 'grid' in l]
    tc = dict(G=37, BP=38, RP=39, g=29, r=30, i=31, z=32, y=33, W1=16, NUV=41)
    for h, atm in zip(hdr, ('H', 'He')):
        n = int(L[h].split()[0]); X = np.array([[float(v) for v in l.split()] for l in L[h + 2:h + 2 + n]])
        out.append((X[:, 0], X[:, [tc[b] for b in B]], X[:, 48] / 1e9, atm))
    return out

def mags(Teff, logg):
    p = np.stack([np.log10(Teff), logg], -1); return np.stack([cube[b](p) for b in B], -1)

def ast_curves():
    out = {}
    for tag, nlin in (('off', 7), ('nooff', 5)):
        o = json.load(open(f'{D}/jointztf_3600784101453881088_{tag}.json')); N = o['N']
        m = np.array(sorted(float(k) for k in o if k not in ('nocomp', 'N'))); c = np.array([o[str(k) if str(k) in o else repr(k)]['chi2'] for k in m])
        s = max(1, c.min() / (N - nlin - 6)); A = (0.6 + m)**(1 / 3) * m / (0.6 + m)
        out[tag] = (np.log(A), (c - c.min()) / s)
    return out
AST = ast_curves()
def Dast(A, tag):
    x, y = AST[tag]; lA = np.log(np.clip(A, 1e-3, None))
    lo = y[0] + (lA - x[0]) * (y[1] - y[0]) / (x[1] - x[0]) * 3   # steep rise below 0.4 Msun (no-orbit chi2 is huge)
    return np.where(lA < x[0], lo, np.interp(lA, x, y))

# grids
T1 = np.arange(4500, 9001, 50.); g1 = np.arange(7.0, 9.001, 0.02); PL = np.arange(9.8, 12.21, 0.1)
F1 = 10**(-0.4 * mags(*np.meshgrid(T1, g1, indexing='ij')))         # (nT, ng, nb) absolute fluxes
M1g = cube['M'](np.stack(np.meshgrid(np.log10(T1), g1, indexing='ij'), -1))
A1 = cube['age'](np.stack(np.meshgrid(np.log10(T1), g1, indexing='ij'), -1)) / 1e9
import sys
COEVAL = len(sys.argv) > 1 and sys.argv[1] == 'coeval'
def chi2_phot(Fabs, plx):
    mod = -2.5 * np.log10(Fabs) + 5 * np.log10(100 / plx)
    return np.sum(((mod - m_o) / e_o)**2, -1) + ((plx - plx0) / eplx)**2

def main():
    # single WD
    best = np.full((len(T1), len(g1)), np.inf)
    for p in PL: best = np.minimum(best, chi2_phot(F1, p))
    i, j = np.unravel_index(best.argmin(), best.shape); c0 = best.min(); dof = len(B) - 3; s_sed = max(1, c0 / dof)
    ok = best - c0 <= s_sed
    print(f'single DA: chi2 {c0:.1f} dof {dof}  Teff {T1[i]:.0f} logg {g1[j]:.2f} M1 {M1g[i,j]:.3f}  1-sigma M1 {M1g[ok].min():.3f}-{M1g[ok].max():.3f}  Teff {T1[ok.any(1)].min():.0f}-{T1[ok.any(1)].max():.0f}  age {cube["age"]([[np.log10(T1[i]), g1[j]]])[0]/1e9:.2f} Gyr')
    res = dict(single=dict(chi2=float(c0), dof=dof, Teff=float(T1[i]), logg=float(g1[j]), M1=float(M1g[i, j]), M1_lo=float(M1g[ok].min()), M1_hi=float(M1g[ok].max())))

    # composite: companion M2 (via logg2 at each Teff2), Teff2 grid; total = SED/s_sed + D_ast
    T2 = np.concatenate([np.arange(2000, 6000, 250.), np.arange(6000, 20001, 500.), [25000, 30000, 40000, 60000]])
    M2s = [0.8, 0.85, 0.9, 0.95, 1.0, 1.05, 1.1, 1.15, 1.2, 1.25, 1.3]
    out = {}
    for M2 in M2s:
        trk = track(M2); T2 = np.concatenate([t[0] for t in trk]); F2 = 10**(-0.4 * np.concatenate([t[1] for t in trk]))
        age2 = np.concatenate([t[2] for t in trk]); ATM = np.concatenate([[t[3]] * len(t[0]) for t in trk])
        gidx = B.index('G'); rows = []
        for tag in ('off', 'nooff'):
            tot = np.inf; arg = None
            for k in range(len(T2)):
                Ft = F1 + F2[k]; beta = F2[k, gidx] / Ft[..., gidx]
                for p in PL:
                    cs = chi2_phot(Ft, p) / s_sed
                    A = (p / 11.0) * (M1g + M2)**(1 / 3) * (M2 / (M1g + M2) - beta)
                    t = cs + Dast(A, tag)
                    if COEVAL: t = np.where(np.abs(age2[k] - A1 - 0.15) <= 0.5, t, np.inf)
                    q_ = np.unravel_index(t.argmin(), t.shape)
                    if np.isfinite(t[q_]) and t[q_] < tot: tot = t[q_]; arg = dict(atm=str(ATM[k]), age2=float(age2[k]), Teff2=float(T2[k]), plx=float(p), Teff1=float(T1[q_[0]]), M1=float(M1g[q_]), beta=float(beta[q_]), sed=float(cs[q_] * s_sed), ast=float(Dast(A, tag)[q_]))
            # dark companion of same mass (beta = 0), for comparison
            arg = arg or dict(Teff2=np.nan, plx=np.nan, Teff1=np.nan, M1=np.nan, beta=np.nan, sed=np.nan, ast=np.nan)
            arg['tot'] = float(tot); rows.append((tag, arg))
        out[M2] = dict(rows)
    for M2 in [1.4, 2.0, 3.0, 5.0, 10.0, 20.0]:       # NS/BH: dark
        d = {}
        for tag in ('off', 'nooff'):
            tot = np.inf
            for p in PL:
                cs = chi2_phot(F1, p) / s_sed; A = (p / 11.0) * (M1g + M2)**(1 / 3) * (M2 / (M1g + M2)); t = cs + Dast(A, tag)
                q_ = np.unravel_index(t.argmin(), t.shape)
                if t[q_] < tot: tot = t[q_]; d[tag] = dict(plx=float(p), Teff1=float(T1[q_[0]]), M1=float(M1g[q_]), beta=0.0, sed=float(cs[q_] * s_sed), ast=float(Dast(A, tag)[q_]))
            d[tag]['tot'] = float(tot)
        out[M2] = d
    for tag in ('off', 'nooff'):
        mn = min(v[tag]['tot'] for v in out.values())
        print(f'--- {tag}: D(M2) = total - min   (s_sed {s_sed:.2f})')
        for M2, v in out.items():
            r = v[tag]; print(f"M2 {M2:5.2f}  D {r['tot']-mn:6.1f}  M1 {r['M1']:.3f} Teff1 {r['Teff1']:.0f} plx {r['plx']:.1f} beta {r['beta']:.3f} Teff2 {r.get('Teff2', float('nan')):.0f} {r.get('atm','')} age2 {r.get('age2', float('nan')):.1f}  sed {r['sed']:.1f} ast {r['ast']:.1f}")
    res['profile'] = {str(k): v for k, v in out.items()}
    json.dump(res, open(f'{D}/wdsed_3600784101453881088{"_coeval" if COEVAL else ""}{f"_nuv{NUVERR:g}" if NUVERR > 0 else ""}{os.environ.get('WDSED_TAG', '')}.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
