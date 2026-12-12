"""Gaia DR4 epoch astrometry (DataLink EPOCH_ASTROMETRY, DATAMODEL_STANDARD csv): per-transit AL abscissae and
linear fits (5-parameter, 7-parameter acceleration, orbit grids). Times in years since J2010.0 (TCB)."""
import numpy as np, pandas as pd

def _arr(s):
    s = str(s).strip('()"')
    return np.array([x.strip() for x in s.split(',')])

def load(path, conv="sin"):
    d = pd.read_csv(path, comment='#')
    rows = []
    for _, r in d.iterrows():
        use = _arr(r.used_by_agis_al) == 'true'
        if not use.any():
            continue
        w = _arr(r.centroid_pos_al).astype(float)[use]
        e = _arr(r.centroid_pos_error_al).astype(float)[use]
        t = _arr(r.obs_time_tcb).astype(float)[use] / 1e9 / 86400 / 365.25
        psi = np.radians(_arr(r.scan_pos_angle).astype(float)[use])
        wt = 1 / e**2
        rows.append(dict(transit=r.transit_id, t=np.sum(t * wt) / wt.sum(), w=np.sum(w * wt) / wt.sum(),
                         ew_formal=1 / np.sqrt(wt.sum()), ccd_scatter=np.std(w) / np.sqrt(len(w)) if len(w) > 2 else np.nan,
                         psi=np.arctan2(np.sum(np.sin(psi) * wt), np.sum(np.cos(psi) * wt)), pf=r.parallax_factor_al,
                         n=len(w), ra0=r.ra0, dec0=r.dec0, aen=r.agis_source_excess_noise, g=r.g_mag))
    return pd.DataFrame(rows).sort_values('t').reset_index(drop=True)

def design(e, tref, kind=5):
    s, c, dt = np.sin(e.psi), np.cos(e.psi), e.t - tref
    cols = [s, c, e.pf, s * dt, c * dt]
    if kind >= 7:
        cols += [s * dt**2 / 2, c * dt**2 / 2]
    if kind >= 9:
        cols += [s * dt**3 / 6, c * dt**3 / 6]
    return np.vstack(cols).T

def fit(e, tref=7.5, kind=5, sig=None):
    A = design(e, tref, kind)
    sg = np.sqrt(e.ew_formal**2 + (sig if sig is not None else 0)**2)
    Aw, bw = A / sg.values[:, None], e.w.values / sg
    p, *_ = np.linalg.lstsq(Aw, bw, rcond=None)
    cov = np.linalg.inv(Aw.T @ Aw)
    res = e.w.values - A @ p
    return p, cov, res, np.sum((res / sg)**2)
