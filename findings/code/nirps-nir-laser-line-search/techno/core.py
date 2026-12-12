"""Core of the NIRPS laser-line search (PREREG-techno.md §2-§3). Everything works on wavelength chunks.

Grid: NIRPS S1D, log-uniform, 0.9319 km/s per pixel, barycentric (stellar frame up to systemic RV).
"""
import json, pathlib
import numpy as np
from scipy.ndimage import correlate1d
from scipy.interpolate import CubicSpline
from scipy.signal import find_peaks

C = 299792.458
DV = 0.931925264424649            # km/s per pixel
DLN = DV / C
FWHM_KMS = 4.3
FWHM = FWHM_KMS / DV              # pixels (4.61)
HALF = int(np.ceil(3 * FWHM))
_x = np.arange(-HALF, HALF + 1)
G = np.exp(-4 * np.log(2) * _x ** 2 / FWHM ** 2)     # peak 1
G2 = G ** 2
CB = 250          # continuum block (px)
RB = 4001         # robust-scale window (px)
S2B = 1001        # S2 local-fit window (px)
MARGIN = 1000
BAND19 = (17950.0, 19350.0)   # Deviation D1
TMIN = 0.1                    # Deviation D1: mask template cores below 10% of continuum

PROX_B = dict(P=11.18427, TP=2458530.1, e=0.124, w=-1.32)


def tc_from_tp(P, TP, e, w):
    """Time of inferior conjunction of the planet from periastron time (star's omega convention)."""
    nu = np.pi / 2 - w
    E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(nu / 2))
    M = E - e * np.sin(E)
    return TP + (M % (2 * np.pi)) / (2 * np.pi) * P


class Target:
    def __init__(self, d):
        self.d = pathlib.Path(d)
        self.wave = np.load(self.d / "wave.npy")
        self.meta = json.load(open(self.d / "meta.json"))
        self.f = np.load(self.d / "f.npy", mmap_mode="r")
        self.e = np.load(self.d / "e.npy", mmap_mode="r")
        self.sky = np.load(self.d / "sky.npy", mmap_mode="r")
        self.atm = np.load(self.d / "atm.npy", mmap_mode="r")
        self.qual = np.load(self.d / "qual.npy", mmap_mode="r")
        self.n, self.k = self.f.shape
        self.berv = np.array([m["berv"] for m in self.meta], float)
        self.bjd = np.array([m["bjd"] for m in self.meta], float)
        self.vsys = float(np.nanmedian([m["ccf_rv"] for m in self.meta]))
        rm = self.d / "rowmed.npy"
        if rm.exists():
            self.rowmed = np.load(rm)
        else:
            self.rowmed = np.array([self._rowmed(i) for i in range(self.n)])
            np.save(rm, self.rowmed)

    def _rowmed(self, i):
        f = np.asarray(self.f[i], float)
        m = self._mask(f, np.asarray(self.e[i], float), np.asarray(self.qual[i]), np.asarray(self.atm[i], float), self.wave)
        return np.nanmedian(f[~m])

    @staticmethod
    def _mask(f, e, q, atm, wave=None):
        # PREREG §2 mask, plus Deviation D1: ATM_TRANSM must be finite and <= 1.05 (non-physical values occur
        # unflagged by QUAL), and the 1.9 um water band where the DRS has no telluric model (ATM fixed at 1).
        with np.errstate(invalid="ignore"):
            m = (q != 0) | ~((atm >= 0.5) & (atm <= 1.05)) | ~np.isfinite(f) | ~np.isfinite(e) | ~(e > 0) | ~(f > 0)
        if wave is not None:
            m |= ((wave >= BAND19[0]) & (wave <= BAND19[1]))[None, :] if m.ndim == 2 else ((wave >= BAND19[0]) & (wave <= BAND19[1]))
        return m

    def chunks(self, core=5 * RB):
        lo = 0
        while lo < self.k:
            hi = min(self.k, lo + core)
            yield lo, hi
            lo = hi

    def load(self, lo, hi, rows=None):
        a, b = max(0, lo - MARGIN), min(self.k, hi + MARGIN)
        r = slice(None) if rows is None else rows
        out = dict(a=a, b=b, lo=lo, hi=hi, wave=self.wave[a:b])
        for name in ("f", "e", "sky", "atm", "qual"):
            out[name] = np.array(getattr(self, name)[r, a:b], dtype=np.float32 if name != "qual" else np.uint8)
        out["rowmed"] = self.rowmed if rows is None else self.rowmed[rows]
        return out


def block_continuum(r, a, b, block=CB):
    """Running-median continuum: medians in absolute-aligned blocks, joined by cubic interpolation (per row)."""
    n, L = r.shape
    j0 = -(-a // block)
    j1 = b // block
    cen, med = [], []
    for j in range(j0, j1):
        s = slice(j * block - a, (j + 1) * block - a)
        cen.append(j * block + block / 2 - a)
        med.append(np.nanmedian(r[:, s], axis=1))
    cen = np.array(cen)
    med = np.array(med).T                     # n x nblocks
    out = np.empty_like(r)
    x = np.arange(L)
    for i in range(n):
        ok = np.isfinite(med[i])
        if ok.sum() < 4:
            out[i] = np.nan
            continue
        cs = CubicSpline(cen[ok], med[i, ok], extrapolate=True)
        out[i] = cs(x)
    return out


def prep(ch, alt=False, raw=False):
    """PREREG §2. Returns dict with d (residual), w (weight), h, T, c, mask, kn (sky in star-continuum units).
    raw=True: use the flux before the DRS OH subtraction (FLUX_EL/ATM) -- airglow known-answer control."""
    import warnings
    f, e = ch["f"], ch["e"]
    if raw:
        with np.errstate(all="ignore"):
            f = f + ch["sky"] / ch["atm"]
    mask = Target._mask(f, e, ch["qual"], ch["atm"], ch["wave"])
    gmask = mask.mean(0) > 0.5
    mask |= gmask[None, :]
    f = np.where(mask, np.nan, f)
    g = f / ch["rowmed"][:, None]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        T0 = np.nanmedian(g, axis=0)
        c = block_continuum(g / T0, ch["a"], ch["b"])
        h = g / c
        if alt:  # second-reduction template: 5-sigma clipped mean
            mu = np.nanmedian(h, 0)
            sd = 1.4826 * np.nanmedian(np.abs(h - mu), 0)
            T = np.nanmean(np.where(np.abs(h - mu) < 5 * sd, h, np.nan), 0)
        else:
            T = np.nanmedian(h, axis=0)
        T = np.where(T < TMIN, np.nan, T)          # Deviation D1
        d = h / T - 1
        sig = e / f
        w = 1.0 / sig ** 2
        kn = ch["sky"] / (ch["rowmed"][:, None] * c * T)
    bad = mask | ~np.isfinite(d) | ~np.isfinite(w)
    d[bad] = 0.0
    w[bad] = 0.0
    kn = np.where(bad | ~np.isfinite(kn), 0.0, kn)
    h = np.where(bad, np.nan, h)
    return dict(d=d, w=w, h=h, T=T, c=c, mask=bad, kn=kn, gmask=gmask)


def mf(num, den):
    """Matched filter. num = sum w*d (weighted data), den = sum w. Works on 1-D or 2-D (rows)."""
    ax = -1
    s = correlate1d(num, G, axis=ax, mode="constant")
    v = correlate1d(den, G2, axis=ax, mode="constant")
    cov = correlate1d((den > 0).astype(float), G2, axis=ax, mode="constant") / G2.sum()
    with np.errstate(all="ignore"):
        S = s / np.sqrt(v)
    S[~((den > 0) & (cov >= 0.6) & (v > 0))] = 0.0
    return S


def robust_scale(S, a, lo, hi, valid):
    """Scale of S in absolute-aligned RB windows, for the core [lo,hi). Returns per-pixel scale over the core."""
    sc = np.full(S.shape[:-1] + (hi - lo,), np.nan)
    for j in range(lo // RB, -(-hi // RB)):
        s0, s1 = max(lo, j * RB), min(hi, (j + 1) * RB)
        seg = S[..., s0 - a:s1 - a]
        ok = valid[..., s0 - a:s1 - a]
        x = np.where(ok, seg, np.nan)
        with np.errstate(all="ignore"):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                med = np.nanmedian(x, axis=-1, keepdims=True)
                sca = 1.4826 * np.nanmedian(np.abs(x - med), axis=-1, keepdims=True)
        sc[..., s0 - lo:s1 - lo] = sca
    return sc


def shift_stack(num_rows, den_rows, shifts):
    """Sum rows after integer shifts: out[k] = sum_i X_i[k + s_i]. Edges filled with 0."""
    n, L = num_rows.shape
    on, od = np.zeros(L), np.zeros(L)
    for i in range(n):
        s = int(shifts[i])
        if s >= 0:
            on[:L - s] += num_rows[i, s:]
            od[:L - s] += den_rows[i, s:]
        else:
            on[-s:] += num_rows[i, :L + s]
            od[-s:] += den_rows[i, :L + s]
    return on, od


def vshift(v):
    """Integer pixel shift for a velocity v (km/s): index_bary = index_frame + s."""
    return np.rint(np.log1p(np.asarray(v) / C) / DLN).astype(int)


def peaks(Sp, thr, a, lo, hi):
    """Local maxima >= thr in the core, merged within +-2 FWHM. Returns absolute pixel indices and values."""
    core = Sp[lo - a:hi - a] if Sp.shape[-1] != hi - lo else Sp
    p, _ = find_peaks(np.nan_to_num(core), height=thr, distance=max(1, int(round(2 * FWHM))))
    return p + lo, core[p]
