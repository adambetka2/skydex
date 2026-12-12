"""Model pieces of the follow-up: Koester DA spectra interpolated in (log T, log g), BT-Settl M-dwarf spectra, the Pecaut & Mamajek dwarf sequence,
synthetic photometry in the extra bands, the observed photometry of an object read from the raw files. All fluxes in nJy unless said otherwise."""
import sys; sys.path.insert(0, "code/wd/fu")
from fulib import *
import re, pickle, extinction
import wdsyn, wdmodel as wm
from wdsyn import synth_fnu
from wdexcess import ALLF, IR, ANCH, PIV, ab2njy, const_get
wdsyn.SVO.update({"uS": "SLOAN_SDSS.u", "gS": "SLOAN_SDSS.g", "rS": "SLOAN_SDSS.r", "iS": "SLOAN_SDSS.i", "zS": "SLOAN_SDSS.z", "FUV": "GALEX_GALEX.FUV", "NUV": "GALEX_GALEX.NUV"})
SIGSB = 5.670374e-5; RSUN = 6.957e10; PC = 3.0857e18
KT = sorted(set(int(f.split("_")[0]) for f in os.listdir("work/wd/svo/koester"))); _k = {}; LG = np.arange(900.0, 60000.5, 1.0)
def _kload(t, g):
    if (t, g) not in _k:
        a = np.loadtxt("work/wd/svo/koester/%d_%s.txt" % (t, ("%g" % g))); f = np.interp(LG, air2vac(a[:, 0]), a[:, 1]); red = LG > a[-1, 0]; f[red] = a[-1, 1] * (LG[red] / a[-1, 0]) ** -4.0; _k[(t, g)] = f   # Rayleigh-Jeans beyond the model's red limit
    return _k[(t, g)]
def air2vac(l):
    """air to vacuum wavelengths above 2000 A (IAU standard dispersion formula of air, Morton 1991 form); below 2000 A unchanged"""
    l = np.asarray(l, float); s2 = (1e4 / l) ** 2; n = 1 + 8.34254e-5 + 2.406147e-2 / (130 - s2) + 1.5998e-4 / (38.9 - s2); return np.where(l > 2000, l * n, l)
def koester(T, logg):
    """surface flux F_lambda (erg/s/cm2/A) on the 1 A grid LG (vacuum), normalised so that its integral is sigma T^4"""
    t0 = max(t for t in KT if t <= T); t1 = min(t for t in KT if t >= T); g0 = np.floor(logg * 2) / 2; g1 = min(g0 + 0.5, 9.0); wt = 0 if t1 == t0 else (np.log(T) - np.log(t0)) / (np.log(t1) - np.log(t0)); wg = 0 if g1 == g0 else (logg - g0) / (g1 - g0)
    f = np.exp(sum(w * np.log(np.maximum(_kload(t, g), 1e-300)) for t, g, w in ((t0, g0, (1 - wt) * (1 - wg)), (t1, g0, wt * (1 - wg)), (t0, g1, (1 - wt) * wg), (t1, g1, wt * wg)) if w > 0))
    return f * SIGSB * T ** 4 / np.trapezoid(f, LG)
def btsettl(T):
    """BT-Settl surface flux on its 1 A grid (1000-60000 A), interpolated linearly between the 100 K models, normalised to sigma T^4 over the grid"""
    t0 = int(np.floor(T / 100) * 100); t1 = t0 + 100; a = np.load(FU + "/btsettl/%d.npz" % t0); lam = a["lam"]; f0 = a["flam"].astype(float); w = (T - t0) / 100.0
    f = f0 if w == 0 else (1 - w) * f0 + w * np.load(FU + "/btsettl/%d.npz" % t1)["flam"].astype(float)
    f = np.interp(lam, air2vac(lam), f)      # the files are in air wavelengths above 2000 A (K I and Na I minima checked); the grid is now vacuum
    return lam, f * SIGSB * T ** 4 / np.trapezoid(f, lam)
def redden(lam, f, av): return f if not av else f * 10 ** (-0.4 * extinction.fitzpatrick99(np.asarray(lam, float), float(av), 3.1))
def njy(lam, flam, band): return synth_fnu(lam, flam, band) * 1e32          # erg/s/cm2/Hz -> nJy
def sequence():
    L = open("work/wd/ext/mamajek_EEM_dwarf.txt").read().split("\n"); h = [i for i, l in enumerate(L) if l.startswith("#SpT")]; cols = L[h[0]].replace("#", "").split(); seq = []
    def num(x):
        try: return float(x.rstrip(":"))
        except Exception: return np.nan
    for l in L[h[0] + 1:h[1]]:
        p = l.split()
        if len(p) < len(cols) - 1 or not re.match(r"^[KMLT]\d", p[0]): continue
        r = dict(zip(cols, p)); seq.append(dict(spt=r["SpT"].replace("V", ""), Teff=num(r["Teff"]), R=num(r["R_Rsun"]), MG=num(r["M_G"]), G_RP=num(r["G-Rp"]), BP_RP=num(r["Bp-Rp"]), MJ=num(r["M_J"]), JH=num(r["J-H"]), HK=num(r["H-Ks"]), MK=num(r["M_Ks"]), KW1=num(r["Ks-W1"]), W12=num(r["W1-W2"]), Msun=num(r["Msun"])))
    s = pd.DataFrame(seq); s = s[np.isfinite(s.MJ) & np.isfinite(s.MK) & np.isfinite(s.MG) & np.isfinite(s.G_RP)].reset_index(drop=True); s["MH"] = np.where(np.isfinite(s.JH), s.MJ - s.JH, s.MK + s.HK); s["W12_tabulated"] = np.isfinite(s.W12); s["W12"] = s.W12.ffill().bfill(); s["KW1"] = s.KW1.ffill().bfill(); return s   # W1-W2 is not tabulated for every type: the nearest tabulated value along the sequence is used
LAM = dict(G=wm.PIVOT["G"], RP=wm.PIVOT["RP"], BP=wm.PIVOT["BP"], J=wm.PIVOT["J2"], H=wm.PIVOT["H2"], K=wm.PIVOT["K2"])
def _ip(l, l1, f1, l2, f2): return float(np.exp(np.log(f1) + np.log(l / l1) / np.log(l2 / l1) * (np.log(f2) - np.log(f1))))
def comp10(s):
    """dwarf of the mean sequence at 10 pc: nJy in Gaia, Roman (as in the entry's two-component fit) and WISE bands (empirical colours)"""
    fJ, fH, fK = [float(ab2njy(M + wm.V2AB[b])) for M, b in ((s.MJ, "J2"), (s.MH, "H2"), (s.MK, "K2"))]; fG = float(ab2njy(s.MG + wm.V2AB["G"])); fR = float(ab2njy(s.MG - s.G_RP + wm.V2AB["RP"]))
    c = dict(G=fG, RP=fR, f062=fG, f087=_ip(PIV["f087"], LAM["RP"], fR, LAM["J"], fJ), f106=_ip(PIV["f106"], LAM["RP"], fR, LAM["J"], fJ), f129=fJ, f146=_ip(PIV["f146"], LAM["J"], fJ, LAM["H"], fH), f158=fH, f184=_ip(PIV["f184"], LAM["H"], fH, LAM["K"], fK), f213=fK, J2=fJ, H2=fH, K2=fK)
    c["BP"] = float(ab2njy(s.MG - s.G_RP + s.BP_RP + wm.V2AB["BP"])) if np.isfinite(s.BP_RP) else np.nan
    w1 = s.MK - s.KW1 if np.isfinite(s.KW1) else np.nan; c["W1"] = float(ab2njy(w1 + wm.V2AB["W1"])) if np.isfinite(w1) else np.nan; c["W2"] = float(ab2njy(w1 - s.W12 + wm.V2AB["W2"])) if np.isfinite(w1) and np.isfinite(s.W12) else np.nan
    return c
def roman_data(i):
    """Roman fluxes on the white-dwarf ensemble scale with the errors of the entry's two-component fit; Gaia fluxes"""
    st = pickle.load(open("work/wd/excess_state.pkl", "rb")); C = st["C"]; o = st["objs"][i]; d = {}; e = {}
    for b in ALLF:
        if b in o["flux"]:
            f = o["flux"][b] / np.exp(const_get(C, "delta", b, "fit", 0.0)); sy = 0.02 if b in ANCH else max(0.03, const_get(C, "sys", b, "fit", 0.03)); d[b] = f; e[b] = f * np.hypot(o["err"][b] / o["flux"][b], sy)
    g = {b: (o["gaia"][b][0], np.hypot(o["gaia"][b][1], 0.01 * o["gaia"][b][0])) for b in ("BP", "G", "RP") if b in o["gaia"]}
    return d, e, g, o["w"]
def tsv_rows(path):
    if not os.path.exists(path): return pd.DataFrame()
    L = [l for l in open(path).read().split("\n") if l and not l.startswith("#")]
    if len(L) < 4: return pd.DataFrame()
    return pd.DataFrame([dict(zip(L[0].split("\t"), [x.strip() for x in l.split("\t")])) for l in L[3:] if "\t" in l])
def fnum(x):
    try: return float(x)
    except Exception: return np.nan
def observed(i):
    """photometry not used in any fit: list of dict(band, survey, njy, err, note); magnitudes converted to AB then nJy"""
    R = FU + "/raw/%d" % i; out = []
    def add(band, survey, mag_ab, emag, note=""):
        m_ = re.search(r"r=([0-9.]+)", note)
        if m_ and float(m_.group(1)) > 1.5: return          # catalogue row further than 1.5 arcsec: not this object
        if np.isfinite(mag_ab) and np.isfinite(emag) and emag > 0 and mag_ab > 0: f = float(ab2njy(mag_ab)); out.append(dict(band=band, survey=survey, njy=f, err=f * emag * 0.4 * np.log(10), mag_ab=mag_ab, emag=emag, note=note))
    if os.path.exists(R + "/sdss_phot.csv"):
        s = pd.read_csv(R + "/sdss_phot.csv", comment="#")
        if len(s) and "mode" in s:
            s = s[s["mode"] == 1] if (s["mode"] == 1).any() else s; s = s.iloc[0]
            for b, off in (("u", -0.04), ("g", 0.0), ("r", 0.0), ("i", 0.0), ("z", 0.02)): add(b + "S", "SDSS DR17 psfMag", s["psfMag_" + b] + off, s["psfMagErr_" + b], "clean=%s mjd=%s" % (s.get("clean"), s.get("mjd")))
    if os.path.exists(R + "/ps1_mean.csv"):
        try: p = pd.read_csv(R + "/ps1_mean.csv")
        except Exception: p = pd.DataFrame()
        if len(p):
            p = p.sort_values("nDetections", ascending=False).iloc[0]
            for b in "grizy":
                m, e, n = p.get(b + "MeanPSFMag", np.nan), p.get(b + "MeanPSFMagErr", np.nan), p.get("n" + b, 0); add(b + "P", "Pan-STARRS DR2 mean PSF", m if m > 0 else np.nan, e if e > 0 else np.nan, "n=%s" % n)
    g = tsv_rows(R + "/viz_galex_guvcat.tsv")
    if len(g):
        g = g.iloc[0]; add("FUV", "GALEX GUVcat", fnum(g.get("FUVmag")), fnum(g.get("e_FUVmag")), "r=%s" % g.get("_r")); add("NUV", "GALEX GUVcat", fnum(g.get("NUVmag")), fnum(g.get("e_NUVmag")), "r=%s" % g.get("_r"))
    u = tsv_rows(R + "/viz_unwise.tsv")
    if len(u):
        u = u.iloc[0]
        for b, k in (("W1", "FW1"), ("W2", "FW2")):
            f, e = fnum(u.get(k)), fnum(u.get("e_" + k))
            if np.isfinite(f) and f > 0 and np.isfinite(e): add(b, "unWISE", 22.5 - 2.5 * np.log10(f) + wm.V2AB[b], 2.5 / np.log(10) * e / f, "r=%s" % u.get("_r"))
    c = tsv_rows(R + "/viz_catwise.tsv")
    if len(c):
        c = c.iloc[0]
        for b, k in (("W1", "W1mproPM"), ("W2", "W2mproPM")): add(b, "CatWISE2020", fnum(c.get(k)) + wm.V2AB[b], fnum(c.get("e_" + k)), "r=%s" % c.get("_r"))
    a = tsv_rows(R + "/viz_allwise.tsv")
    if len(a):
        a = a.iloc[0]
        for b, k in (("W1", "W1mag"), ("W2", "W2mag")): add(b, "AllWISE", fnum(a.get(k)) + wm.V2AB[b], fnum(a.get("e_" + k)), "r=%s" % a.get("_r"))
    if os.path.exists(R + "/desi_coadd.npz"):
        z = np.load(R + "/desi_coadd.npz", allow_pickle=True)
        for b, k in (("gS", "fm_FLUX_G"), ("rS", "fm_FLUX_R"), ("zS", "fm_FLUX_Z")):
            if k in z and float(z[k]) > 0: add(b, "Legacy Survey (DESI fibre map; BASS/MzLS filter, compared with the SDSS band)", 22.5 - 2.5 * np.log10(float(z[k])), 0.03, "no error in the fibre map: 0.03 mag assumed")
    return out

def wdflux(T, logg, av, band): return njy(LG, redden(LG, koester(T, logg), av), band.upper() if band.startswith("f") else band)
def roman_only_fit(i, T, logg):
    """rule F1: white dwarf at fixed (T, log g) with a free scale S = (R/d)^2 plus a dwarf of the mean sequence with a free scale D = (10 pc / d)^2, Roman filters only"""
    from scipy.optimize import nnls
    d, e, gaia, w = roman_data(i); av = float(np.nan_to_num(w.get("meanAV", 0.0))); seq = sequence(); bands = [b for b in ALLF if b in d]; dat = np.array([d[b] for b in bands]); sig = np.array([e[b] for b in bands])
    wv = np.array([wdflux(T, logg, av, b) for b in bands]); rows = []
    for s in seq.itertuples():
        c = comp10(s); v = np.array([c[b] for b in bands]); x, rn = nnls(np.column_stack([wv, v]) / sig[:, None], dat / sig); rows.append(dict(spt=s.spt, chi2=rn ** 2, S=x[0], D=x[1], Teff=s.Teff, f158_dwarf=x[1] * c["f158"]))
    x0, rn0 = nnls((wv / sig)[:, None], dat / sig); F = pd.DataFrame(rows); best = F.loc[F.chi2.idxmin()]
    return dict(best=best, table=F, wd_only=dict(chi2=float(rn0 ** 2), S=float(x0[0])), bands=bands, av=av, w=w)
def dwarf_spectrum_at_earth(Teff, f158_njy, av):
    """BT-Settl spectrum (vacuum A, erg/s/cm2/A at Earth) whose synthetic F158 flux is f158_njy"""
    lam, f = btsettl(float(Teff)); f = redden(lam, f, av); return lam, f * f158_njy / njy(lam, f, "F158")
