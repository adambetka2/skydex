"""Helpers for the dispersed (grism, prism) Level-2 exposures of the Roman public release: range reads of chosen arrays of a _cal.asdf,
the detector WCS, frames cached as float16 with flagged pixels set to NaN."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import re, struct, warnings, numpy as np, requests
warnings.simplefilter("ignore")
B = "https://stpubdata.s3.amazonaws.com/"; W = "work/muse_grism/spec/"
import threading
_tls = threading.local()
def sess():
    if getattr(_tls, "s", None) is None: _tls.s = requests.Session(); _tls.s.headers["User-Agent"] = "astro-catalog-client/1.0"
    return _tls.s
def rng(key, a, b, tries=6):
    err = None
    for k in range(tries):
        try:
            r = sess().get(B + key, headers={"Range": "bytes=%d-%d" % (a, b)}, timeout=900)
            if r.status_code in (200, 206): return r.content
            err = IOError("status %d" % r.status_code)
        except Exception as e: err = e
    raise err
def key_of(exp): return "roman/public/%d/L2/%s_cal.asdf" % (int(exp[1:6]), exp)
def _decomp(raw, comp, dsize):
    import lz4.block
    if comp == "lz4":
        buf = bytearray(); j = 0
        while j < len(raw):
            n = struct.unpack(">I", raw[j:j + 4])[0]; j += 4; buf += lz4.block.decompress(raw[j:j + n]); j += n
        return bytes(buf[:dsize])
    if comp != "": raise RuntimeError("compression %r" % comp)
    return raw
def fetch_raw(exp, names=("data", "dq")):
    """download the stored (still compressed) blocks of the arrays `names` of a cal file to work/highz/spec/raw/ without decoding them
    (network only); returns the path of the small json that describes them"""
    import json
    key = key_of(exp); os.makedirs(W + "raw", exist_ok=True); jf = W + "raw/%s.json" % exp
    if os.path.exists(jf): return jf
    tail = sess().get(B + key, headers={"Range": "bytes=-4096"}, timeout=300).content
    i = tail.find(b"#ASDF BLOCK INDEX"); offs = [int(x) for x in re.findall(rb"\n- (\d+)", tail[i:])]
    head = rng(key, 0, min(offs[0] + 10, 600000)).decode("latin1"); info = {}
    for nm in names:
        m = re.search(r"\n  %s: !core/ndarray-[\d.]+\n((?:    .*\n)+)" % nm, head).group(1)
        blk = int(re.search(r"source: (\d+)", m).group(1)); dt = re.search(r"datatype: (\w+)", m).group(1); shp = [int(v) for v in re.search(r"shape: \[([\d, ]+)\]", m).group(1).split(",")]
        o = offs[blk]; h = rng(key, o, o + 53); assert h[:4] == b"\xd3BLK"; hs = struct.unpack(">H", h[4:6])[0]; flags, comp, alloc, used, dsize = struct.unpack(">I4sQQQ", h[6:38])
        raw = rng(key, o + 6 + hs, o + 6 + hs + used - 1); assert len(raw) == used
        open(W + "raw/%s.%s.bin" % (exp, nm), "wb").write(raw); info[nm] = dict(dtype=dt, shape=shp, comp=comp.rstrip(b"\x00").decode(), dsize=dsize)
    def val(p, cast=str):
        m = re.search(p, head)
        try: return cast(m.group(1))
        except Exception: return None
    info["meta"] = dict(start=val(r"start_time: !time/time-[\d.]+ (\S+)"), exptime=val(r"effective_exposure_time: ([-\d.eE+]+)", float), element=val(r"optical_element: (\w+)"),
                        roll_ref=val(r"roll_ref: ([-\d.eE+]+)", float), quality=val(r"engineering_quality: (\w+)"))
    json.dump(info, open(jf + ".tmp", "w")); os.replace(jf + ".tmp", jf); return jf
def convert_raw(exp):
    """decode the downloaded blocks of one exposure into the float16 frame (flagged pixels NaN) and delete the raw blocks"""
    import json
    jf = W + "raw/%s.json" % exp; info = json.load(open(jf)); a = {}
    for nm in ("data", "dq"):
        i = info[nm]; a[nm] = np.frombuffer(_decomp(open(W + "raw/%s.%s.bin" % (exp, nm), "rb").read(), i["comp"], i["dsize"]), dtype=np.dtype(i["dtype"]).newbyteorder("<")).reshape(i["shape"])
    d = np.array(a["data"], np.float32); bad = a["dq"] != 0; d[bad] = np.nan; f = frame_path(exp); os.makedirs(W + "frames", exist_ok=True)
    np.savez(f + ".tmp.npz", data=d.astype(np.float16), dqfrac=float(bad.mean()), **{k: (v if v is not None else "") for k, v in info["meta"].items()}); os.replace(f + ".tmp.npz", f)
    for nm in ("data", "dq"): os.remove(W + "raw/%s.%s.bin" % (exp, nm))
    os.remove(jf); return f
def frame_path(exp): return W + "frames/%s.npz" % exp
def fetch_frame(exp):
    """download and decode one frame (data in DN/s as float16, dq != 0 set to NaN)"""
    if not os.path.exists(frame_path(exp)): fetch_raw(exp); convert_raw(exp)
    return frame_path(exp)
def load_frame(exp):
    z = np.load(frame_path(exp), allow_pickle=False); return z["data"].astype(np.float32), {k: z[k].item() for k in z.files if k != "data"}
_w = {}
def wcs_of(exp):
    import asdf
    if exp not in _w:
        f = W + "wcs/%s_wcs.asdf" % exp
        if not os.path.exists(f):
            os.makedirs(W + "wcs", exist_ok=True); r = sess().get(B + "roman/public/%d/L2/%s_wcs.asdf" % (int(exp[1:6]), exp), timeout=120); r.raise_for_status(); open(f, "wb").write(r.content)
        t = asdf.open(f)["roman"]; _w[exp] = t["wcs_l2"] if "wcs_l2" in t else t["meta"]["wcs"]
    return _w[exp]
def background(d, box=128):
    """smooth background: median in boxes of `box` px (after one 3-sigma clip per box), bilinear interpolation"""
    from scipy.ndimage import zoom
    H, Wd = d.shape; ny, nx = H // box, Wd // box; c = d[:ny * box, :nx * box].reshape(ny, box, nx, box).transpose(0, 2, 1, 3).reshape(ny, nx, -1)
    med = np.nanmedian(c, axis=2); sd = 1.4826 * np.nanmedian(np.abs(c - med[..., None]), axis=2); c = np.where(np.abs(c - med[..., None]) < 3 * sd[..., None], c, np.nan); med = np.nanmedian(c, axis=2)
    med = np.where(np.isfinite(med), med, np.nanmedian(med)); return zoom(med, (H / ny, Wd / nx), order=1, mode="nearest")[:H, :Wd]

# ---- reference tables (RomanSpaceTelescope/roman-technical-information, fetched to work/highz/ext/rti/) and the wavelength scale
RTI = "work/muse_grism/ext/rti/"; _ref = {}
def aeff(sca, element):
    """pre-launch effective area (m^2) of detector `sca` for the grism first order or the prism, as a function of wavelength in nm"""
    import pandas as pd
    k = (int(sca), element)
    if k not in _ref:
        T = pd.read_csv(RTI + "Roman_effarea_v8_SCA%02d_20240301.ecsv" % int(sca), comment="#", skipinitialspace=True); T.columns = [c.strip() for c in T.columns]
        _ref[k] = (T["Wave"].to_numpy("f8") * 1000.0, T["Grism_1stOrder" if element == "GRISM" else "Prism"].to_numpy("f8"))
    return _ref[k]
def prism_table():
    import pandas as pd
    if "pd" not in _ref:
        T = pd.read_csv(RTI + "Spectroscopy_Dispersion_WFI_prism_dispersion.ecsv", comment="#"); lam = T.p_mean_lam.to_numpy("f8"); D = T.p_dispersion.to_numpy("f8")
        P = np.concatenate([[0], np.cumsum(0.5 * (1 / D[1:] + 1 / D[:-1]) * np.diff(lam))])          # pixels from the first tabulated wavelength at the tabulated dispersion
        _ref["pd"] = (lam, D, P)
    return _ref["pd"]
LREF = dict(GRISM=1000.0, PRISM=800.0)           # reference wavelength (nm) whose row offset t_ref is fitted
def lam_of_t(element, t, t_ref, k):
    """wavelength (nm) at row offset t = y - y0 of the undispersed position.  GRISM: linear, lam = 1000 + k (t - t_ref), k in nm/px
    (wavelength increases with y).  PRISM: the tabulated field-centre dispersion scaled by k, wavelength DEcreasing with y:
    pixels from 800 nm = (P(lam) - P(800)) / k = -(t - t_ref)."""
    t = np.asarray(t, float)
    if element == "GRISM": return 1000.0 + k * (t - t_ref)
    lam, D, P = prism_table(); p800 = np.interp(800.0, lam, P); return np.interp(p800 - k * (t - t_ref), P, lam, left=np.nan, right=np.nan)
def dlam_dt(element, t, t_ref, k):
    if element == "GRISM": return np.full(np.shape(t), float(k))
    lam, D, P = prism_table(); return k * np.interp(lam_of_t(element, t, t_ref, k), lam, D)
PIV = dict(m_f106=1057.0, m_f129=1290.0, m_f158=1575.0, m_f184=1839.0)          # nm, pivot wavelengths used for the log-log SED through the catalogue magnitudes
def fnu_njy(mags, lam):
    """f_nu (nJy) at wavelengths lam (nm): log-log interpolation through the finite catalogue magnitudes, flat outside"""
    pts = sorted((PIV[k], 10 ** (-0.4 * (v - 31.4))) for k, v in mags.items() if k in PIV and np.isfinite(v))
    if not pts: return np.full(np.shape(lam), np.nan)
    return np.exp(np.interp(np.log(lam), np.log([a for a, b in pts]), np.log([b for a, b in pts])))
PHOT = 1e-35 / 6.62607015e-34          # photons s-1 per (nJy x m^2 x dlam/lam)
def model_rate(element, sca, mags, t, t_ref, k):
    """predicted photon rate per row (photons/s) of a source with catalogue magnitudes `mags` at row offsets t"""
    lam = lam_of_t(element, t, t_ref, k); w, a = aeff(sca, element); ok = np.isfinite(lam)
    out = np.zeros(np.shape(t)); out[ok] = PHOT * fnu_njy(mags, lam[ok]) * np.interp(lam[ok], w, a, left=0, right=0) * np.abs(dlam_dt(element, np.asarray(t, float)[ok], t_ref, k)) / lam[ok]
    return out
