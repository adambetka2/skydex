"""Follow-up data, fetched once and stored raw under work/wd/fu/raw/: Gaia DR3 row and comparison cone (ESA), ZTF light curves of the object
and of comparison stars (IRSA), Pan-STARRS DR2 detections and mean object (MAST), SDSS photometry and list of spectra (SkyServer DR17),
spectra (SDSS SAS), GALEX, unWISE, CatWISE, AllWISE, UKIDSS, UHS, LAMOST rows (VizieR CfA mirror). usage: f01_fetch.py <iwd> [what ...]"""
import sys; sys.path.insert(0, "code/wd/fu")
from fulib import *
from wdq import tap, GAIA_TAP
i = int(sys.argv[1]); what = sys.argv[2:] or ["gaia", "ztf", "ps1", "sdss", "viz"]; T = target_table(); t = T.loc[i]; ra, dec = float(t.ra), float(t.dec); gid = str(t.gaia); R = FU + "/raw/%d" % i; os.makedirs(R, exist_ok=True)
def save(name, txt):
    if txt is not None: open(R + "/" + name, "w" if isinstance(txt, str) else "wb").write(txt)
    return txt is not None
if "gaia" in what:
    g, _ = tap(GAIA_TAP, "SELECT source_id, ra, dec, pmra, pmdec, parallax, parallax_error, ruwe, astrometric_excess_noise, astrometric_excess_noise_sig, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, phot_g_mean_mag, phot_g_n_obs, phot_g_mean_flux_over_error, phot_bp_mean_mag, phot_rp_mean_mag, phot_bp_rp_excess_factor, phot_variable_flag, has_epoch_photometry, non_single_star FROM gaiadr3.gaia_source WHERE source_id = %s" % gid, tag="fu gaia row %d" % i)
    g.to_csv(R + "/gaia_row.csv", index=False); G = float(g.phot_g_mean_mag.iloc[0])
    c, _ = tap(GAIA_TAP, "SELECT source_id, ra, dec, phot_g_mean_mag, phot_g_n_obs, phot_g_mean_flux_over_error, bp_rp, ruwe FROM gaiadr3.gaia_source WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', %.6f, %.6f, 1.5)) AND phot_g_mean_mag BETWEEN %.3f AND %.3f" % (ra, dec, G - 0.3, G + 0.3), tag="fu gaia comparison cone %d" % i)
    c.to_csv(R + "/gaia_cone.csv", index=False); print("gaia row and cone:", len(g), len(c))
ZT = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
def ztf(r, d, name, bands=("g", "r", "i")):
    """one request per band (a request without BANDNAME timed out three times at 300 s for the lead object, whose field has thousands of epochs); an existing file is reused"""
    if os.path.exists(R + "/" + name) and os.path.exists(R + "/" + name + ".status") and open(R + "/" + name + ".status").read().startswith("bands failed: 0"): return pd.read_csv(R + "/" + name) if os.path.getsize(R + "/" + name) > 5 else pd.DataFrame()
    parts = []
    for bnd in bands:
        txt = get(ZT, params=dict(POS="CIRCLE %.6f %.6f %.6f" % (r, d, 2.0 / 3600), BANDNAME=bnd, FORMAT="csv"), tag="fu ztf %s band %s" % (name, bnd), timeout=400, retries=1)
        if txt is None: parts.append(None); continue
        if len(txt) > 300: parts.append(pd.read_csv(io.StringIO(txt)))
    ok = [x for x in parts if x is not None]
    if any(x is None for x in parts) and not ok: return None
    z = pd.concat(ok, ignore_index=True) if ok else pd.DataFrame(); z.to_csv(R + "/" + name, index=False); open(R + "/" + name + ".status", "w").write("bands failed: %d of %d (%s)\n" % (sum(x is None for x in parts), len(bands), " ".join(bands))); return z
if "ztf" in what:
    z = ztf(ra, dec, "ztf_target.csv")
    if z is None or not len(z): print("ZTF: no light curve")
    else:
        zz = z[z.catflags == 0]; print("ZTF target:", zz.groupby(["filtercode", "field", "ccdid", "qid"]).size().to_dict())
        ref = "zr" if (zz.filtercode == "zr").sum() >= 30 else "zg"; k = zz[zz.filtercode == ref].groupby(["field", "ccdid", "qid"]).size().idxmax(); mt = zz[(zz.filtercode == ref) & (zz.field == k[0]) & (zz.ccdid == k[1]) & (zz.qid == k[2])]; mmed = float(mt.mag.median()); nt = len(mt)
        c = pd.read_csv(R + "/gaia_cone.csv"); c = c[c.source_id.astype(str) != gid].copy(); c["d"] = np.hypot((c.ra - ra) * np.cos(np.radians(dec)), c.dec - dec); c = c.sort_values("d"); c = c[c.d > 10 / 3600]; got = []; tried = 0
        from concurrent.futures import ThreadPoolExecutor
        cand = list(c.itertuples()); pos = 0
        while len(got) < 20 and tried < 150 and pos < len(cand):
            batch = cand[pos:pos + 3]; pos += 3; tried += len(batch)                     # at most 3 requests to this host at a time
            with ThreadPoolExecutor(3) as ex: outs = list(ex.map(lambda r_: ztf(r_.ra, r_.dec, "ztf_cmp_%s.csv" % r_.source_id, bands=("g", "r")), batch))
            for r_, zc in zip(batch, outs):
                if zc is None or not len(zc) or len(got) >= 20: continue
                q = zc[(zc.catflags == 0) & (zc.filtercode == ref) & (zc.field == k[0]) & (zc.ccdid == k[1]) & (zc.qid == k[2])]
                if len(q) >= 0.7 * nt and abs(q.mag.median() - mmed) <= 0.3: got.append(dict(source_id=str(r_.source_id), ra=r_.ra, dec=r_.dec, d_deg=r_.d, n=len(q), med=float(q.mag.median())))
        pd.DataFrame(got).to_csv(R + "/ztf_comparison.csv", index=False); json.dump(dict(ref_band=ref, field=int(k[0]), ccdid=int(k[1]), qid=int(k[2]), n_target=nt, median_mag=mmed, tried=tried, kept=len(got)), open(R + "/ztf_ref.json", "w")); print("ZTF comparison stars:", len(got), "of", tried, "tried; ref", ref, k, nt, mmed)
if "ps1" in what:
    ok = save("ps1_detections.csv", get("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv", params=dict(ra=ra, dec=dec, radius=1.5 / 3600, pagesize=5000), tag="fu ps1 dr2 detections %d" % i))
    ok2 = save("ps1_mean.csv", get("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv", params=dict(ra=ra, dec=dec, radius=1.5 / 3600, pagesize=50), tag="fu ps1 dr2 mean %d" % i))
    ok3 = save("ps1_stack.csv", get("https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/stack.csv", params=dict(ra=ra, dec=dec, radius=1.5 / 3600, pagesize=50), tag="fu ps1 dr2 stack %d" % i)); print("PS1:", ok, ok2, ok3)
SQL = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"
if "sdss" in what:
    b = "ra between %.6f and %.6f and dec between %.6f and %.6f" % (ra - 3 / 3600 / np.cos(np.radians(dec)), ra + 3 / 3600 / np.cos(np.radians(dec)), dec - 3 / 3600, dec + 3 / 3600)
    save("sdss_phot.csv", get(SQL, params=dict(cmd="select objID, ra, dec, type, mode, clean, mjd, psfMag_u, psfMag_g, psfMag_r, psfMag_i, psfMag_z, psfMagErr_u, psfMagErr_g, psfMagErr_r, psfMagErr_i, psfMagErr_z, extinction_g, flags from PhotoObjAll where " + b, format="csv"), tag="fu sdss photoobj %d" % i))
    s = get(SQL, params=dict(cmd="select specObjID, plate, mjd, fiberID, run2d, class, subClass, snMedian, survey, instrument, ra, dec, z, zWarning from SpecObjAll where " + b, format="csv"), tag="fu sdss specobj %d" % i); save("sdss_spec_list.csv", s)
    if s and "plate" in s:
        S = pd.read_csv(io.StringIO(s), comment="#"); print("SDSS spectra:", S[["plate", "mjd", "fiberID", "run2d", "class", "subClass", "snMedian", "survey"]].to_string())
        for r_ in S.itertuples():
            fn = "spec-%04d-%d-%04d.fits" % (r_.plate, r_.mjd, r_.fiberID); tree = "sdss" if str(r_.run2d) in ("26", "103", "104") else "eboss"
            ok = save(fn, get("https://data.sdss.org/sas/dr17/%s/spectro/redux/%s/spectra/lite/%04d/%s" % (tree, r_.run2d, r_.plate, fn), tag="fu sdss spectrum %s" % fn, raw=True)); print(" ", fn, ok)
    else: print("SDSS spectra: none listed", (s or "")[:200])
if "viz" in what:
    for cat, nm in (("II/335/galex_ais", "galex_guvcat"), ("II/312/ais", "galex_gr5"), ("II/363/unwise", "unwise"), ("II/365/catwise", "catwise"), ("II/328/allwise", "allwise"), ("II/319/las9", "ukidss_las9"), ("II/343/viking2", "skip"), ("II/367/uhs", "uhs"), ("V/164/dr5", "lamost_dr5"), ("V/156/dr7lrs", "lamost_dr7"), ("V/154/sdss16", "sdss16"), ("II/349/ps1", "ps1_vizier"), ("VII/292/north", "desi_ls_photoz_skip")):
        if nm.endswith("skip"): continue
        x = get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={"-source": cat, "-c": "%.6f %+.6f" % (ra, dec), "-c.rs": "4", "-out.all": "1", "-out.max": "20"}, tag="fu vizier %s %d" % (cat, i)); save("viz_%s.tsv" % nm, x)
        n = 0 if x is None else sum(1 for l in x.split("\n") if l and not l.startswith("#") and not l.startswith("-") and "\t" in l) - 2
        print("VizieR", cat, "FAILED" if x is None else "rows %d" % max(n, 0))
