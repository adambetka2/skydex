"""C3 of RULES_C, frame lists: public ground-based images that could hold SH-R1020-007 between 2015 and 2026.
The distant orbit families (T, B) stay inside RA 133-158, Dec 7-17.5 over these years; frames are listed for that region and
tested against the clouds afterwards (C4).
  noirlab : NOIRLab Astro Data Archive, DECam science exposures (pipeline-calibrated 'instcal' files) with centre in the box, per year.
  cadc    : CADC CAOM TAP, CFHT and Subaru image planes whose footprint intersects the box, per year.
  ssois   : CADC Solar System Object Image Search, by orbital elements, for representative orbits of B and T (quantile grids in
            topocentric distance and line-of-sight velocity), with a control: for every returned image the service's own position
            of the orbit is compared with this project's two-body prediction; and one known object by name on a night known to exist.
Anonymous read-only GET/POST queries, one at a time per host, generic client name; every request is logged.
  ssois_mc: the same service used as a footprint test for 180 random samples of B and T (no tolerance).
usage: C3_frames.py [noirlab|cadc|ssois|ssois_mc ...] -> work/satellite/C/frames_decam.csv, frames_cadc.csv, frames_ssois.csv, ssois_orbits.csv, C3_queries.log"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import sys, io, time, numpy as np, pandas as pd, requests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import clib
from astropy.time import Time
W = "work/satellite/C"; OBJ = "SH-R1020-007"; UA = {"User-Agent": "archive-coverage-check/1.0"}; LOG = open(W + "/C3_queries.log", "a"); what = sys.argv[1:] or ["noirlab", "cadc", "ssois"]
RA0, RA1, DEC0, DEC1 = 131.5, 159.0, 5.5, 19.0          # box of frame centres: the region of T and B plus 1.5 deg for the largest field
def log(*a): LOG.write(time.strftime("%Y-%m-%dT%H:%M:%S", time.gmtime()) + " | " + " | ".join(str(x) for x in a) + "\n"); LOG.flush()

def noirlab():
    fields = ["archive_filename", "instrument", "proc_type", "prod_type", "ifilter", "exposure", "dateobs_min", "caldat", "proposal", "release_date", "ra_center", "dec_center", "md5sum", "filesize", "seeing", "depth", "OBJECT"]; rows = []
    for y in range(2012, 2027):
        for half in ((1, 6), (7, 12)):
            js = {"outfields": fields[:-1], "search": [["ra_center", RA0, RA1], ["dec_center", DEC0, DEC1], ["caldat", "%d-%02d-01" % (y, half[0]), "%d-%02d-%d" % (y, half[1], 30 if half[1] == 6 else 31)], ["instrument", "decam"], ["prod_type", "image"], ["obs_type", "object"], ["proc_type", "instcal"]]}
            j = None
            for attempt in range(4):
                try:
                    t0 = time.time(); r = requests.post("https://astroarchive.noirlab.edu/api/adv_search/find/?rectype=file&limit=200000", json=js, headers=UA, timeout=600); j = r.json(); break
                except Exception as e: j = None; time.sleep(5)
            n = len(j) - 1 if isinstance(j, list) else -1; log("noirlab", y, half, r.status_code if j is not None else "FAILED", n, "%.1fs" % (time.time() - t0)); print("noirlab", y, half, n, flush=True)
            if n > 0: rows.append(pd.DataFrame(j[1:]))
            time.sleep(1.0)
    d = pd.concat(rows, ignore_index=True); d.to_csv(W + "/frames_decam_raw.csv", index=False); bad = d.dateobs_min.isna(); print("rows without a start time (dropped):", int(bad.sum())); d = d[~bad].copy()
    d["mjd"] = Time([x.replace("Z", "") for x in d.dateobs_min], format="isot").mjd
    d.drop_duplicates("md5sum").to_csv(W + "/frames_decam.csv", index=False); print("DECam files:", len(d), "exposures:", d.dateobs_min.nunique())

def cadc():
    base = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"; rows = []; poly = "POLYGON('ICRS', %.2f,%.2f, %.2f,%.2f, %.2f,%.2f, %.2f,%.2f)" % (RA0, DEC0, RA1, DEC0, RA1, DEC1, RA0, DEC1)
    for y in range(2012, 2027):
        m0 = Time("%d-01-01" % y).mjd; m1 = Time("%d-01-01" % (y + 1)).mjd
        q = ("SELECT o.collection, o.instrument_name, o.observationID, o.type, o.proposal_id, o.target_name, p.energy_bandpassName, p.time_bounds_lower, p.time_bounds_upper, p.time_exposure, p.calibrationLevel, p.dataRelease, p.productID, "
             "COORD1(CENTROID(p.position_bounds)) AS ra, COORD2(CENTROID(p.position_bounds)) AS dec, AREA(p.position_bounds) AS area FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID=p.obsID "
             "WHERE INTERSECTS(%s, p.position_bounds)=1 AND p.time_bounds_lower BETWEEN %.3f AND %.3f AND o.collection IN ('CFHT','SUBARU') AND p.dataProductType='image' AND p.time_exposure >= 30 AND o.intent='science'") % (poly, m0, m1)
        d = None
        for attempt in range(3):
            try:
                t0 = time.time(); r = requests.post(base, data=dict(LANG="ADQL", FORMAT="csv", QUERY=q), headers=UA, timeout=900)
                if r.status_code == 200 and not r.text.lstrip().startswith("<"): d = pd.read_csv(io.StringIO(r.text)); break
            except Exception as e: pass
            time.sleep(5)
        log("cadc", y, r.status_code if d is not None else "FAILED", -1 if d is None else len(d), "%.1fs" % (time.time() - t0)); print("cadc", y, -1 if d is None else len(d), flush=True)
        if d is not None and len(d): rows.append(d)
        time.sleep(1.0)
    d = pd.concat(rows, ignore_index=True).drop_duplicates(["collection", "observationID", "productID"]); d.to_csv(W + "/frames_cadc.csv", index=False); print("CADC planes:", len(d), d.groupby(["collection", "instrument_name"]).size().to_dict())

def ssois():
    url = "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/ssosclf.pl"; ep = Time("2026-10-24", scale="tt"); orbs = []; out = []
    for tag, nq in (("B", (4, 3)), ("T", (6, 4))):
        c = dict(np.load("%s/%s_cloud_%s.npz" % (W, OBJ, tag))); qr = np.quantile(c["rho"], (np.arange(nq[0]) + 0.5) / nq[0])
        for a_ in qr:
            m = np.abs(c["rho"] - a_) < 0.03 * a_; qd = np.quantile(c["rd"][m], (np.arange(nq[1]) + 0.5) / nq[1])
            for b_ in qd:
                k = np.where(m)[0][np.argmin(np.abs(c["rd"][m] - b_))]; r, v = clib.kepler(c["r"][k], c["v"][k], ep.utc.mjd - c["temit"][k]); el = clib.kep_elements(r, v)
                orbs.append(dict(set=tag, k=int(k), rho=float(c["rho"][k]), rd=float(c["rd"][k]), a=el[0][0], e=el[1][0], i=el[2][0], node=el[3][0], peri=el[4][0], M=el[5][0], rx=r[0, 0], ry=r[0, 1], rz=r[0, 2], vx=v[0, 0], vy=v[0, 1], vz=v[0, 2]))
    O = pd.DataFrame(orbs); O["epoch"] = "2026-10-24"; O.to_csv(W + "/ssois_orbits.csv", index=False)
    def get(p, lab):
        for attempt in range(3):
            try:
                t0 = time.time(); r = requests.get(url, params=p, headers=UA, timeout=900)
                if r.status_code == 200 and r.text.startswith("Image"): log("ssois", lab, 200, len(r.text.splitlines()) - 1, "%.1fs" % (time.time() - t0)); return pd.read_csv(io.StringIO(r.text), sep="\t")
                log("ssois", lab, r.status_code, r.text[:120].replace("\n", " "))
            except Exception as e: log("ssois", lab, "EXC", repr(e)[:120])
            time.sleep(10)
        return None
    # control by name: 2021 TK192 on the Neptune night reduced earlier in this project (frames known to exist)
    d = get(dict(lang="en", object="2021 TK192", search="bynameCADC", epoch1="2025 10 11", epoch2="2025 10 14", eellipse="", eunits="arcseconds", extres="no", xyres="no", format="tsv"), "control name 2021 TK192")
    print("control by name: %s rows; DECam 'NepMoons' rows %s" % (None if d is None else len(d), None if d is None else int((d["Image_target"] == "NepMoons").sum())), flush=True)
    for o in O.itertuples():
        p = dict(lang="en", search="orbel", epoch=o.epoch, a="%.8f" % o.a, e="%.8f" % o.e, i="%.6f" % o.i, longi="%.6f" % o.node, peri="%.6f" % o.peri, anom="%.6f" % o.M, epoch1="2012 01 01", epoch2="2026 12 08", eellipse="20", eunits="arcminutes", extres="no", xyres="no", format="tsv")
        d = get(p, "orbit %s %d" % (o.set, o.k)); time.sleep(2.0)
        if d is None: print("orbit", o.set, o.k, "FAILED", flush=True); continue
        d["set"] = o.set; d["k"] = o.k
        # control: the service's position of this orbit against the two-body prediction used here (Earth's centre)
        if len(d):
            R, Vv = clib.earth_helio(d.MJD.values); r0 = np.array([[o.rx, o.ry, o.rz]]); v0 = np.array([[o.vx, o.vy, o.vz]]); pr = []
            for t, Rk, Vk in zip(d.MJD.values, R, Vv): ra, dec, *_ = clib.predict(r0, v0, np.array([ep.utc.mjd]), t, Rk, Vk); pr.append((ra[0], dec[0]))
            pr = np.array(pr); d["own_ra"] = pr[:, 0]; d["own_dec"] = pr[:, 1]; d["own_minus_service_arcsec"] = clib.sep_deg(d.Object_RA.values, d.Object_Dec.values, pr[:, 0], pr[:, 1]) * 3600
        out.append(d); print("orbit %s %d (rho %.1f): %d images; own prediction minus the service's: median %.1f, max %.1f arcsec" % (o.set, o.k, o.rho, len(d), d.own_minus_service_arcsec.median() if len(d) else np.nan, d.own_minus_service_arcsec.max() if len(d) else np.nan), flush=True)
    if out: pd.concat(out, ignore_index=True).to_csv(W + "/frames_ssois.csv", index=False)
def ssois_mc():
    """Monte-Carlo use of the service's own footprint test: random samples of T (120) and B (60), no tolerance; a frame's
    covered fraction of a family is the share of that family's samples whose position at the frame's time falls on it."""
    url = "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/ssosclf.pl"; ep = Time("2026-10-24", scale="tt"); rng = np.random.default_rng(20261213); out = []; orbs = []
    done = pd.read_csv(W + "/frames_ssois_mc.csv") if os.path.exists(W + "/frames_ssois_mc.csv") else None
    for tag, n in (("B", 60), ("T", 120)):
        c = dict(np.load("%s/%s_cloud_%s.npz" % (W, OBJ, tag))); kk = rng.choice(len(c["rho"]), n, replace=False, p=c["w"] / c["w"].sum())
        for k in kk:
            r, v = clib.kepler(c["r"][k], c["v"][k], ep.utc.mjd - c["temit"][k]); el = clib.kep_elements(r, v); orbs.append(dict(set=tag, k=int(k), rho=float(c["rho"][k]), a=el[0][0], e=el[1][0], i=el[2][0], node=el[3][0], peri=el[4][0], M=el[5][0]))
    O = pd.DataFrame(orbs); O["epoch"] = "2026-10-24"; O.to_csv(W + "/ssois_mc_orbits.csv", index=False); nfail = 0
    for o in O.itertuples():
        p = dict(lang="en", search="orbel", epoch=o.epoch, a="%.8f" % o.a, e="%.8f" % o.e, i="%.6f" % o.i, longi="%.6f" % o.node, peri="%.6f" % o.peri, anom="%.6f" % o.M, epoch1="2012 01 01", epoch2="2026 12 08", eellipse="", eunits="arcseconds", extres="no", xyres="no", format="tsv"); d = None
        for attempt in range(3):
            try:
                t0 = time.time(); r = requests.get(url, params=p, headers=UA, timeout=900)
                if r.status_code == 200 and r.text.startswith("Image"): d = pd.read_csv(io.StringIO(r.text), sep="\t"); log("ssois-mc", o.set, o.k, 200, len(d), "%.1fs" % (time.time() - t0)); break
                log("ssois-mc", o.set, o.k, r.status_code, r.text[:100].replace("\n", " "))
            except Exception as e: log("ssois-mc", o.set, o.k, "EXC", repr(e)[:100])
            time.sleep(10)
        time.sleep(2.0)
        if d is None: nfail += 1; continue
        d["set"] = o.set; d["k"] = o.k; out.append(d.drop(columns=["Datalink"]))
    D = pd.concat(out, ignore_index=True); D.to_csv(W + "/frames_ssois_mc.csv", index=False); print("ssois-mc: %d orbits asked, %d failed, %d rows, %d images" % (len(O), nfail, len(D), D.Image.nunique()))
for w in what: dict(noirlab=noirlab, cadc=cadc, ssois=ssois, ssois_mc=ssois_mc)[w]()
