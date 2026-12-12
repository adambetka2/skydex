"""Direct catalogue checks for the six pixel-pass candidates: SIMBAD
(Harvard mirror TAP), Gaia DR3 source + eclipsing-binary table (ESA TAP),
VSX (VizieR TAP), and the local OGLE-IV LMC variable tables already on disk.
Read-only, generic User-Agent, sequential (1 request at a time per host).
Every service gets a must-return control query first (Algol, a known
eclipsing binary, for the remote services; a known OGLE-LMC-ECL from the
published bycatch table for the local OGLE files). Failures are recorded
as FAILED, never as non-matches. Writes results/catalogue_checks.txt/.csv.
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vizier_copy as VZ  # tap(), now()

SIMBAD = "https://simbad.harvard.edu/simbad/sim-tap/sync"
GAIA = "https://gea.esac.archive.esa.int/tap-server/tap/sync"
R = 10.0 / 3600.0  # deg
ALGOL = (47.042226, 40.955192)
lines = []


def log(s):
    lines.append(s); print(s, flush=True)


def q(url, adql, label):
    df, status = VZ.tap(url, adql, timeout=120, retries=1)
    log(f"[{VZ.now()}] {label} -> {status} rows={0 if df is None else len(df)}")
    return df


def main():
    pv = pd.read_csv(os.path.join(ROOT, "work", "muse_occulters", "results", "pixel_vet.csv"))
    pp = pv[pv["pix_pass"] == 1].copy()
    rows = []

    # --- controls ---
    log("=== CONTROLS (must return Algol / known objects) ===")
    c = q(SIMBAD, f"SELECT TOP 10 main_id, otype, ra, dec FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ALGOL[0]},{ALGOL[1]},{R}))=1", "SIMBAD control Algol")
    log(str(c.to_string()) if c is not None else "control FAILED")
    simbad_ok = c is not None and len(c) > 0
    c = q(GAIA, f"SELECT TOP 10 source_id, ra, dec, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ALGOL[0]},{ALGOL[1]},{R}))=1", "Gaia control Algol sources")
    log(str(c.to_string()) if c is not None else "control FAILED")
    gaia_ok = c is not None and len(c) > 0
    algol_src = None
    if gaia_ok:
        # nearest source to Algol is Algol itself for the EB-table control
        d2 = (c["ra"] - ALGOL[0]) ** 2 + (c["dec"] - ALGOL[1]) ** 2
        algol_src = int(c.loc[d2.idxmin(), "source_id"])
        c2 = q(GAIA, f"SELECT source_id FROM gaiadr3.vari_eclipsing_binary WHERE source_id={algol_src}", "Gaia EB-table control for Algol source")
        log(f"Algol gaia source_id={algol_src}; in vari_eclipsing_binary: {0 if c2 is None else len(c2)} rows")
        gaia_ok = gaia_ok and c2 is not None and len(c2) > 0
    c = q(VZ.VIZ_TAP, f"SELECT TOP 10 \"Name\", \"Type\", \"RAJ2000\", \"DEJ2000\" FROM \"B/vsx/vsx\" WHERE CONTAINS(POINT('ICRS',\"RAJ2000\",\"DEJ2000\"),CIRCLE('ICRS',{ALGOL[0]},{ALGOL[1]},{R}))=1", "VSX control Algol")
    log(str(c.to_string()) if c is not None else "control FAILED")
    vsx_ok = c is not None and len(c) > 0

    # --- local OGLE control + search (LMC candidates only) ---
    log("=== OGLE local tables ===")
    ogle_files = []
    extdir = os.path.join(ROOT, "work", "lmc", "ext", "ogle")
    for fn in sorted(os.listdir(extdir)):
        if fn.endswith(".dat"):
            ogle_files.append(os.path.join(extdir, fn))
    log(f"local OGLE files: {[os.path.basename(f) for f in ogle_files]}")
    # OGLE-IV LMC eclipsing binaries file present?
    ecl_file = None
    for f in ogle_files:
        if "ecl" in os.path.basename(f).lower():
            ecl_file = f
    log(f"eclipsing-binary file: {ecl_file}")

    def hms_to_deg(s):
        p = s.split(":")
        if len(p) != 3:
            return None
        return (float(p[0]) + float(p[1]) / 60 + float(p[2]) / 3600) * 15.0

    def dms_to_deg(s):
        neg = s.startswith("-")
        p = s.lstrip("+-").split(":")
        if len(p) != 3:
            return None
        v = float(p[0]) + float(p[1]) / 60 + float(p[2]) / 3600
        return -v if neg else v

    def ogle_search(ra, dec, rad_as=10.0):
        """Search every local OGLE *_ident.dat (sexagesimal RA/Dec columns)."""
        hits = []
        for f in sorted(os.listdir(extdir)):
            if not (f.endswith("_ident.dat") or f.endswith("ident.dat")):
                continue
            path = os.path.join(extdir, f)
            try:
                with open(path) as fh:
                    for line in fh:
                        toks = line.split()
                        if len(toks) < 4:
                            continue
                        name = toks[0]
                        ra_deg = dec_deg = None
                        for a, b in zip(toks, toks[1:]):
                            if ":" in a and ":" in b:
                                ra_deg = hms_to_deg(a); dec_deg = dms_to_deg(b)
                                if ra_deg is not None and dec_deg is not None:
                                    break
                        if ra_deg is None:
                            continue
                        sep = np.hypot((ra_deg - ra) * np.cos(np.deg2rad(dec)), dec_deg - dec) * 3600
                        if sep < rad_as:
                            hits.append(f"{name} ({f}, sep {sep:.1f} arcsec)")
            except Exception as e:
                hits.append(f"parse failed {f}: {e!r}")
        return hits

    log("=== CANDIDATES ===")
    _ctl = ogle_search(80.5077388228228, -69.54185357083547)
    log(f"OGLE local control (known OGLE-LMC-ECL-13794 position): {_ctl}")
    for _, r in pp.iterrows():
        ra, dec = float(r["ra"]), float(r["dec"])
        tag = f"{r['src']} {r['det']} sid{int(r['ref_sid'])}"
        log(f"--- {tag} RA={ra:.6f} Dec={dec:.6f} (search radius 10 arcsec) ---")
        # SIMBAD
        sim = q(SIMBAD, f"SELECT TOP 20 main_id, otype, ra, dec FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{R}))=1", f"SIMBAD {tag}") if simbad_ok else None
        sim_txt = "not checked (control failed)" if not simbad_ok else ("FAILED query" if sim is None else (f"{len(sim)} object(s): " + "; ".join(f"{a} [{b}]" for a, b in zip(sim.main_id, sim.otype)) if len(sim) else "no match"))
        log(f"  SIMBAD: {sim_txt}")
        # Gaia: nearest source + EB membership
        gaia_txt = "not checked (control failed)"
        if gaia_ok:
            g = q(GAIA, f"SELECT TOP 20 source_id, ra, dec, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{R}))=1", f"Gaia sources {tag}")
            if g is None:
                gaia_txt = "FAILED query"
            elif len(g) == 0:
                gaia_txt = "no Gaia source within 10 arcsec"
            else:
                sep = np.hypot((g["ra"] - ra) * np.cos(np.deg2rad(dec)), g["dec"] - dec) * 3600
                j = int(np.argmin(sep)); sid_g = int(g["source_id"].iloc[j])
                eb = q(GAIA, f"SELECT source_id FROM gaiadr3.vari_eclipsing_binary WHERE source_id={sid_g}", f"Gaia EB membership {tag}")
                ineb = "FAILED" if eb is None else ("YES in vari_eclipsing_binary" if len(eb) else "no")
                gaia_txt = f"nearest Gaia source {sid_g} at {sep.iloc[j]:.1f} arcsec, G={g['phot_g_mean_mag'].iloc[j]:.2f}; eclipsing-binary table: {ineb}"
            log(f"  Gaia: {gaia_txt}")
        # VSX
        vsx_txt = "not checked (control failed)"
        if vsx_ok:
            v = q(VZ.VIZ_TAP, f"SELECT TOP 20 \"Name\", \"Type\", \"RAJ2000\", \"DEJ2000\" FROM \"B/vsx/vsx\" WHERE CONTAINS(POINT('ICRS',\"RAJ2000\",\"DEJ2000\"),CIRCLE('ICRS',{ra},{dec},{R}))=1", f"VSX {tag}")
            if v is None:
                vsx_txt = "FAILED query"
            elif len(v) == 0:
                vsx_txt = "no match within 10 arcsec"
            else:
                vsx_txt = "; ".join(f"{a} (type {b})" for a, b in zip(v["Name"], v["Type"]))
            log(f"  VSX: {vsx_txt}")
        # OGLE local (LMC candidates)
        ogle_txt = "not in OGLE LMC footprint check (non-LMC candidate); local tables are LMC-only"
        if r["src"] == "lmc":
            hits = ogle_search(ra, dec)
            ogle_txt = ("; ".join(hits) if hits else "no match within 10 arcsec in local OGLE ident files")
            log(f"  OGLE local: {ogle_txt}")
        rows.append(dict(src=r["src"], det=r["det"], date=int(r["date"]), ref_sid=int(r["ref_sid"]),
                         ra=ra, dec=dec, simbad=sim_txt, gaia=gaia_txt, vsx=vsx_txt, ogle=ogle_txt))
    outdir = os.path.join(ROOT, "work", "muse_occulters", "results")
    pd.DataFrame(rows).to_csv(os.path.join(outdir, "catalogue_checks.csv"), index=False)
    with open(os.path.join(outdir, "catalogue_checks.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    log("wrote catalogue_checks.txt/.csv")


if __name__ == "__main__":
    main()
