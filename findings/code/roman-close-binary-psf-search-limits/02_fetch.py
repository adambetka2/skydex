import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1"); os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
# Step 2: download L4 catalogues for selected exposures (one program per invocation),
# keep slim rows (mag 17.0-21.5 window, wider than primary 17.5-21.0), delete raw files.
import sys, csv, urllib.request
import numpy as np
import pyarrow as pa, pyarrow.parquet as pq

COLS = ["ra_psf", "dec_psf", "ra", "dec", "x_psf", "y_psf", "psf_flux", "psf_flux_err",
        "ellipticity", "orientation_sky", "orientation_pix", "semimajor", "semiminor", "fwhm",
        "sharpness", "roundness1", "psf_gof", "nn_distance", "is_extended",
        "aper01_flux", "aper02_flux", "aper04_flux", "aper08_flux", "aper16_flux",
        "image_flags", "warning_flags", "psf_flags", "segment_area"]
BASE = "https://stpubdata.s3.amazonaws.com/roman/public"

def fetch_one(prog, exp, filt, det, meta):
    fl = filt.lower()
    key = f"{BASE}/{prog}/L4/{exp}_wfi{det:02d}_{fl}_cat.parquet"
    dest = f"work/muse_binaries/cat_raw/{exp}_wfi{det:02d}_{fl}_cat.parquet"
    slim = f"work/muse_binaries/cat_slim/{prog}/{exp}_wfi{det:02d}_{fl}.parquet"
    if os.path.exists(slim):
        return "cached"
    os.makedirs(os.path.dirname(dest), exist_ok=True); os.makedirs(os.path.dirname(slim), exist_ok=True)
    req = urllib.request.Request(key, headers={"User-Agent": "muse-binaries-search/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=120) as r, open(dest, "wb") as f:
            while True:
                b = r.read(1 << 20)
                if not b: break
                f.write(b)
    except Exception as e:
        return f"DOWNLOAD_FAIL {e}"
    try:
        t = pq.read_table(dest, columns=COLS)
    except Exception as e:
        os.remove(dest); return f"READ_FAIL {e}"
    os.remove(dest)
    d = t.to_pydict()
    flux = np.asarray(d["psf_flux"], float)
    with np.errstate(divide="ignore", invalid="ignore"):
        mag = 31.4 - 2.5 * np.log10(np.where(flux > 0, flux, np.nan))
    keep = (flux > 0) & (mag >= 17.0) & (mag <= 21.5)
    idx = np.where(keep)[0]
    sub = {c: [d[c][i] for i in idx] for c in COLS}
    sub["mag"] = mag[idx].tolist()
    sub["prog"] = [prog] * len(idx); sub["exp"] = [exp] * len(idx); sub["filt"] = [filt] * len(idx)
    sub["det"] = [det] * len(idx); sub["start"] = [meta["start"]] * len(idx)
    sub["roll_ref"] = [float(meta["roll_ref"])] * len(idx)
    tab = pa.table(sub)
    pq.write_table(tab, slim + ".tmp"); os.replace(slim + ".tmp", slim)
    return f"ok rows={len(idx)}"

def main():
    prog = sys.argv[1]
    rows = [r for r in csv.DictReader(open("work/muse_binaries/exposures_selected.csv")) if r["prog"] == prog]
    log = open(f"work/muse_binaries/fetch_{prog}.log", "a")
    for r in rows:
        for det in range(1, 19):
            msg = fetch_one(prog, r["exp"], r["filt"], det, r)
            line = f"{r['exp']} wfi{det:02d} {r['filt']} {msg}"
            print(line, flush=True); log.write(line + "\n"); log.flush()
    log.close(); print("done", prog)

if __name__ == "__main__":
    main()
