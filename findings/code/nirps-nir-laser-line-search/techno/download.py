"""Byte-range download of NIRPS ADP columns for one target; writes compact derived per-epoch products.

usage: download.py OUTDIR "Name1,Name2" [max_epochs] [snr_min]      (archive query by target name)
       download.py OUTDIR --ids PINS.txt [--reuse OTHERDIR]           (pinned dp_id list, one per line)
--reuse: epochs already downloaded into OTHERDIR (its npz + meta.jsonl line) are hard-linked instead of fetched.
Per epoch: OUTDIR/<dp_id>.npz with float32 f, e, sky, atm(float16) and uint8 qual mask; OUTDIR/meta.jsonl.
Selection (PREREG-techno §1): INS MODE = HE, RAW1 CATG = OBJ_SKY, SNR >= snr_min (default 50).
At most 4 connections. Raw columns are never written to disk.
"""
import os, sys, json, pathlib, threading
import concurrent.futures as cf
import numpy as np
import pyvo
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from rfetch import read_headers, col_layout, get_range, PORTAL, SIZES, DT

COLS = ("FLUX_EL", "FLUX_EL_SKYSUB", "ERR_EL_SKYSUB", "QUAL_EL_SKYSUB", "ATM_TRANSM")
LOCK = threading.Lock()


def one(dp_id, outdir, snr_min):
    out = outdir / f"{dp_id}.npz"
    if out.exists():
        return "have"
    url = PORTAL + dp_id
    h0, h1, d0 = read_headers(url)
    g = lambda k, d=None: h0.get(k, d)
    meta = dict(dp_id=dp_id, object=g("OBJECT"), mjd=g("MJD-OBS"), bjd=g("ESO QC BJD"), berv=g("ESO QC BERV"),
                snr=g("SNR"), mode=g("ESO INS MODE"), catg=g("ESO PRO REC1 RAW1 CATG"), exptime=g("EXPTIME"),
                airm=g("ESO TEL AIRM START"), moon_fli=g("ESO OBS MOON FLI"), moon_dist=g("ESO OBS MOON DIST"),
                ccf_rv=g("ESO QC CCF RV"), procsoft=g("PROCSOFT"), scired=g("ESO QC SCIRED CHECK"))
    ok = meta["mode"] == "HE" and meta["catg"] == "OBJ_SKY" and (meta["snr"] or 0) >= snr_min
    meta["selected"] = bool(ok)
    if ok:
        lay = col_layout(h1)
        a = {}
        for c in COLS + (("WAVE",) if not (outdir / "wave.npy").exists() else ()):
            off, npx, code, _ = lay[c]
            raw = get_range(url, d0 + off, d0 + off + npx * SIZES[code] - 1)
            a[c] = np.frombuffer(raw, DT[code]).astype(DT[code][1:] if code != "B" else "u1")
        if "WAVE" in a:
            np.save(outdir / "wave.npy", a["WAVE"])
        atm = a["ATM_TRANSM"]
        with np.errstate(all="ignore"):
            f = a["FLUX_EL_SKYSUB"] / atm
            e = a["ERR_EL_SKYSUB"] / atm
        sky = a["FLUX_EL"] - a["FLUX_EL_SKYSUB"]
        np.savez(out, f=f.astype("f4"), e=e.astype("f4"), sky=sky.astype("f4"), atm=atm.astype("f2"),
                 qual=(a["QUAL_EL_SKYSUB"] != 0).astype("u1"))
    with LOCK:
        with open(outdir / "meta.jsonl", "a") as fh:
            fh.write(json.dumps(meta) + "\n")
    return "ok" if ok else "skip"


def main():
    outdir = pathlib.Path(sys.argv[1]); outdir.mkdir(parents=True, exist_ok=True)
    snr_min = 50.0
    done = set()
    if (outdir / "meta.jsonl").exists():
        done = {json.loads(l)["dp_id"] for l in open(outdir / "meta.jsonl")}
    if sys.argv[2] == "--ids":
        ids = [l.strip() for l in open(sys.argv[3]) if l.strip() and not l.startswith("#")]
        if len(sys.argv) > 5 and sys.argv[4] == "--reuse":
            other = pathlib.Path(sys.argv[5])
            om = {json.loads(l)["dp_id"]: l for l in open(other / "meta.jsonl")} if (other / "meta.jsonl").exists() else {}
            nre = 0
            for i in ids:
                src = other / f"{i}.npz"
                if i not in done and i in om and src.exists():
                    os.link(src, outdir / f"{i}.npz")
                    with open(outdir / "meta.jsonl", "a") as fh:
                        fh.write(om[i] if om[i].endswith("\n") else om[i] + "\n")
                    done.add(i); nre += 1
            if not (outdir / "wave.npy").exists() and (other / "wave.npy").exists():
                os.link(other / "wave.npy", outdir / "wave.npy")
            print(f"reused {nre} epochs from {other}", flush=True)
        todo = [i for i in ids if i not in done]
        print(f"{len(ids)} pinned products; {len(todo)} to do", flush=True)
    else:
        names = sys.argv[2].split(",")
        nmax = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 6
        snr_min = float(sys.argv[4]) if len(sys.argv) > 4 else 50.0
        s = pyvo.dal.TAPService("https://archive.eso.org/tap_obs")
        nl = ",".join("'" + n.replace("'", "''") + "'" for n in names)
        t = s.search(f"SELECT dp_id, snr, t_min FROM ivoa.ObsCore WHERE instrument_name='NIRPS' AND dataproduct_type='spectrum' "
                     f"AND target_name IN ({nl}) AND snr >= {snr_min} ORDER BY snr DESC", maxrec=100000).to_table()
        ids = [str(x) for x in t["dp_id"]][:nmax]
        todo = [i for i in ids if i not in done]
        print(f"{len(t)} products with snr>={snr_min}; taking {len(ids)}; {len(todo)} to do", flush=True)
    n = dict(ok=0, skip=0, have=0, fail=0)
    with cf.ThreadPoolExecutor(1) as ex:
        futs = {ex.submit(one, i, outdir, snr_min): i for i in todo}
        for k, fu in enumerate(cf.as_completed(futs)):
            try:
                n[fu.result()] += 1
            except Exception as ex_:
                n["fail"] += 1
                print("FAIL", futs[fu], repr(ex_)[:200], flush=True)
            if k % 20 == 0:
                print(k + 1, n, flush=True)
    print("DONE", n, flush=True)


if __name__ == "__main__":
    main()
