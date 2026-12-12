#!/usr/bin/env python
"""A strip of detector rows of every exposure of one (detector, date) set, read from the calibrated (L2)
images with HTTP range requests (only the 4 MiB chunks that hold the rows, plus the data-quality block),
for the image-level injection test.  The same file is used for program 1018 (code/lmcshort) and for
program 1055 (code/m13): it takes its program from the `common` module next to it.

  strip.py --det wfi08 --date 1 --row0 1900 --nrows 300 [--threads 6]

Output (work/<dir>/strip/): strip_{det}_d{date}_r{row0}.f4   float32 memmap (n_exp, nrows, 4088), nJy per pixel
                            strip_{det}_d{date}_r{row0}.dq   uint8 memmap, bit0 DO_NOT_USE, bit1 SATURATED, bit2 any other flag
                            strip_{det}_d{date}_r{row0}.json exposures, zero points, failures
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_k] = "1"
import re, sys, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from common import *
from calcut import _block_header, _read_chunks, _read_block_all, NX, CHUNK

STRIP = os.path.join(WORK, "strip")


def fetch_rows(key, r0, r1):
    """rows r0..r1-1 of the science array (DN/s) and of the DQ array, and nJy per DN/s."""
    head = http_range(key, 0, 120000)
    i = head.find(b"\xd3BLK"); tail = None
    if i < 0:
        tail = http_range(key, suffix=4096)
        j0 = tail.find(b"#ASDF BLOCK INDEX"); first = int(re.findall(rb"\n- (\d+)", tail[j0:])[0])
        head = http_range(key, 0, first + 3); i = first
    yaml = head[:i].decode("utf8", "replace")
    src = {}
    for m in re.finditer(r"\n  (\w+): !core/ndarray-[\d.]+\s*\n?\s*\{?([^\n]*(?:\n    [^\n]*){0,6})", yaml):
        s = re.search(r"source: (\d+)", m.group(2))
        if s: src[m.group(1)] = int(s.group(1))
    conv = float(re.search(r"conversion_megajanskys: ([-\d.eE+]+)", yaml).group(1))
    parea = float(re.search(r"pixel_area: ([-\d.eE+]+)", yaml).group(1))
    if tail is None: tail = http_range(key, suffix=4096)
    j = tail.find(b"#ASDF BLOCK INDEX")
    offs = [int(v) for v in re.findall(rb"\n- (\d+)", tail[j:])]
    start, comp, used, datasz = _block_header(key, offs[src["data"]])
    RB = NX * 4; b0, b1 = r0 * RB, r1 * RB
    if comp[:3] == b"lz4":
        k0, k1 = b0 // CHUNK, (b1 - 1) // CHUNK
        raw = _read_chunks(key, start, used, datasz, k0, k1); off = b0 - k0 * CHUNK
    else:
        raw = http_range(key, start + b0, start + b1 - 1); off = 0
    data = np.frombuffer(raw, "<f4", count=(r1 - r0) * NX, offset=off).reshape(r1 - r0, NX)
    dq = np.frombuffer(_read_block_all(key, offs[src["dq"]]), "<u4").reshape(NX, NX)[r0:r1]
    return data, dq, conv * parea * 1e15


def paths(det, date, row0):
    b = os.path.join(STRIP, f"strip_{det}_d{date}_r{row0}")
    return b + ".f4", b + ".dq", b + ".json"


def open_strip(det, date, row0):
    f4, fdq, fj = paths(det, date, row0)
    J = json.load(open(fj)); shape = (J["n_exp"], J["nrows"], NX)
    return np.memmap(f4, "f4", "r", shape=shape), np.memmap(fdq, "u1", "r", shape=shape), J


def main():
    from concurrent.futures import ThreadPoolExecutor
    from lcsearch import load_set
    ap = argparse.ArgumentParser()
    ap.add_argument("--det", required=True); ap.add_argument("--date", type=int, required=True)
    ap.add_argument("--row0", type=int, default=1900); ap.add_argument("--nrows", type=int, default=300); ap.add_argument("--threads", type=int, default=6)
    a = ap.parse_args()
    os.makedirs(STRIP, exist_ok=True)
    f4, fdq, fj = paths(a.det, a.date, a.row0)
    if os.path.exists(fj): print("done", fj); return
    inf = load_set(a.det, a.date, names=())["inf"]; ne = len(inf)
    D = np.lib.format.open_memmap if False else None
    data = np.memmap(f4, "f4", "w+", shape=(ne, a.nrows, NX)); dq = np.memmap(fdq, "u1", "w+", shape=(ne, a.nrows, NX))
    zp = np.full(ne, np.nan); fail = {}

    def one(i):
        try:
            d, q, z = fetch_rows(cal_key(inf.exp.values[i], a.det), a.row0, a.row0 + a.nrows)
            return i, d, q, z, ""
        except Exception as e:      # noqa
            return i, None, None, np.nan, repr(e)[:200]
    with ThreadPoolExecutor(a.threads) as p:
        for i, d, q, z, e in p.map(one, range(ne)):
            if d is None:
                fail[int(i)] = e; data[i] = np.nan; dq[i] = 1; continue
            data[i] = d * z; zp[i] = z
            dq[i] = ((q & 1) != 0) * 1 + ((q & 2) != 0) * 2 + ((q & ~np.uint32(3)) != 0) * 4
            if i % 50 == 0: print(a.det, a.date, i, flush=True)
    data.flush(); dq.flush()
    json.dump(dict(det=a.det, date=a.date, row0=a.row0, nrows=a.nrows, n_exp=ne, zp=[float(v) for v in zp], failed=fail, exp=list(inf.exp.values)), open(fj, "w"))
    print("finished", a.det, a.date, "failed exposures:", len(fail), flush=True)


if __name__ == "__main__":
    main()
