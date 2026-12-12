"""Pack per-epoch npz products of one target into memory-mapped cubes (epochs x pixels), then delete the npz.

usage: cube.py TARGETDIR [--keep]
Writes f.npy, e.npy, sky.npy (float32), atm.npy (float16), qual.npy (uint8), meta.json (epoch order).
"""
import sys, json, pathlib
import numpy as np


def main():
    d = pathlib.Path(sys.argv[1])
    keep = "--keep" in sys.argv
    meta = {}
    for line in open(d / "meta.jsonl"):
        m = json.loads(line)
        meta[m["dp_id"]] = m
    ids = sorted([p.stem for p in d.glob("ADP*.npz")], key=lambda i: meta[i]["mjd"])
    wave = np.load(d / "wave.npy")
    n, k = len(ids), len(wave)
    out = {}
    for name, dt in (("f", "f4"), ("e", "f4"), ("sky", "f4"), ("atm", "f2"), ("qual", "u1")):
        out[name] = np.lib.format.open_memmap(d / f"{name}.npy", mode="w+", dtype=dt, shape=(n, k))
    for i, dp in enumerate(ids):
        z = np.load(d / f"{dp}.npz")
        for name in out:
            out[name][i] = z[name]
    for a in out.values():
        a.flush()
    json.dump([meta[i] for i in ids], open(d / "meta.json", "w"), indent=0)
    if (d / "rowmed.npy").exists():
        (d / "rowmed.npy").unlink()
    if not keep:
        for dp in ids:
            (d / f"{dp}.npz").unlink()
    print(f"cube {n} x {k} written to {d}")


if __name__ == "__main__":
    main()
